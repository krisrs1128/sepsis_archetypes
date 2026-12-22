// Gibbs sampler with a joint random-walk Metropolis for (log d, log c); plan section 2.
// Matrices are column-major `Vec<f64>` (R layout): element (i, a) of an n x p matrix is i + n * a.

use crate::linalg::{cholesky, draw_from_precision, inverse_from_chol, solve_lower, solve_upper_t};
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use rand_distr::{Distribution, Gamma, StandardNormal};

#[derive(Clone, Copy, PartialEq)]
pub enum Form {
    Activation,
    Level,
    Response,
}

pub struct Input {
    pub form: Form,
    pub n: usize,
    pub p: usize,
    pub k: usize,
    pub q: usize,
    pub y: Vec<f64>,
    pub x: Vec<f64>,
    pub center: Vec<f64>,
    pub lambda_var: f64,
    pub psi_shape: f64,
    pub psi_rate: f64,
    pub theta_mean: Vec<f64>,
    pub theta_sd: Vec<f64>,
    pub s: Vec<f64>,
    pub theta0: Vec<f64>,
    pub lambda0: Vec<f64>,
    pub psi0: Vec<f64>,
    pub f0: Vec<f64>,
    pub iter: usize,
    pub burn: usize,
    pub seed: u64,
    pub n_mh: usize,
}

pub struct Output {
    pub lambda: Vec<f64>,
    pub psi: Vec<f64>,
    pub theta: Vec<f64>,
    pub f: Vec<f64>,
    pub accept: Vec<f64>,
}

fn normal(rng: &mut ChaCha8Rng) -> f64 {
    StandardNormal.sample(rng)
}

fn log_sum_exp(a: f64, b: f64) -> f64 {
    let m = a.max(b);
    m + ((a - m).exp() + (b - m).exp()).ln()
}

/// Adaptive proposal for one marker: running covariance of (log d, log c) and a global scale.
struct Adapt {
    count: f64,
    mean: [f64; 2],
    cov: [f64; 3], // sum of centred cross products: (00, 01, 11)
    log_scale: f64,
}

impl Adapt {
    fn new() -> Self {
        Adapt {
            count: 0.0,
            mean: [0.0; 2],
            cov: [0.0; 3],
            log_scale: (2.38f64 / 2f64.sqrt()).ln() - 1.5,
        }
    }

    // Welford update with the new state
    fn push(&mut self, th: [f64; 2]) {
        self.count += 1.0;
        let d0 = th[0] - self.mean[0];
        let d1 = th[1] - self.mean[1];
        self.mean[0] += d0 / self.count;
        self.mean[1] += d1 / self.count;
        self.cov[0] += d0 * (th[0] - self.mean[0]);
        self.cov[1] += d0 * (th[1] - self.mean[1]);
        self.cov[2] += d1 * (th[1] - self.mean[1]);
    }

    // Robbins-Monro on the scale towards 30% acceptance
    fn tune(&mut self, rate: f64, step: f64) {
        self.log_scale += (rate - 0.3) * step;
    }

    // lower Cholesky factor (2x2, row-major) of the proposal covariance
    fn proposal_chol(&self) -> [f64; 4] {
        let sc = (2.0 * self.log_scale).exp();
        let (c00, c01, c11) = if self.count < 50.0 {
            (0.05, 0.0, 0.05)
        } else {
            let c = self.count - 1.0;
            (
                self.cov[0] / c + 1e-6,
                self.cov[1] / c,
                self.cov[2] / c + 1e-6,
            )
        };
        let a = [sc * c00, sc * c01, sc * c01, sc * c11];
        let fallback = vec![(sc * 0.05).sqrt(), 0.0, 0.0, (sc * 0.05).sqrt()];
        let l = cholesky(&a, 2).unwrap_or(fallback);
        [l[0], l[1], l[2], l[3]]
    }
}

struct State {
    lambda: Vec<f64>, // p x k
    psi: Vec<f64>,
    f: Vec<f64>,     // n x k
    theta: Vec<f64>, // p x q
}

/// r = (y - m) / s, n x p.
fn residuals(inp: &Input, theta: &[f64]) -> Vec<f64> {
    let (n, p) = (inp.n, inp.p);
    let mut r = vec![0.0; n * p];
    for a in 0..p {
        for i in 0..n {
            let m = match inp.form {
                Form::Activation => log_sum_exp(inp.x[i + n * a] + theta[a], theta[a + p]),
                Form::Level => theta[a] + theta[a + p] * (inp.x[i + n * a] - inp.center[a]),
                Form::Response => theta[a],
            };
            r[i + n * a] = (inp.y[i + n * a] - m) / inp.s[a];
        }
    }
    r
}

fn update_scores(inp: &Input, st: &mut State, r: &[f64], rng: &mut ChaCha8Rng) {
    let (n, p, k) = (inp.n, inp.p, inp.k);
    let mut prec = vec![0.0; k * k];
    for j in 0..k {
        for l in 0..k {
            let mut sum = if j == l { 1.0 } else { 0.0 };
            for a in 0..p {
                sum += st.lambda[a + p * j] * st.lambda[a + p * l] / st.psi[a];
            }
            prec[j * k + l] = sum;
        }
    }
    let ch = cholesky(&prec, k).expect("score precision is positive definite");
    let v = inverse_from_chol(&ch, k);
    for i in 0..n {
        let mut b = vec![0.0; k];
        for j in 0..k {
            for a in 0..p {
                b[j] += st.lambda[a + p * j] * r[i + n * a] / st.psi[a];
            }
        }
        let mean: Vec<f64> = (0..k)
            .map(|j| (0..k).map(|l| v[j * k + l] * b[l]).sum())
            .collect();
        let z: Vec<f64> = (0..k).map(|_| normal(rng)).collect();
        let draw = draw_from_precision(&ch, k, &mean, &z);
        for j in 0..k {
            st.f[i + n * j] = draw[j];
        }
    }
}

fn gram(f: &[f64], n: usize, k: usize) -> Vec<f64> {
    let mut g = vec![0.0; k * k];
    for j in 0..k {
        for l in 0..k {
            g[j * k + l] = (0..n).map(|i| f[i + n * j] * f[i + n * l]).sum();
        }
    }
    g
}

fn update_loadings(inp: &Input, st: &mut State, r: &[f64], rng: &mut ChaCha8Rng) {
    let (n, p, k) = (inp.n, inp.p, inp.k);
    let ff = gram(&st.f, n, k);
    for a in 0..p {
        let mut prec: Vec<f64> = ff.iter().map(|v| v / st.psi[a]).collect();
        for j in 0..k {
            prec[j * k + j] += 1.0 / inp.lambda_var;
        }
        let ch = cholesky(&prec, k).expect("loading precision is positive definite");
        let mut mean: Vec<f64> = (0..k)
            .map(|j| (0..n).map(|i| st.f[i + n * j] * r[i + n * a]).sum::<f64>() / st.psi[a])
            .collect();
        solve_lower(&ch, k, &mut mean);
        solve_upper_t(&ch, k, &mut mean);
        let z: Vec<f64> = (0..k).map(|_| normal(rng)).collect();
        let draw = draw_from_precision(&ch, k, &mean, &z);
        for j in 0..k {
            st.lambda[a + p * j] = draw[j];
        }
    }
}

fn update_noise(inp: &Input, st: &mut State, r: &[f64], rng: &mut ChaCha8Rng) {
    let (n, p, k) = (inp.n, inp.p, inp.k);
    for a in 0..p {
        let mut sse = 0.0;
        for i in 0..n {
            let fit: f64 = (0..k).map(|j| st.f[i + n * j] * st.lambda[a + p * j]).sum();
            sse += (r[i + n * a] - fit).powi(2);
        }
        let gamma = Gamma::new(
            inp.psi_shape + n as f64 / 2.0,
            1.0 / (inp.psi_rate + sse / 2.0),
        )
        .expect("valid gamma parameters");
        st.psi[a] = 1.0 / gamma.sample(rng);
    }
}

/// Factor part of y on the original scale, s_a * (F lambda_a), for marker a.
fn common_part(inp: &Input, st: &State, a: usize) -> Vec<f64> {
    let (n, p, k) = (inp.n, inp.p, inp.k);
    (0..n)
        .map(|i| {
            inp.s[a]
                * (0..k)
                    .map(|j| st.f[i + n * j] * st.lambda[a + p * j])
                    .sum::<f64>()
        })
        .collect()
}

/// W = Sigma_y^-1 on the standardized scale, Sigma = Lambda Lambda' + Psi (Woodbury), p x p row-major.
fn marginal_precision(inp: &Input, st: &State) -> Vec<f64> {
    let (p, k) = (inp.p, inp.k);
    let mut prec = vec![0.0; k * k];
    for j in 0..k {
        for l in 0..k {
            let sum: f64 = (0..p)
                .map(|a| st.lambda[a + p * j] * st.lambda[a + p * l] / st.psi[a])
                .sum();
            prec[j * k + l] = sum + if j == l { 1.0 } else { 0.0 };
        }
    }
    let v = inverse_from_chol(&cholesky(&prec, k).expect("positive definite"), k);
    let mut w = vec![0.0; p * p];
    for a in 0..p {
        for b in 0..p {
            let mut sum = 0.0;
            for j in 0..k {
                for l in 0..k {
                    sum += st.lambda[a + p * j] * v[j * k + l] * st.lambda[b + p * l];
                }
            }
            w[a * p + b] =
                (if a == b { 1.0 / st.psi[a] } else { 0.0 }) - sum / (st.psi[a] * st.psi[b]);
        }
    }
    w
}

/// Draw the linear mean parameters with the factor scores integrated out (faster mixing than
/// conditioning on them); the scores are then redrawn given theta in the next sweep.
fn update_linear_theta(inp: &Input, st: &mut State, rng: &mut ChaCha8Rng) {
    let (n, p, q) = (inp.n, inp.p, inp.q);
    let m = p * q;
    let w = marginal_precision(inp, st);
    let design = |i: usize, a: usize, j: usize| {
        if j == 0 {
            1.0
        } else {
            inp.x[i + n * a] - inp.center[a]
        }
    };
    // theta index: a * q + j; weights on the original scale are W_ab / (s_a s_b)
    let mut prec = vec![0.0; m * m];
    let mut rhs = vec![0.0; m];
    for a in 0..p {
        for b in 0..p {
            let wab = w[a * p + b] / (inp.s[a] * inp.s[b]);
            for j in 0..q {
                for l in 0..q {
                    let sum: f64 = (0..n).map(|i| design(i, a, j) * design(i, b, l)).sum();
                    prec[(a * q + j) * m + b * q + l] = wab * sum;
                }
                let sum: f64 = (0..n).map(|i| design(i, a, j) * inp.y[i + n * b]).sum();
                rhs[a * q + j] += wab * sum;
            }
        }
    }
    for a in 0..p {
        for j in 0..q {
            let sd2 = inp.theta_sd[a + p * j].powi(2);
            prec[(a * q + j) * m + a * q + j] += 1.0 / sd2;
            rhs[a * q + j] += inp.theta_mean[a + p * j] / sd2;
        }
    }
    let ch = cholesky(&prec, m).expect("theta precision is positive definite");
    solve_lower(&ch, m, &mut rhs);
    solve_upper_t(&ch, m, &mut rhs);
    let z: Vec<f64> = (0..m).map(|_| normal(rng)).collect();
    let draw = draw_from_precision(&ch, m, &rhs, &z);
    for a in 0..p {
        for j in 0..q {
            st.theta[a + p * j] = draw[a * q + j];
        }
    }
}

/// Log posterior of (log d, log c) for marker a given the factor part.
fn log_post_activation(inp: &Input, a: usize, th: [f64; 2], common: &[f64], psi: f64) -> f64 {
    let (n, p) = (inp.n, inp.p);
    let mut sse = 0.0;
    for i in 0..n {
        let m = log_sum_exp(inp.x[i + n * a] + th[0], th[1]);
        let r = (inp.y[i + n * a] - m - common[i]) / inp.s[a];
        sse += r * r;
    }
    let z0 = (th[0] - inp.theta_mean[a]) / inp.theta_sd[a];
    let z1 = (th[1] - inp.theta_mean[a + p]) / inp.theta_sd[a + p];
    -sse / (2.0 * psi) - (z0 * z0 + z1 * z1) / 2.0
}

/// Joint random-walk Metropolis per marker; returns the acceptance rate of each marker.
fn update_activation_theta(
    inp: &Input,
    st: &mut State,
    adapt: &mut [Adapt],
    adapting: bool,
    rng: &mut ChaCha8Rng,
) -> Vec<f64> {
    let p = inp.p;
    let mut rates = vec![0.0; p];
    for a in 0..p {
        // common is that of the *scaled* residual: y - m - s * F lambda, divided by s inside
        let common = common_part(inp, st, a);
        let mut cur = [st.theta[a], st.theta[a + p]];
        let mut lp = log_post_activation(inp, a, cur, &common, st.psi[a]);
        let mut accepted = 0.0;
        for _ in 0..inp.n_mh {
            let l = adapt[a].proposal_chol();
            let z = [normal(rng), normal(rng)];
            let cand = [cur[0] + l[0] * z[0], cur[1] + l[2] * z[0] + l[3] * z[1]];
            let lp_cand = log_post_activation(inp, a, cand, &common, st.psi[a]);
            let u: f64 = rand::Rng::gen(rng);
            if u.ln() < lp_cand - lp {
                cur = cand;
                lp = lp_cand;
                accepted += 1.0;
            }
        }
        rates[a] = accepted / inp.n_mh as f64;
        st.theta[a] = cur[0];
        st.theta[a + p] = cur[1];
        if adapting {
            adapt[a].push(cur);
        }
    }
    rates
}

pub fn run(inp: &Input) -> Output {
    let (n, p, k, q) = (inp.n, inp.p, inp.k, inp.q);
    let mut rng = ChaCha8Rng::seed_from_u64(inp.seed);
    let mut st = State {
        lambda: inp.lambda0.clone(),
        psi: inp.psi0.clone(),
        f: inp.f0.clone(),
        theta: inp.theta0.clone(),
    };
    let mut adapt: Vec<Adapt> = (0..p).map(|_| Adapt::new()).collect();
    let keep = inp.iter - inp.burn;
    let mut out = Output {
        lambda: vec![0.0; p * k * keep],
        psi: vec![0.0; keep * p],
        theta: vec![0.0; p * q * keep],
        f: vec![0.0; n * k * keep],
        accept: vec![0.0; p],
    };
    for t in 0..inp.iter {
        // (theta, f) is one blocked draw given (lambda, psi): theta with f integrated out, then f
        if inp.form != Form::Activation {
            update_linear_theta(inp, &mut st, &mut rng);
        }
        let r = residuals(inp, &st.theta);
        update_scores(inp, &mut st, &r, &mut rng);
        update_loadings(inp, &mut st, &r, &mut rng);
        update_noise(inp, &mut st, &r, &mut rng);
        if inp.form == Form::Activation {
            let adapting = t < inp.burn;
            let rates = update_activation_theta(inp, &mut st, &mut adapt, adapting, &mut rng);
            if adapting {
                // the proposal is frozen after burn-in so the retained chain is valid
                let step = 1.0 / ((t + 1) as f64).sqrt();
                for a in 0..p {
                    adapt[a].tune(rates[a], step);
                }
            } else {
                for a in 0..p {
                    out.accept[a] += rates[a] / keep as f64;
                }
            }
        }
        if t >= inp.burn {
            let i = t - inp.burn;
            for c in 0..p * k {
                out.lambda[c + p * k * i] = st.lambda[c];
            }
            for a in 0..p {
                out.psi[i + keep * a] = st.psi[a];
            }
            for c in 0..p * q {
                out.theta[c + p * q * i] = st.theta[c];
            }
            for c in 0..n * k {
                out.f[c + n * k * i] = st.f[c];
            }
        }
    }
    out
}
