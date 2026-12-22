mod linalg;
mod sampler;

use extendr_api::prelude::*;
use sampler::{Form, Input};

fn parse_form(form: &str) -> Form {
    match form {
        "activation" => Form::Activation,
        "level" => Form::Level,
        "response" => Form::Response,
        other => throw_r_error(format!("unknown form: {other}")),
    }
}

/// Run the Gibbs/Metropolis sampler; all matrices are column-major (R layout).
/// Returns list(lambda, psi, theta, f, accept) as flat vectors; R sets the dims.
/// @param form "activation", "level" or "response".
/// @param n,p,k,q Dimensions: patients, markers, factors, mean parameters.
/// @param y,x,center,s Outcome, predictor (length 0 for response), centring, fixed scale.
/// @param prior Numeric vector: lambda_var, psi_shape, psi_rate.
/// @param theta_mean,theta_sd Prior moments of theta (p x q).
/// @param start List of lambda, psi, f, theta starting values.
/// @param iter,burn,seed,n_mh Sweeps, burn-in, RNG seed, Metropolis steps per sweep.
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn sample_step(
    form: &str,
    n: i32,
    p: i32,
    k: i32,
    q: i32,
    y: &[f64],
    x: &[f64],
    center: &[f64],
    s: &[f64],
    prior: &[f64],
    theta_mean: &[f64],
    theta_sd: &[f64],
    start: List,
    iter: i32,
    burn: i32,
    seed: f64,
    n_mh: i32,
) -> List {
    let get = |name: &str| -> Vec<f64> { start.dollar(name).unwrap().as_real_vector().unwrap() };
    let inp = Input {
        form: parse_form(form),
        n: n as usize,
        p: p as usize,
        k: k as usize,
        q: q as usize,
        y: y.to_vec(),
        x: x.to_vec(),
        center: center.to_vec(),
        lambda_var: prior[0],
        psi_shape: prior[1],
        psi_rate: prior[2],
        theta_mean: theta_mean.to_vec(),
        theta_sd: theta_sd.to_vec(),
        s: s.to_vec(),
        theta0: get("theta"),
        lambda0: get("lambda"),
        psi0: get("psi"),
        f0: get("f"),
        iter: iter as usize,
        burn: burn as usize,
        seed: seed as u64,
        n_mh: n_mh as usize,
    };
    let out = sampler::run(&inp);
    list!(
        lambda = out.lambda,
        psi = out.psi,
        theta = out.theta,
        f = out.f,
        accept = out.accept
    )
}

extendr_module! {
    mod stepfactor;
    fn sample_step;
}
