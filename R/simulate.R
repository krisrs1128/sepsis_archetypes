# Simulation of steps from the prior, from draws, and as known-truth test data.

# (string, matrix n x p or NULL, matrix p x q, numeric p, int) -> matrix n x p
# Expected value m_a(x; theta_a) of plan section 2; `center` is used by level only.
mean_value <- function(form, x, theta, center, n = nrow(x)) {
  p <- nrow(theta)
  th <- theta
  switch(form,
    activation = log(
      exp(x) * rep(exp(th[, 1]), each = n) + rep(exp(th[, 2]), each = n)
    ),
    level = rep(th[, 1], each = n) +
      rep(th[, 2], each = n) * sweep(x, 2, center),
    response = matrix(th[, 1], n, p, byrow = TRUE)
  )
}

# (step, draws, int, matrix n x k) -> matrix n x p; y = m + s * (F lambda' + eps)
sim_outcome <- function(step, d, i, f) {
  n <- nrow(step@y)
  p <- ncol(step@y)
  th <- matrix(d@theta[, , i], nrow = dim(d@theta)[1])
  m <- mean_value(step@form, step@x, th, step@prior$center, n)
  eps <- matrix(stats::rnorm(n * p), n, p) %*% diag(sqrt(d@psi[i, ]), p)
  m + sweep(f %*% t(d@lambda[, , i]) + eps, 2, d@s, "*")
}

# (step, matrix n x p) -> step; same x, form, prior, with new y
with_outcome <- function(step, y) {
  step(y, step@x, step@form, step@markers, step@d_lab, step@prior)
}

# (step, draws, int, bool, int or NULL) -> step
# New outcome for the same predictor from posterior draw i; new_f = FALSE keeps its scores.
simulate_from_draws <- function(step, d, i = 1L, new_f = TRUE, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n <- nrow(step@y)
  k <- dim(d@lambda)[2]
  f <- if (new_f) matrix(stats::rnorm(n * k), n, k) else d@f[, , i]
  with_outcome(step, sim_outcome(step, d, i, f))
}

# (step, numeric p, int, int or NULL) -> draws; samples from the section 2 prior
draw_prior <- function(step, s, n_draws = 1L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  pr <- step@prior
  p <- ncol(step@y)
  n <- nrow(step@y)
  k <- pr$k
  q <- ncol(pr$theta_mean)
  rep_arr <- function(gen, dims) array(gen(prod(dims)), dims)
  theta <- array(0, c(p, q, n_draws))
  for (t in seq_len(n_draws)) {
    theta[, , t] <- pr$theta_mean + pr$theta_sd * matrix(stats::rnorm(p * q), p, q)
  }
  draws(
    lambda = rep_arr(stats::rnorm, c(p, k, n_draws)) * sqrt(pr$lambda_var),
    psi = 1 / matrix(
      stats::rgamma(n_draws * p, pr$psi_shape, pr$psi_rate), n_draws, p
    ),
    theta = theta,
    f = rep_arr(stats::rnorm, c(n, k, n_draws)),
    s = s, form = step@form
  )
}

# (step, numeric p, int or NULL) -> step; outcome simulated from the prior
simulate_from_prior <- function(step, s, seed = NULL) {
  d <- draw_prior(step, s, 1L, seed)
  simulate_from_draws(step, d, 1L, new_f = FALSE)
}

# (int, int) -> matrix p x 2; sparse-looking loadings with unit total variance given psi
sim_loadings <- function(p, psi) {
  main <- rep(1:2, length.out = p)
  lam <- matrix(stats::rnorm(p * 2, sd = 0.15), p, 2)
  lam[cbind(seq_len(p), main)] <- stats::runif(p, 0.6, 1) *
    sample(c(-1, 1), p, TRUE) * 1.5
  lam / sqrt(rowSums(lam^2)) * sqrt(1 - psi)
}

# (string, matrix n x p) -> matrix p x q; true mean parameters
sim_theta <- function(form, x, p) {
  switch(form,
    activation = {
      d_lab <- stats::runif(p, 0.3, 0.9)
      cbind(
        log(d_lab) + stats::rnorm(p, sd = 0.2),
        log(d_lab) + apply(x, 2, stats::median) +
          log(stats::runif(p, 0.3, 1.5))
      )
    },
    level = cbind(stats::rnorm(p, sd = 0.5), stats::rnorm(p, 0.6, 0.3)),
    response = cbind(stats::rnorm(p, sd = 0.3))
  )
}

# (string, int, int, matrix or NULL, int) -> matrix n x p; predictors on the log scale
sim_predictor <- function(form, n, p, x) {
  if (!is.null(x)) {
    return(x)
  }
  if (form == "response") {
    return(NULL)
  }
  centre <- if (form == "activation") stats::runif(p, 1, 5) else stats::runif(p, -1, 1)
  sweep(matrix(stats::rnorm(n * p, sd = 1.2), n, p), 2, centre, "+")
}

# Test data with known parameters, 50 patients and 12 markers by default.
# x: matrix of real predictors (log plasma for activation, log lumen for level) or NULL.
# Returns list(step = step, truth = draws with one draw, true scores included).
simulate_test <- function(form, n = 50L, p = 12L, x = NULL, seed = 1L) {
  set.seed(seed)
  if (!is.null(x)) {
    n <- nrow(x)
    p <- ncol(x)
  }
  x <- sim_predictor(form, n, p, x)
  markers <- paste0("m", seq_len(p))
  d_lab <- NULL
  theta <- sim_theta(form, x, p)
  if (form == "activation") d_lab <- exp(theta[, 1] + stats::rnorm(p, sd = 0.2))
  psi <- stats::runif(p, 0.25, 0.5)
  truth <- draws(
    lambda = array(sim_loadings(p, psi), c(p, 2, 1)),
    psi = matrix(psi, 1),
    theta = array(theta, c(p, ncol(theta), 1)),
    f = array(stats::rnorm(n * 2), c(n, 2, 1)),
    s = stats::runif(p, 0.3, 0.6), form = form
  )
  shell <- step(matrix(stats::rnorm(n * p), n, p), x, form, markers, d_lab)
  y <- sim_outcome(shell, truth, 1L, truth@f[, , 1])
  list(step = step(y, x, form, markers, d_lab), truth = truth)
}
