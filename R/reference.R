# Plain R Gibbs sampler (Metropolis for log d, log c) following plan section 2.
# It is the reference the Rust sampler is tested against, so clarity beats speed.

# (matrix n x p, matrix n x p, matrix p x q, numeric p, string, numeric p) -> matrix n x p
# Residuals r = (y - m) / s on the standardized scale.
scaled_residual <- function(step, theta, s) {
  m <- mean_value(step@form, step@x, theta, step@prior$center, nrow(step@y))
  sweep(step@y - m, 2, s, "/")
}

# (step) -> matrix p x q; least squares estimate of the mean parameters
least_squares_theta <- function(step) {
  p <- ncol(step@y)
  pr <- step@prior
  fit_one <- function(a) {
    y <- step@y[, a]
    x <- if (is.null(step@x)) NULL else step@x[, a]
    switch(step@form,
      response = mean(y),
      level = unname(stats::coef(stats::lm(y ~ I(x - pr$center[a])))),
      activation = stats::optim(
        pr$theta_mean[a, ],
        function(th) sum((y - log(exp(th[1]) * exp(x) + exp(th[2])))^2)
      )$par
    )
  }
  q <- ncol(pr$theta_mean)
  matrix(vapply(seq_len(p), fit_one, numeric(q)), p, q, byrow = q > 1)
}

# (step) -> numeric p; scale s fixed at the residual sd of a least squares fit
fixed_scale <- function(step) {
  th <- least_squares_theta(step)
  m <- mean_value(step@form, step@x, th, step@prior$center, nrow(step@y))
  apply(step@y - m, 2, stats::sd)
}

# (matrix n x p, int) -> list(lambda, psi, f); start from the leading singular vectors
init_factors <- function(r, k) {
  n <- nrow(r)
  sv <- svd(r, k, k)
  list(
    lambda = sv$v %*% diag(sv$d[seq_len(k)], k) / sqrt(n),
    psi = rep(0.5, ncol(r)),
    f = sv$u * sqrt(n)
  )
}

# (matrix n x p, matrix p x k, numeric p) -> matrix n x k; f_i | r_i, Lambda, Psi
update_scores <- function(r, lambda, psi) {
  k <- ncol(lambda)
  w <- lambda / psi
  v <- chol2inv(chol(diag(k) + crossprod(lambda, w)))
  mean_f <- r %*% w %*% v
  mean_f + matrix(stats::rnorm(nrow(r) * k), nrow(r)) %*% chol(v)
}

# (matrix n x p, matrix n x k, numeric p, number) -> matrix p x k; lambda_a | f, r
update_loadings <- function(r, f, psi, lambda_var) {
  k <- ncol(f)
  ff <- crossprod(f)
  fr <- crossprod(f, r)
  out <- matrix(0, ncol(r), k)
  for (a in seq_len(ncol(r))) {
    prec <- ff / psi[a] + diag(1 / lambda_var, k)
    ch <- chol(prec)
    mu <- backsolve(ch, backsolve(ch, fr[, a] / psi[a], transpose = TRUE))
    out[a, ] <- mu + backsolve(ch, stats::rnorm(k))
  }
  out
}

# (matrix n x p, matrix n x k, matrix p x k, list) -> numeric p; psi_a | r, f, lambda
update_noise <- function(r, f, lambda, prior) {
  sse <- colSums((r - f %*% t(lambda))^2)
  1 / stats::rgamma(
    ncol(r), prior$psi_shape + nrow(r) / 2, prior$psi_rate + sse / 2
  )
}

# (step, matrix n x p, matrix p x k, numeric p, numeric p) -> matrix p x q
# Normal conditional of the linear mean parameters given the factor part of y.
update_linear_theta <- function(step, f, lambda, psi, s) {
  pr <- step@prior
  p <- ncol(step@y)
  n <- nrow(step@y)
  q <- ncol(pr$theta_mean)
  common <- f %*% t(lambda)
  out <- matrix(0, p, q)
  for (a in seq_len(p)) {
    u <- step@y[, a] - s[a] * common[, a]
    design <- if (q == 1) matrix(1, n, 1) else cbind(1, step@x[, a] - pr$center[a])
    noise <- s[a]^2 * psi[a]
    prec <- crossprod(design) / noise + diag(1 / pr$theta_sd[a, ]^2, q)
    ch <- chol(prec)
    rhs <- crossprod(design, u) / noise + pr$theta_mean[a, ] / pr$theta_sd[a, ]^2
    mu <- backsolve(ch, backsolve(ch, rhs, transpose = TRUE))
    out[a, ] <- mu + backsolve(ch, stats::rnorm(q))
  }
  out
}

# (step, matrix p x 2, matrix n x p, matrix p x k, numeric p, numeric p, matrix p x 2)
# -> list(theta, accepted); random-walk Metropolis on (log d, log c), one coordinate at a time
update_activation_theta <- function(step, theta, f, lambda, psi, s, scale) {
  pr <- step@prior
  common <- f %*% t(lambda)
  log_post <- function(th) {
    r <- scaled_residual(step, th, s)
    -colSums((r - common)^2) / (2 * psi) -
      rowSums(((th - pr$theta_mean) / pr$theta_sd)^2) / 2
  }
  current <- log_post(theta)
  accepted <- matrix(FALSE, nrow(theta), 2)
  for (q in 1:2) {
    prop <- theta
    prop[, q] <- prop[, q] + stats::rnorm(nrow(theta)) * scale[, q]
    cand <- log_post(prop)
    acc <- log(stats::runif(nrow(theta))) < cand - current
    theta[acc, ] <- prop[acc, ]
    current[acc] <- cand[acc]
    accepted[, q] <- acc
  }
  list(theta = theta, accepted = accepted)
}

# (draws) -> draws; rotate every draw to the varimax of the posterior mean of Lambda Lambda'
align_draws <- function(d) {
  k <- dim(d@lambda)[2]
  nt <- dim(d@lambda)[3]
  mean_cov <- Reduce(`+`, lapply(seq_len(nt), function(t) tcrossprod(d@lambda[, , t]))) / nt
  e <- eigen(mean_cov, symmetric = TRUE)
  root <- e$vectors[, 1:k] %*% diag(sqrt(pmax(e$values[1:k], 0)), k)
  target <- unclass(stats::varimax(root)$loadings)
  target <- sweep(target, 2, sign(colSums(target)), "*")
  lambda <- d@lambda
  f <- d@f
  for (t in seq_len(nt)) {
    sv <- svd(crossprod(lambda[, , t], target))
    rot <- sv$u %*% t(sv$v)
    lambda[, , t] <- lambda[, , t] %*% rot
    f[, , t] <- f[, , t] %*% rot
  }
  draws(lambda, d@psi, d@theta, f, d@s, d@form)
}

# (step, int, int, int or NULL) -> draws; Gibbs sampler, post-burn draws aligned by varimax
fit_reference <- function(step, iter = 3000L, burn = 1000L, seed = 1L) {
  set.seed(seed)
  pr <- step@prior
  n <- nrow(step@y)
  p <- ncol(step@y)
  k <- pr$k
  q <- ncol(pr$theta_mean)
  s <- fixed_scale(step)
  theta <- least_squares_theta(step)
  st <- init_factors(scaled_residual(step, theta, s), k)
  lambda <- st$lambda
  psi <- st$psi
  f <- st$f
  scale <- matrix(0.1, p, 2)
  keep <- iter - burn
  out <- list(
    lambda = array(0, c(p, k, keep)), psi = matrix(0, keep, p),
    theta = array(0, c(p, q, keep)), f = array(0, c(n, k, keep))
  )
  for (t in seq_len(iter)) {
    r <- scaled_residual(step, theta, s)
    f <- update_scores(r, lambda, psi)
    lambda <- update_loadings(r, f, psi, pr$lambda_var)
    psi <- update_noise(r, f, lambda, pr)
    if (step@form == "activation") {
      up <- update_activation_theta(step, theta, f, lambda, psi, s, scale)
      theta <- up$theta
      # adapt the proposal only during burn-in so the chain stays valid
      if (t <= burn) scale <- scale * exp((up$accepted - 0.4) * 0.1)
    } else {
      theta <- update_linear_theta(step, f, lambda, psi, s)
    }
    if (t > burn) {
      i <- t - burn
      out$lambda[, , i] <- lambda
      out$psi[i, ] <- psi
      out$theta[, , i] <- theta
      out$f[, , i] <- f
    }
  }
  align_draws(draws(out$lambda, out$psi, out$theta, out$f, s, step@form))
}
