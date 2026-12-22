#' Fit a step with the Rust sampler, align factors, and score new patients.
#' Build and load the compiled package first (from the repository root):
#'   Rscript -e 'rextendr::document("stepfactor"); devtools::load_all("stepfactor")'
#' then devtools::load_all() for this package. `fit_step` needs `stepfactor` attached.

library(purrr)

#' Arguments of the sampler that depend only on the step.
#'
#' (step) -> list
sampler_inputs <- function(step) {
    pr <- step@prior
    n <- nrow(step@y)
    list(
        n = n, p = ncol(step@y), k = pr$k, q = ncol(pr$theta_mean),
        y = as.numeric(step@y),
        x = if (is.null(step@x)) numeric(0) else as.numeric(step@x),
        center = as.numeric(pr$center)
    )
}

#' Start values from least squares and the leading singular vectors.
#'
#' (step, numeric p) -> list
start_values <- function(step, s) {
    theta <- least_squares_theta(step)
    st <- init_factors(scaled_residual(step, theta, s), step@prior$k)
    list(
        lambda = as.numeric(st$lambda), psi = as.numeric(st$psi),
        f = as.numeric(st$f), theta = as.numeric(theta)
    )
}

#' Varimax of the leading rotation-invariant root, signs fixed.
#'
#' (matrix p x k, int) -> matrix p x k
varimax_target <- function(mean_cov, k) {
    e <- eigen(mean_cov, symmetric = TRUE)
    root <- e$vectors[, seq_len(k)] %*% diag(sqrt(pmax(e$values[seq_len(k)], 0)), k)
    target <- unclass(varimax(root)$loadings)
    sweep(target, 2, sign(colSums(target)), "*")
}

#' Posterior mean of Lambda Lambda'.
#'
#' (array p x k x T) -> matrix p x p
mean_loading_product <- function(lambda) {
    p <- dim(lambda)[1]
    flat <- matrix(lambda, p * dim(lambda)[2], dim(lambda)[3])
    k <- dim(lambda)[2]
    total <- map(seq_len(dim(lambda)[3]), \(t) {
        tcrossprod(matrix(flat[, t], p, k))
    }) |> reduce(`+`)
    total / dim(lambda)[3]
}

#' Rotate every draw to the varimax of the posterior mean of Lambda Lambda'.
#'
#' (draws) -> draws
align_factors <- function(d) {
    k <- dim(d@lambda)[2]
    target <- varimax_target(mean_loading_product(d@lambda), k)
    lambda <- d@lambda
    f <- d@f
    for (t in seq_len(dim(lambda)[3])) {
        sv <- svd(crossprod(lambda[, , t], target))
        rot <- sv$u %*% t(sv$v)
        lambda[, , t] <- lambda[, , t] %*% rot
        f[, , t] <- f[, , t] %*% rot
    }
    draws(lambda, d@psi, d@theta, f, d@s, d@form)
}

#' Gibbs sampler in Rust; adaptive joint Metropolis for (log d, log c) during burn-in only.
#' n_mh Metropolis steps per sweep help the slow log d chain; align = TRUE applies varimax.
#'
#' (step, int, int, int, int, bool) -> draws
fit_step <- function(step, iter = 10000L, burn = 2000L, seed = 1L, n_mh = 5L,
                     align = TRUE) {
    # inputs and start values, then the Rust sampler
    s <- fixed_scale(step)
    a <- sampler_inputs(step)
    pr <- step@prior
    out <- stepfactor::sample_step(
        step@form, a$n, a$p, a$k, a$q, a$y, a$x, a$center, s,
        c(pr$lambda_var, pr$psi_shape, pr$psi_rate),
        as.numeric(pr$theta_mean), as.numeric(pr$theta_sd),
        start_values(step, s), as.integer(iter), as.integer(burn),
        as.numeric(seed), as.integer(n_mh)
    )
    # reshape the flat sampler output into draws
    keep <- iter - burn
    d <- draws(
        lambda = array(out$lambda, c(a$p, a$k, keep)),
        psi = matrix(out$psi, keep, a$p),
        theta = array(out$theta, c(a$p, a$q, keep)),
        f = array(out$f, c(a$n, a$k, keep)),
        s = s, form = step@form
    )
    # optional varimax alignment
    if (align) align_factors(d) else d
}

#' Posterior scores of the patients in `step` given each draw of the parameters:
#' f_i | r_i ~ N(V Lambda' Psi^-1 r_i, V), V = (I + Lambda' Psi^-1 Lambda)^-1.
#'
#' (step, draws, int or NULL) -> array n x k x T
score_patients <- function(step, d, seed = NULL) {
    if (!is.null(seed)) set.seed(seed)
    k <- dim(d@lambda)[2]
    nt <- dim(d@lambda)[3]
    out <- array(0, c(nrow(step@y), k, nt))
    for (t in seq_len(nt)) {
        th <- matrix(d@theta[, , t], nrow = dim(d@theta)[1])
        r <- scaled_residual(step, th, d@s)
        out[, , t] <- update_scores(r, matrix(d@lambda[, , t], ncol = k), d@psi[t, ])
    }
    out
}
