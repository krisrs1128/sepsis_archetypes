#' Simulation of steps from the prior, from draws, and as known-truth test data.
#'
#' Random draws are made in explicit statements, in a fixed order, so the random stream
#' (and so every cached result) does not depend on how a constructor evaluates its arguments.

library(glue)

#' Expected value m_a(x; theta_a) of plan section 2; `center` is used by level only.
#'
#' (string, matrix n x p or NULL, matrix p x q, numeric p, int) -> matrix n x p
mean_value <- function(form, x, theta, center, n = nrow(x)) {
    # each marker's parameter repeated down its column
    col <- function(v) matrix(v, n, length(v), byrow = TRUE)
    switch(form,
        activation = log(exp(x) * col(exp(theta[, 1])) + col(exp(theta[, 2]))),
        level = col(theta[, 1]) + col(theta[, 2]) * sweep(x, 2, center),
        response = col(theta[, 1])
    )
}

#' Expected value m for the patients of a step.
#'
#' (step, matrix p x q) -> matrix n x p
step_mean <- function(step, theta) {
    mean_value(step@form, step@x, theta, step@prior$center, nrow(step@y))
}

#' Outcome y = m + s * (F lambda' + eps) for posterior draw i.
#'
#' (step, draws, int, matrix n x k) -> matrix n x p
sim_outcome <- function(step, d, i, f) {
    n <- nrow(step@y)
    p <- ncol(step@y)
    par <- draw_at(d, i)
    eps <- matrix(rnorm(n * p), n, p) %*% diag(sqrt(par$psi), p)
    step_mean(step, par$theta) + sweep(f %*% t(par$lambda) + eps, 2, d@s, "*")
}

#' New outcome for the same predictor from posterior draw i; new_f = FALSE keeps its scores.
#'
#' (step, draws, int, bool, int or NULL) -> step
simulate_from_draws <- function(step, d, i = 1L, new_f = TRUE, seed = NULL) {
    if (!is.null(seed)) set.seed(seed)
    n <- nrow(step@y)
    k <- dim(d@lambda)[2]
    f <- if (new_f) matrix(rnorm(n * k), n, k) else d@f[, , i]
    modify_step(step, y = sim_outcome(step, d, i, f))
}

#' Samples from the section 2 prior.
#'
#' (step, numeric p, int, int or NULL) -> draws
draw_prior <- function(step, s, n_draws = 1L, seed = NULL) {
    if (!is.null(seed)) set.seed(seed)
    pr <- step@prior
    p <- ncol(step@y)
    n <- nrow(step@y)
    k <- pr$k
    q <- ncol(pr$theta_mean)
    gaussian <- function(dims) array(rnorm(prod(dims)), dims)
    # the order fixes the random stream: theta, lambda, f, psi
    theta <- as.vector(pr$theta_mean) + as.vector(pr$theta_sd) * gaussian(c(p, q, n_draws))
    lambda <- gaussian(c(p, k, n_draws)) * sqrt(pr$lambda_var)
    f <- gaussian(c(n, k, n_draws))
    psi <- 1 / matrix(rgamma(n_draws * p, pr$psi_shape, pr$psi_rate), n_draws, p)
    draws(lambda = lambda, psi = psi, theta = theta, f = f, s = s, form = step@form)
}

#' Outcome simulated from the prior.
#'
#' (step, numeric p, int or NULL) -> step
simulate_from_prior <- function(step, s, seed = NULL) {
    d <- draw_prior(step, s, 1L, seed)
    simulate_from_draws(step, d, 1L, new_f = FALSE)
}

#' Sparse-looking loadings with unit total variance given psi.
#'
#' (int, numeric p) -> matrix p x 2
sim_loadings <- function(p, psi) {
    main <- rep(1:2, length.out = p)
    lam <- matrix(rnorm(p * 2, sd = 0.15), p, 2)
    lam[cbind(seq_len(p), main)] <- runif(p, 0.6, 1) *
        sample(c(-1, 1), p, TRUE) * 1.5
    lam / sqrt(rowSums(lam^2)) * sqrt(1 - psi)
}

#' True mean parameters.
#'
#' (string, matrix n x p, int) -> matrix p x q
sim_theta <- function(form, x, p) {
    switch(form,
        activation = {
            d_lab <- runif(p, 0.3, 0.9)
            cbind(
                log(d_lab) + rnorm(p, sd = 0.2),
                log(d_lab) + apply(x, 2, median) +
                    log(runif(p, 0.3, 1.5))
            )
        },
        level = cbind(rnorm(p, sd = 0.5), rnorm(p, 0.6, 0.3)),
        response = cbind(rnorm(p, sd = 0.3))
    )
}

#' Predictors on the log scale.
#'
#' (string, int, int, matrix or NULL) -> matrix n x p
sim_predictor <- function(form, n, p, x) {
    if (!is.null(x)) {
        return(x)
    }
    if (form == "response") {
        return(NULL)
    }
    centre <- if (form == "activation") runif(p, 1, 5) else runif(p, -1, 1)
    sweep(matrix(rnorm(n * p, sd = 1.2), n, p), 2, centre, "+")
}

#' Test data with known parameters, 50 patients and 12 markers by default.
#'
#' x: matrix of real predictors (log plasma for activation, log lumen for level) or NULL.
#' Returns list(step = step, truth = draws with one draw, true scores included).
#' (string, int, int, matrix or NULL, int) -> list(step, truth)
simulate_test <- function(form, n = 50L, p = 12L, x = NULL, seed = 1L) {
    set.seed(seed)
    # take the dimensions from real predictors when given
    if (!is.null(x)) {
        n <- nrow(x)
        p <- ncol(x)
    }
    # predictors, marker names and true mean parameters
    x <- sim_predictor(form, n, p, x)
    markers <- as.character(glue("m{seq_len(p)}"))
    theta <- sim_theta(form, x, p)
    d_lab <- if (form == "activation") exp(theta[, 1] + rnorm(p, sd = 0.2))
    # the known truth, one draw; the order fixes the random stream
    psi <- runif(p, 0.25, 0.5)
    lambda <- sim_loadings(p, psi)
    f <- matrix(rnorm(n * 2), n, 2)
    s <- runif(p, 0.3, 0.6)
    truth <- draws(
        lambda = array(lambda, c(p, 2, 1)), psi = matrix(psi, 1),
        theta = array(theta, c(p, ncol(theta), 1)), f = array(f, c(n, 2, 1)),
        s = s, form = form
    )
    # a placeholder outcome carries the shape (and consumes random numbers); the
    # returned step gets the simulated outcome and the default prior for it
    shell <- step(matrix(rnorm(n * p), n, p), x, form, markers, d_lab)
    y <- sim_outcome(shell, truth, 1L, f)
    list(step = step(y, x, form, markers, d_lab), truth = truth)
}
