#' Fit a step with the Rust sampler and score new patients.
#' Build and load the compiled package first (from the repository root):
#'   Rscript -e 'rextendr::document("stepfactor"); devtools::load_all("stepfactor")'
#' then devtools::load_all() for this package. `fit_step` needs `stepfactor` attached.
#' Start values, the fixed scale and the varimax alignment are shared with R/reference.R.

library(purrr)

#' Gibbs sampler in Rust; adaptive joint Metropolis for (log d, log c) during burn-in only.
#' n_mh Metropolis steps per sweep help the slow log d chain; align = TRUE applies varimax.
#' The scale s is fixed, by default from the data; give fixed_s to test calibration with a
#' known s (see sbc_ranks).
#'
#' (step, int, int, int, int, bool, numeric p) -> draws
fit_step <- function(step, iter = 10000L, burn = 2000L, seed = 1L, n_mh = 5L,
                     align = TRUE, fixed_s = fixed_scale(step)) {
    s <- fixed_s
    pr <- step@prior
    n <- nrow(step@y)
    p <- ncol(step@y)
    k <- pr$k
    q <- ncol(pr$theta_mean)
    # the sampler takes and returns flat column-major vectors
    out <- stepfactor::sample_step(
        step@form, n, p, k, q, as.numeric(step@y),
        if (is.null(step@x)) numeric(0) else as.numeric(step@x),
        as.numeric(pr$center), s,
        c(pr$lambda_var, pr$psi_shape, pr$psi_rate),
        as.numeric(pr$theta_mean), as.numeric(pr$theta_sd),
        map(initial_state(step, s), as.numeric), as.integer(iter), as.integer(burn),
        as.numeric(seed), as.integer(n_mh)
    )
    keep <- iter - burn
    d <- draws(
        lambda = array(out$lambda, c(p, k, keep)),
        psi = matrix(out$psi, keep, p),
        theta = array(out$theta, c(p, q, keep)),
        f = array(out$f, c(n, k, keep)),
        s = s, form = step@form
    )
    if (align) align_draws(d) else d
}

#' Posterior scores of the patients in `step` given each draw of the parameters:
#' f_i | r_i ~ N(V Lambda' Psi^-1 r_i, V), V = (I + Lambda' Psi^-1 Lambda)^-1.
#'
#' (step, draws, int or NULL) -> array n x k x T
score_patients <- function(step, d, seed = NULL) {
    if (!is.null(seed)) set.seed(seed)
    nt <- dim(d@lambda)[3]
    out <- array(0, c(nrow(step@y), dim(d@lambda)[2], nt))
    for (t in seq_len(nt)) {
        par <- draw_at(d, t)
        r <- scaled_residual(step, par$theta, d@s)
        out[, , t] <- update_scores(r, par$lambda, par$psi)
    }
    out
}
