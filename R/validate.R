#' Validation of the step factor models: recovery, calibration, leave-one-out, comparison.
#' Every study takes a `fitter(step, iter, burn, seed) -> draws`, so the Rust sampler
#' can replace the R reference without code changes.

library(purrr)
library(glue)
library(posterior, include.only = c("ess_bulk", "mcse_mean", "rhat"))
library(loo)

# ---- helpers ---------------------------------------------------------------

#' Log of the mean of exp(x), stable.
#'
#' (matrix) -> number
log_mean_exp <- function(x) {
    m <- max(x)
    m + log(mean(exp(x - m)))
}

#' Share of each marker's residual variance due to the factors.
#'
#' (draws) -> matrix T x p
communality <- function(d) {
    ss <- t(apply(d@lambda^2, c(1, 3), sum))
    ss / (ss + d@psi)
}

#' Rotation-free parameters: theta, psi, communality.
#'
#' (draws) -> list of T x m matrices
param_matrices <- function(d) {
    nt <- dim(d@theta)[3]
    theta <- t(matrix(d@theta, ncol = nt))
    colnames(theta) <- as.character(glue(
        "theta{rep(seq_len(dim(d@theta)[2]), each = dim(d@theta)[1])}",
        "_{rep(seq_len(dim(d@theta)[1]), dim(d@theta)[2])}"
    ))
    # original-scale noise variance, comparable across fits with different fixed s
    psi <- sweep(d@psi, 2, d@s^2, "*")
    colnames(psi) <- as.character(glue("psi_{seq_len(ncol(psi))}"))
    comm <- communality(d)
    colnames(comm) <- as.character(glue("comm_{seq_len(ncol(comm))}"))
    list(theta = theta, psi = psi, communality = comm)
}

#' The rows `idx` of a step, same prior.
#'
#' (step, integer) -> step
subset_step <- function(step, idx) {
    x <- if (is.null(step@x)) NULL else step@x[idx, , drop = FALSE]
    step(step@y[idx, , drop = FALSE], x, step@form, step@markers, step@d_lab, step@prior)
}

#' Balanced random fold labels.
#'
#' (int, int, int or NULL) -> integer n
make_folds <- function(n, n_folds, seed = NULL) {
    if (!is.null(seed)) set.seed(seed)
    sample(rep_len(seq_len(n_folds), n))
}

# ---- recovery of scores and intervals --------------------------------------

#' Per true factor, multiple correlation of the true scores with the posterior-mean
#' scores (invariant to rotation, order and sign).
#'
#' (draws truth, draws fit) -> numeric k
score_correlation <- function(truth, d) {
    f_true <- truth@f[, , 1]
    f_hat <- apply(d@f, 1:2, mean)
    map_dbl(seq_len(ncol(f_true)), \(j) {
        cor(f_true[, j], fitted(lm(f_true[, j] ~ f_hat)))
    })
}

#' Share of markers whose true theta[, column] lies in the central `level` interval.
#'
#' (draws truth, draws fit, number, int) -> number
theta_coverage <- function(truth, d, level = 0.9, column = 1L) {
    a <- (1 - level) / 2
    q <- apply(d@theta[, column, ], 1, quantile, c(a, 1 - a))
    tr <- truth@theta[, column, 1]
    mean(q[1, ] <= tr & tr <= q[2, ])
}

#' Smallest bulk ESS within each parameter group and overall.
#'
#' (draws) -> named numeric
ess_summary <- function(d) {
    pm <- param_matrices(d)
    group_min <- map_dbl(pm, \(m) {
        min(apply(m, 2, \(v) suppressWarnings(ess_bulk(v))))
    })
    c(group_min, min = min(group_min))
}

#' Simulate, fit and score one recovery dataset.
#'
#' (int, string, int, int, matrix or NULL, function, int, int, int) -> data.frame row
recovery_one <- function(i, form, n, p, x, fitter, iter, burn, seed0) {
    sim <- simulate_test(form, n = n, p = p, x = x, seed = seed0 + i)
    d <- fitter(sim$step, iter = iter, burn = burn, seed = seed0 + i)
    cor <- score_correlation(sim$truth, d)
    data.frame(
        sim = i, cor_1 = cor[1], cor_2 = cor[2],
        coverage = theta_coverage(sim$truth, d, 0.9),
        min_ess = ess_summary(d)[["min"]]
    )
}

#' One row per simulated dataset with score correlations, coverage, min ESS.
#'
#' (string, int, int, int, matrix or NULL, function, int, int, int) -> data.frame
recovery_study <- function(form, n_sims = 20L, n = 50L, p = 12L, x = NULL,
                           fitter = fit_reference, iter = 2000L, burn = 1000L,
                           seed0 = 100L) {
    map(seq_len(n_sims), \(i) recovery_one(i, form, n, p, x, fitter, iter, burn, seed0)) |>
        list_rbind()
}

#' Section 4 pass/fail for scores, coverage, ESS.
#'
#' (data.frame, string) -> named logical
recovery_verdict <- function(study, form) {
    threshold <- if (form == "activation") 0.90 else 0.88
    c(
        scores = median(c(study$cor_1, study$cor_2)) >= threshold,
        coverage = mean(study$coverage) >= 0.85 && mean(study$coverage) <= 0.95,
        ess = min(study$min_ess) >= 400
    )
}

# ---- simulation-based calibration ------------------------------------------

#' Shell with a fixed prior that does not depend on the outcome.
#'
#' (string, int, int) -> step
sbc_shell <- function(form, n, p) {
    x <- sim_predictor(form, n, p, NULL)
    y0 <- if (form == "activation") x else matrix(rnorm(n * p), n, p)
    d_lab <- if (form == "activation") runif(p, 0.3, 0.9) else NULL
    markers <- as.character(glue("m{seq_len(p)}"))
    shell <- step(y0, x, form, markers, d_lab)
    if (form == "activation") shell@prior$theta_mean[, 2] <- apply(x, 2, median)
    step(y0, x, form, markers, d_lab, shell@prior)
}

#' Rank-statistic targets of one truth: theta, psi, communality.
#'
#' (draws, int) -> numeric
sbc_targets <- function(d) {
    pm <- param_matrices(d)
    unlist(map(pm, \(m) m[1, ]))
}

#' Evaluates `code` with the fixed noise scale of the samplers replaced by `s`, then
#' restores it. Used only to test calibration given s.
#'
#' (numeric p, expression) -> value
with_known_scale <- function(s, code) {
    env <- environment(fixed_scale)
    orig <- get("fixed_scale", envir = env)
    locked <- bindingIsLocked("fixed_scale", env)
    if (locked) unlockBinding("fixed_scale", env)
    assign("fixed_scale", function(step) s, envir = env)
    on.exit({
        assign("fixed_scale", orig, envir = env)
        if (locked) lockBinding("fixed_scale", env)
    })
    force(code)
}

#' Ranks in (0, 1) of one truth's parameters among the thinned posterior draws.
#'
#' (int, string, int, int, function, int, int, int, int, logical) -> numeric
sbc_rank_one <- function(i, form, n, p, fitter, iter, burn, thin, seed0, known_scale) {
    # simulate one truth and its outcome from the prior
    set.seed(seed0 + i)
    shell <- sbc_shell(form, n, p)
    s <- runif(p, 0.3, 0.6)
    truth <- draw_prior(shell, s, 1L)
    sim <- with_outcome(shell, sim_outcome(shell, truth, 1L, truth@f[, , 1]))
    # fit, optionally with the true noise scale
    fit <- function() fitter(sim, iter = iter, burn = burn, seed = seed0 + i)
    d <- if (known_scale) with_known_scale(s, fit()) else fit()
    # thin the posterior draws
    keep <- seq(1L, dim(d@lambda)[3], by = thin)
    thinned <- draws(
        d@lambda[, , keep, drop = FALSE], d@psi[keep, , drop = FALSE],
        d@theta[, , keep, drop = FALSE], d@f[, , keep, drop = FALSE], d@s, d@form
    )
    # rank of each true parameter among the posterior draws
    post <- do.call(cbind, param_matrices(thinned))
    tr <- sbc_targets(truth)
    (colSums(sweep(post, 2, tr, "<")) + 0.5) / (nrow(post) + 1)
}

#' Ranks in (0, 1) of prior draws among thinned posterior draws, one row per simulation.
#' The sampler fixes s from the data, which the prior does not include, so ranks are
#' only approximately uniform (psi is distorted). With known_scale = TRUE the sampler
#' is given the true s, the exact calibration test.
#'
#' (string, ...) -> matrix n_sims x (p (q + 2))
sbc_ranks <- function(form, n_sims = 300L, n = 50L, p = 12L, fitter = fit_reference,
                      iter = 2000L, burn = 1000L, thin = 10L, seed0 = 1000L,
                      known_scale = TRUE) {
    rows <- map(seq_len(n_sims), \(i) {
        sbc_rank_one(i, form, n, p, fitter, iter, burn, thin, seed0, known_scale)
    })
    # no purrr equivalent that keeps the unnamed matrix rows
    do.call(rbind, rows)
}

#' Kolmogorov-Smirnov p-value of uniformity per column.
#'
#' (matrix) -> named numeric
sbc_pvalues <- function(ranks) {
    apply(ranks, 2, \(r) suppressWarnings(ks.test(r, "punif")$p.value))
}

# ---- independence of activation and response -------------------------------

#' Spearman correlations between the activation and response scores of one pair of fits.
#'
#' (int, int, int, matrix or NULL, function, int, int, int) -> data.frame row
independence_one <- function(i, n, p, x, fitter, iter, burn, seed0) {
    act <- simulate_test("activation", n = n, p = p, x = x, seed = seed0 + i)
    res <- simulate_test("response", n = n, p = p, seed = seed0 + 1000L + i)
    fa <- apply(fitter(act$step, iter = iter, burn = burn, seed = i)@f, 1:2, mean)
    fr <- apply(fitter(res$step, iter = iter, burn = burn, seed = i)@f, 1:2, mean)
    rho <- cor(fa, fr, method = "spearman")
    out <- data.frame(sim = i, rho_11 = rho[1, 1], rho_12 = rho[1, 2])
    out$rho_21 <- rho[2, 1]
    out$rho_22 <- rho[2, 2]
    out
}

#' Spearman correlations between the activation and response scores of the same patients.
#'
#' (int, int, int, matrix or NULL, function, int, int, int) -> data.frame
independence_study <- function(n_sims = 20L, n = 50L, p = 12L, x = NULL,
                               fitter = fit_reference, iter = 2000L, burn = 1000L,
                               seed0 = 500L) {
    map(seq_len(n_sims), \(i) independence_one(i, n, p, x, fitter, iter, burn, seed0)) |>
        list_rbind()
}

#' Mean and median absolute rank correlation.
#'
#' (data.frame) -> named numeric
independence_summary <- function(study) {
    rho <- unlist(study[as.character(glue("rho_{c('11', '12', '21', '22')}"))])
    c(mean_rho = mean(rho), median_abs_rho = median(abs(rho)))
}

# ---- pure noise ------------------------------------------------------------

#' Posterior mean share of each marker explained by the factors.
#'
#' (draws) -> numeric p
explained_share <- function(d) colMeans(communality(d))

#' Largest explained share of any marker for one dataset whose truth has no factors.
#'
#' (int, string, int, int, function, int, int, int) -> data.frame row
noise_one <- function(i, form, n, p, fitter, iter, burn, seed0) {
    sim <- simulate_test(form, n = n, p = p, seed = seed0 + i)
    # zero out the loadings of the truth
    flat <- draws(
        sim$truth@lambda * 0, sim$truth@psi, sim$truth@theta,
        sim$truth@f, sim$truth@s, form
    )
    y <- sim_outcome(sim$step, flat, 1L, flat@f[, , 1])
    d <- fitter(with_outcome(sim$step, y), iter = iter, burn = burn, seed = i)
    data.frame(sim = i, max_share = max(explained_share(d)))
}

#' Largest explained share of any marker when the truth has no factors.
#'
#' (string, int, int, int, function, int, int, int) -> data.frame
noise_study <- function(form, n_sims = 20L, n = 50L, p = 12L, fitter = fit_reference,
                        iter = 2000L, burn = 1000L, seed0 = 2000L) {
    map(seq_len(n_sims), \(i) noise_one(i, form, n, p, fitter, iter, burn, seed0)) |>
        list_rbind()
}

#' Median and 95th percentile of the largest share.
#'
#' (data.frame) -> named numeric
noise_summary <- function(study) {
    c(
        median = median(study$max_share),
        p95 = unname(quantile(study$max_share, 0.95))
    )
}

# ---- sampler agreement -----------------------------------------------------

#' Posterior means compared in units of Monte Carlo error.
#'
#' (draws, draws) -> data.frame
sampler_agreement <- function(a, b) {
    pa <- do.call(cbind, param_matrices(a))
    pb <- do.call(cbind, param_matrices(b))
    mean_a <- colMeans(pa)
    mean_b <- colMeans(pb)
    mcse_a <- apply(pa, 2, mcse_mean)
    mcse_b <- apply(pb, 2, mcse_mean)
    den <- sqrt(mcse_a^2 + mcse_b^2)
    data.frame(
        param = colnames(pa), mean_a = mean_a, mean_b = mean_b,
        mcse_a = mcse_a, mcse_b = mcse_b,
        z = ifelse(den > 0, (mean_a - mean_b) / den, 0),
        row.names = NULL
    )
}

#' All posterior means agree within z_max MC errors.
#'
#' (data.frame, number) -> logical
agreement_ok <- function(agreement, z_max = 4) all(abs(agreement$z) < z_max)

# ---- leave-one-out ---------------------------------------------------------

#' Log p(y_i | theta, Lambda, psi) with f_i integrated out:
#' y_i ~ N(m_i, diag(s) (Psi + Lambda Lambda') diag(s)).
#'
#' (step, draws) -> matrix T x n
marginal_loglik <- function(step, d) {
    n <- nrow(step@y)
    p <- ncol(step@y)
    nt <- dim(d@lambda)[3]
    ll <- matrix(0, nt, n)
    for (t in seq_len(nt)) {
        # standardized residuals and marginal covariance for draw t
        th <- matrix(d@theta[, , t], nrow = p)
        r <- scaled_residual(step, th, d@s)
        sigma <- diag(d@psi[t, ], p) + tcrossprod(matrix(d@lambda[, , t], nrow = p))
        ch <- chol(sigma)
        z <- backsolve(ch, t(r), transpose = TRUE)
        # the s_a scaling enters as a Jacobian, -sum(log s)
        ll[t, ] <- -0.5 * (p * log(2 * pi) + colSums(z^2)) -
            sum(log(diag(ch))) - sum(log(d@s))
    }
    ll
}

#' PSIS-LOO elpd and Pareto k per patient.
#'
#' (step, draws, number) -> data.frame
loo_patients <- function(step, d, k_threshold = 0.7) {
    ll <- marginal_loglik(step, d)
    r_eff <- relative_eff(exp(sweep(ll, 2, apply(ll, 2, max))), chain_id = rep(1L, nrow(ll)))
    fit <- suppressWarnings(loo(ll, r_eff = r_eff, cores = 1))
    k <- fit$diagnostics$pareto_k
    data.frame(
        patient = seq_len(ncol(ll)),
        elpd_loo = fit$pointwise[, "elpd_loo"],
        pareto_k = k,
        flagged = k > k_threshold
    )
}

#' Exact log predictive density of patient i from a fit without that patient.
#'
#' (step, int, function, int, int, int) -> number
exact_loo <- function(step, i, fitter = fit_reference, iter = 2000L, burn = 1000L,
                      seed = 1L) {
    d <- fitter(subset_step(step, -i), iter = iter, burn = burn, seed = seed)
    log_mean_exp(marginal_loglik(subset_step(step, i), d))
}

#' Adds elpd_exact for flagged patients and elpd_final, which uses the exact value
#' where one exists.
#'
#' (step, data.frame, function, int, int, int) -> data.frame
refit_flagged <- function(step, loo_table, fitter = fit_reference, iter = 2000L,
                          burn = 1000L, seed = 1L) {
    loo_table$elpd_exact <- NA_real_
    for (i in which(loo_table$flagged)) {
        loo_table$elpd_exact[i] <- exact_loo(step, i, fitter, iter, burn, seed)
    }
    loo_table$elpd_final <- ifelse(
        is.na(loo_table$elpd_exact), loo_table$elpd_loo, loo_table$elpd_exact
    )
    loo_table
}

# ---- model comparison ------------------------------------------------------

#' Held-out log density per patient from K-fold cross-validation.
#'
#' (step, int, function, int, int, int) -> numeric n
cv_elpd <- function(step, n_folds = 5L, fitter = fit_reference, iter = 2000L,
                    burn = 1000L, seed = 1L) {
    folds <- make_folds(nrow(step@y), n_folds, seed)
    out <- numeric(nrow(step@y))
    for (k in seq_len(n_folds)) {
        # fit without fold k, score the held-out patients
        test <- which(folds == k)
        d <- fitter(subset_step(step, -test), iter = iter, burn = burn, seed = seed)
        ll <- marginal_loglik(subset_step(step, test), d)
        out[test] <- apply(ll, 2, log_mean_exp)
    }
    out
}

#' Models ordered by total held-out log density, with the difference to the best and
#' its standard error.
#'
#' (named list of numeric n) -> data.frame
model_table <- function(elpds) {
    totals <- map_dbl(elpds, sum)
    best <- elpds[[which.max(totals)]]
    tab <- data.frame(
        model = names(elpds), elpd = unname(totals),
        elpd_diff = unname(totals - max(totals)),
        se_diff = map_dbl(elpds, \(e) sqrt(length(e) * var(e - best))),
        row.names = NULL
    )
    tab[order(-tab$elpd), ]
}
