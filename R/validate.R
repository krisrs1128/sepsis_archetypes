# Validation of the step factor models: recovery, calibration, leave-one-out, comparison.
# Every study takes a `fitter(step, iter, burn, seed) -> draws`, so the Rust sampler
# can replace the R reference without code changes.

# ---- helpers ---------------------------------------------------------------

# (matrix) -> number; log of the mean of exp(x), stable
log_mean_exp <- function(x) {
    m <- max(x)
    m + log(mean(exp(x - m)))
}

# (draws) -> matrix T x p; share of each marker's residual variance due to the factors
communality <- function(d) {
    ss <- t(apply(d@lambda^2, c(1, 3), sum))
    ss / (ss + d@psi)
}

# (draws) -> list of T x m matrices: theta, psi, communality (rotation-free parameters)
param_matrices <- function(d) {
    nt <- dim(d@theta)[3]
    theta <- t(matrix(d@theta, ncol = nt))
    colnames(theta) <- paste0(
        "theta", rep(seq_len(dim(d@theta)[2]), each = dim(d@theta)[1]),
        "_", rep(seq_len(dim(d@theta)[1]), dim(d@theta)[2])
    )
    # original-scale noise variance, comparable across fits with different fixed s
    psi <- sweep(d@psi, 2, d@s^2, "*")
    colnames(psi) <- paste0("psi_", seq_len(ncol(psi)))
    comm <- communality(d)
    colnames(comm) <- paste0("comm_", seq_len(ncol(comm)))
    list(theta = theta, psi = psi, communality = comm)
}

# (step, integer) -> step; the rows `idx` of a step, same prior
subset_step <- function(step, idx) {
    x <- if (is.null(step@x)) NULL else step@x[idx, , drop = FALSE]
    step(step@y[idx, , drop = FALSE], x, step@form, step@markers, step@d_lab, step@prior)
}

# (int, int, int or NULL) -> integer n; balanced random fold labels
make_folds <- function(n, n_folds, seed = NULL) {
    if (!is.null(seed)) set.seed(seed)
    sample(rep_len(seq_len(n_folds), n))
}

# ---- recovery of scores and intervals --------------------------------------

# (draws truth, draws fit) -> numeric k; per true factor, multiple correlation of the
# true scores with the posterior-mean scores (invariant to rotation, order and sign)
score_correlation <- function(truth, d) {
    f_true <- truth@f[, , 1]
    f_hat <- apply(d@f, 1:2, mean)
    vapply(seq_len(ncol(f_true)), function(j) {
        stats::cor(f_true[, j], stats::fitted(stats::lm(f_true[, j] ~ f_hat)))
    }, numeric(1))
}

# (draws truth, draws fit, number, int) -> number; share of markers whose true
# theta[, column] lies in the central `level` interval
theta_coverage <- function(truth, d, level = 0.9, column = 1L) {
    a <- (1 - level) / 2
    q <- apply(d@theta[, column, ], 1, stats::quantile, c(a, 1 - a))
    tr <- truth@theta[, column, 1]
    mean(q[1, ] <= tr & tr <= q[2, ])
}

# (draws) -> named numeric; smallest bulk ESS within each parameter group and overall
ess_summary <- function(d) {
    pm <- param_matrices(d)
    group_min <- vapply(pm, function(m) {
        min(apply(m, 2, function(v) suppressWarnings(posterior::ess_bulk(v))))
    }, numeric(1))
    c(group_min, min = min(group_min))
}

# (string, int, int, int, matrix or NULL, function, int, int, int)
# -> data.frame, one row per simulated dataset with score correlations, coverage, min ESS
recovery_study <- function(form, n_sims = 20L, n = 50L, p = 12L, x = NULL,
                           fitter = fit_reference, iter = 2000L, burn = 1000L,
                           seed0 = 100L) {
    rows <- lapply(seq_len(n_sims), function(i) {
        sim <- simulate_test(form, n = n, p = p, x = x, seed = seed0 + i)
        d <- fitter(sim$step, iter = iter, burn = burn, seed = seed0 + i)
        cor <- score_correlation(sim$truth, d)
        data.frame(
            sim = i, cor_1 = cor[1], cor_2 = cor[2],
            coverage = theta_coverage(sim$truth, d, 0.9),
            min_ess = ess_summary(d)[["min"]]
        )
    })
    do.call(rbind, rows)
}

# (data.frame, string) -> named logical; section 4 pass/fail for scores, coverage, ESS
recovery_verdict <- function(study, form) {
    threshold <- if (form == "activation") 0.90 else 0.88
    c(
        scores = stats::median(c(study$cor_1, study$cor_2)) >= threshold,
        coverage = mean(study$coverage) >= 0.85 && mean(study$coverage) <= 0.95,
        ess = min(study$min_ess) >= 400
    )
}

# ---- simulation-based calibration ------------------------------------------

# (string, int, int) -> step; shell with a fixed prior that does not depend on the outcome
sbc_shell <- function(form, n, p) {
    x <- sim_predictor(form, n, p, NULL)
    y0 <- if (form == "activation") x else matrix(stats::rnorm(n * p), n, p)
    d_lab <- if (form == "activation") stats::runif(p, 0.3, 0.9) else NULL
    markers <- paste0("m", seq_len(p))
    shell <- step(y0, x, form, markers, d_lab)
    if (form == "activation") shell@prior$theta_mean[, 2] <- apply(x, 2, stats::median)
    step(y0, x, form, markers, d_lab, shell@prior)
}

# (draws, int) -> numeric; rank-statistic targets of one truth: theta, psi, communality
sbc_targets <- function(d) {
    pm <- param_matrices(d)
    unlist(lapply(pm, function(m) m[1, ]))
}

# (numeric p, expression) -> value; evaluates `code` with the fixed noise scale of the
# samplers replaced by `s`, then restores it. Used only to test calibration given s.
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

# (string, ...) -> matrix n_sims x (p (q + 2)); ranks in (0, 1) of prior draws among
# thinned posterior draws. The sampler fixes s from the data, which the prior does not
# include, so ranks are only approximately uniform (psi is distorted). With
# known_scale = TRUE the sampler is given the true s, the exact calibration test.
sbc_ranks <- function(form, n_sims = 300L, n = 50L, p = 12L, fitter = fit_reference,
                      iter = 2000L, burn = 1000L, thin = 10L, seed0 = 1000L,
                      known_scale = TRUE) {
    rows <- lapply(seq_len(n_sims), function(i) {
        set.seed(seed0 + i)
        shell <- sbc_shell(form, n, p)
        s <- stats::runif(p, 0.3, 0.6)
        truth <- draw_prior(shell, s, 1L)
        sim <- with_outcome(shell, sim_outcome(shell, truth, 1L, truth@f[, , 1]))
        fit <- function() fitter(sim, iter = iter, burn = burn, seed = seed0 + i)
        d <- if (known_scale) with_known_scale(s, fit()) else fit()
        keep <- seq(1L, dim(d@lambda)[3], by = thin)
        thinned <- draws(
            d@lambda[, , keep, drop = FALSE], d@psi[keep, , drop = FALSE],
            d@theta[, , keep, drop = FALSE], d@f[, , keep, drop = FALSE], d@s, d@form
        )
        post <- do.call(cbind, param_matrices(thinned))
        tr <- sbc_targets(truth)
        (colSums(sweep(post, 2, tr, "<")) + 0.5) / (nrow(post) + 1)
    })
    do.call(rbind, rows)
}

# (matrix) -> named numeric; Kolmogorov-Smirnov p-value of uniformity per column
sbc_pvalues <- function(ranks) {
    apply(ranks, 2, function(r) suppressWarnings(stats::ks.test(r, "punif")$p.value))
}

# ---- independence of activation and response -------------------------------

# (int, int, int, matrix or NULL, function, int, int, int) -> data.frame;
# Spearman correlations between the activation and response scores of the same patients
independence_study <- function(n_sims = 20L, n = 50L, p = 12L, x = NULL,
                               fitter = fit_reference, iter = 2000L, burn = 1000L,
                               seed0 = 500L) {
    rows <- lapply(seq_len(n_sims), function(i) {
        act <- simulate_test("activation", n = n, p = p, x = x, seed = seed0 + i)
        res <- simulate_test("response", n = n, p = p, seed = seed0 + 1000L + i)
        fa <- apply(fitter(act$step, iter = iter, burn = burn, seed = i)@f, 1:2, mean)
        fr <- apply(fitter(res$step, iter = iter, burn = burn, seed = i)@f, 1:2, mean)
        rho <- stats::cor(fa, fr, method = "spearman")
        out <- data.frame(sim = i, rho_11 = rho[1, 1], rho_12 = rho[1, 2])
        out$rho_21 <- rho[2, 1]
        out$rho_22 <- rho[2, 2]
        out
    })
    do.call(rbind, rows)
}

# (data.frame) -> named numeric; mean and median absolute rank correlation
independence_summary <- function(study) {
    rho <- unlist(study[paste0("rho_", c("11", "12", "21", "22"))])
    c(mean_rho = mean(rho), median_abs_rho = stats::median(abs(rho)))
}

# ---- pure noise ------------------------------------------------------------

# (draws) -> numeric p; posterior mean share of each marker explained by the factors
explained_share <- function(d) colMeans(communality(d))

# (string, int, int, int, function, int, int, int) -> data.frame;
# largest explained share of any marker when the truth has no factors
noise_study <- function(form, n_sims = 20L, n = 50L, p = 12L, fitter = fit_reference,
                        iter = 2000L, burn = 1000L, seed0 = 2000L) {
    rows <- lapply(seq_len(n_sims), function(i) {
        sim <- simulate_test(form, n = n, p = p, seed = seed0 + i)
        flat <- draws(
            sim$truth@lambda * 0, sim$truth@psi, sim$truth@theta,
            sim$truth@f, sim$truth@s, form
        )
        y <- sim_outcome(sim$step, flat, 1L, flat@f[, , 1])
        d <- fitter(with_outcome(sim$step, y), iter = iter, burn = burn, seed = i)
        data.frame(sim = i, max_share = max(explained_share(d)))
    })
    do.call(rbind, rows)
}

# (data.frame) -> named numeric; median and 95th percentile of the largest share
noise_summary <- function(study) {
    c(
        median = stats::median(study$max_share),
        p95 = unname(stats::quantile(study$max_share, 0.95))
    )
}

# ---- sampler agreement -----------------------------------------------------

# (draws, draws) -> data.frame; posterior means compared in units of Monte Carlo error
sampler_agreement <- function(a, b) {
    pa <- do.call(cbind, param_matrices(a))
    pb <- do.call(cbind, param_matrices(b))
    mean_a <- colMeans(pa)
    mean_b <- colMeans(pb)
    mcse_a <- apply(pa, 2, posterior::mcse_mean)
    mcse_b <- apply(pb, 2, posterior::mcse_mean)
    den <- sqrt(mcse_a^2 + mcse_b^2)
    data.frame(
        param = colnames(pa), mean_a = mean_a, mean_b = mean_b,
        mcse_a = mcse_a, mcse_b = mcse_b,
        z = ifelse(den > 0, (mean_a - mean_b) / den, 0),
        row.names = NULL
    )
}

# (data.frame, number) -> logical; all posterior means agree within z_max MC errors
agreement_ok <- function(agreement, z_max = 4) all(abs(agreement$z) < z_max)

# ---- leave-one-out ---------------------------------------------------------

# (step, draws) -> matrix T x n; log p(y_i | theta, Lambda, psi) with f_i integrated out
# y_i ~ N(m_i, diag(s) (Psi + Lambda Lambda') diag(s))
marginal_loglik <- function(step, d) {
    n <- nrow(step@y)
    p <- ncol(step@y)
    nt <- dim(d@lambda)[3]
    ll <- matrix(0, nt, n)
    for (t in seq_len(nt)) {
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

# (step, draws, number) -> data.frame; PSIS-LOO elpd and Pareto k per patient
loo_patients <- function(step, d, k_threshold = 0.7) {
    ll <- marginal_loglik(step, d)
    r_eff <- loo::relative_eff(exp(sweep(ll, 2, apply(ll, 2, max))), chain_id = rep(1L, nrow(ll)))
    fit <- suppressWarnings(loo::loo(ll, r_eff = r_eff, cores = 1))
    k <- fit$diagnostics$pareto_k
    data.frame(
        patient = seq_len(ncol(ll)),
        elpd_loo = fit$pointwise[, "elpd_loo"],
        pareto_k = k,
        flagged = k > k_threshold
    )
}

# (step, int, function, int, int, int) -> number; exact log predictive density of
# patient i from a fit without that patient
exact_loo <- function(step, i, fitter = fit_reference, iter = 2000L, burn = 1000L,
                      seed = 1L) {
    d <- fitter(subset_step(step, -i), iter = iter, burn = burn, seed = seed)
    log_mean_exp(marginal_loglik(subset_step(step, i), d))
}

# (step, data.frame, function, int, int, int) -> data.frame; adds elpd_exact for flagged
# patients and elpd_final, which uses the exact value where one exists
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

# (step, int, function, int, int, int) -> numeric n; held-out log density per patient
# from K-fold cross-validation
cv_elpd <- function(step, n_folds = 5L, fitter = fit_reference, iter = 2000L,
                    burn = 1000L, seed = 1L) {
    folds <- make_folds(nrow(step@y), n_folds, seed)
    out <- numeric(nrow(step@y))
    for (k in seq_len(n_folds)) {
        test <- which(folds == k)
        d <- fitter(subset_step(step, -test), iter = iter, burn = burn, seed = seed)
        ll <- marginal_loglik(subset_step(step, test), d)
        out[test] <- apply(ll, 2, log_mean_exp)
    }
    out
}

# (named list of numeric n) -> data.frame; models ordered by total held-out log density,
# with the difference to the best and its standard error
model_table <- function(elpds) {
    totals <- vapply(elpds, sum, numeric(1))
    best <- elpds[[which.max(totals)]]
    tab <- data.frame(
        model = names(elpds), elpd = unname(totals),
        elpd_diff = unname(totals - max(totals)),
        se_diff = vapply(
            elpds, function(e) sqrt(length(e) * stats::var(e - best)), numeric(1)
        ),
        row.names = NULL
    )
    tab[order(-tab$elpd), ]
}
