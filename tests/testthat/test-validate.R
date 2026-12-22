# Validation functions: small n and few iterations so the file stays fast.

quick_fit <- function(step, seed = 1L, iter = 600L, burn = 300L) {
    fit_reference(step, iter = iter, burn = burn, seed = seed)
}

test_that("marginal_loglik matches a dense multivariate normal density", {
    sim <- small_sim("response", n = 6L, p = 4L)
    d <- quick_fit(sim$step, iter = 40L, burn = 20L)
    ll <- marginal_loglik(sim$step, d)
    expect_equal(dim(ll), c(20L, 6L))
    t <- 3L
    s <- d@s
    sigma <- diag(d@psi[t, ]) + tcrossprod(matrix(d@lambda[, , t], 4))
    cov_y <- diag(s) %*% sigma %*% diag(s)
    m <- d@theta[, 1, t]
    dense <- function(i) {
        z <- sim$step@y[i, ] - m
        -0.5 * (4 * log(2 * pi) + determinant(cov_y)$modulus +
            drop(z %*% solve(cov_y, z)))
    }
    expect_equal(ll[t, ], vapply(1:6, dense, numeric(1)), tolerance = 1e-8)
})

test_that("score_correlation is invariant to factor order and sign", {
    sim <- small_sim("response")
    d <- quick_fit(sim$step, iter = 30L, burn = 10L)
    tr <- sim$truth
    f_t <- tr@f[, , 1]
    swapped <- draws(
        d@lambda, d@psi, d@theta,
        array(sweep(f_t[, 2:1], 2, c(-1, 1), "*"), c(50, 2, 20)), d@s, "response"
    )
    expect_equal(score_correlation(tr, swapped), c(1, 1), tolerance = 1e-8)
})

test_that("theta_coverage counts truths inside the central interval", {
    sim <- small_sim("response")
    d <- quick_fit(sim$step, iter = 30L, burn = 10L)
    mid <- rowMeans(d@theta[, 1, ])
    inside <- draws(d@lambda, d@psi, d@theta, d@f, d@s, "response")
    tr_in <- draws(
        d@lambda[, , 1, drop = FALSE], d@psi[1, , drop = FALSE],
        array(mid, c(12, 1, 1)), d@f[, , 1, drop = FALSE], d@s, "response"
    )
    tr_out <- draws(
        d@lambda[, , 1, drop = FALSE], d@psi[1, , drop = FALSE],
        array(mid + 100, c(12, 1, 1)), d@f[, , 1, drop = FALSE], d@s, "response"
    )
    expect_equal(theta_coverage(tr_in, inside, 0.9), 1)
    expect_equal(theta_coverage(tr_out, inside, 0.9), 0)
})

test_that("recovery_study returns one row per dataset and a verdict", {
    st <- recovery_study("response", n_sims = 3L, iter = 400L, burn = 200L)
    expect_equal(nrow(st), 3L)
    expect_true(all(c("cor_1", "cor_2", "coverage", "min_ess") %in% names(st)))
    expect_true(all(st$cor_1 > 0 & st$cor_1 <= 1))
    v <- recovery_verdict(st, "response")
    expect_named(v, c("scores", "coverage", "ess"))
    expect_type(v, "logical")
})

test_that("recovery_verdict applies the section 4 thresholds", {
    good <- data.frame(cor_1 = 0.95, cor_2 = 0.93, coverage = 0.9, min_ess = 500)
    bad <- data.frame(cor_1 = 0.8, cor_2 = 0.85, coverage = 0.6, min_ess = 50)
    expect_true(all(recovery_verdict(good, "activation")))
    expect_false(any(recovery_verdict(bad, "activation")))
    mid <- data.frame(cor_1 = 0.89, cor_2 = 0.89, coverage = 0.9, min_ess = 500)
    expect_false(recovery_verdict(mid, "activation")[["scores"]])
    expect_true(recovery_verdict(mid, "response")[["scores"]])
})

test_that("recovery_study uses the fitter it is given", {
    calls <- 0L
    counting <- function(step, iter, burn, seed) {
        calls <<- calls + 1L
        fit_reference(step, iter = iter, burn = burn, seed = seed)
    }
    recovery_study("response", n_sims = 2L, fitter = counting, iter = 60L, burn = 30L)
    expect_equal(calls, 2L)
})

test_that("sbc_pvalues flags non-uniform ranks and accepts uniform ones", {
    set.seed(1)
    uni <- matrix(runif(400 * 3), 400, 3, dimnames = list(NULL, c("a", "b", "c")))
    skew <- uni
    skew[, "b"] <- uni[, "b"]^3
    p <- sbc_pvalues(uni)
    expect_named(p, c("a", "b", "c"))
    expect_gt(min(p), 0.005)
    expect_lt(sbc_pvalues(skew)[["b"]], 1e-6)
})

test_that("sbc_ranks gives uniform-scale ranks per identified parameter", {
    r <- sbc_ranks("response", n_sims = 4L, iter = 300L, burn = 150L, thin = 15L, p = 4L, n = 20L)
    expect_equal(nrow(r), 4L)
    expect_equal(ncol(r), 4 * 3)
    expect_true(all(r > 0 & r < 1))
})

test_that("independence_study reports score correlations across steps", {
    st <- independence_study(n_sims = 4L, iter = 300L, burn = 150L)
    expect_equal(nrow(st), 4L)
    expect_true(all(abs(unlist(st[paste0("rho_", c("11", "12", "21", "22"))])) <= 1))
    s <- independence_summary(st)
    expect_named(s, c("mean_rho", "median_abs_rho"))
})

test_that("explained_share is zero without loadings and bounded otherwise", {
    sim <- small_sim("response")
    d <- quick_fit(sim$step, iter = 60L, burn = 30L)
    sh <- explained_share(d)
    expect_length(sh, 12L)
    expect_true(all(sh >= 0 & sh <= 1))
    zero <- draws(
        d@lambda * 0, d@psi, d@theta, d@f, d@s, "response"
    )
    expect_equal(explained_share(zero), rep(0, 12))
})

test_that("noise_study reports the largest explained share per dataset", {
    st <- noise_study("response", n_sims = 3L, iter = 300L, burn = 150L)
    expect_equal(nrow(st), 3L)
    expect_true(all(st$max_share > 0 & st$max_share < 1))
    expect_named(noise_summary(st), c("median", "p95"))
})

test_that("ess_summary has one minimum per parameter group", {
    sim <- small_sim("response")
    d <- quick_fit(sim$step)
    e <- ess_summary(d)
    expect_named(e, c("theta", "psi", "communality", "min"))
    expect_equal(e[["min"]], min(e[c("theta", "psi", "communality")]))
    expect_true(all(e > 0))
})

test_that("sampler_agreement is exact for identical draws and fails for shifted ones", {
    sim <- small_sim("response")
    d <- quick_fit(sim$step, iter = 800L, burn = 400L)
    same <- sampler_agreement(d, d)
    expect_true(all(abs(same$z) < 1e-8))
    expect_true(agreement_ok(same))
    shifted <- draws(d@lambda, d@psi, d@theta + 5, d@f, d@s, "response")
    expect_false(agreement_ok(sampler_agreement(d, shifted)))
})

test_that("two seeds of the reference sampler agree within Monte Carlo error", {
    sim <- small_sim("response")
    a <- quick_fit(sim$step, seed = 1L, iter = 3000L, burn = 1000L)
    b <- quick_fit(sim$step, seed = 2L, iter = 3000L, burn = 1000L)
    expect_true(agreement_ok(sampler_agreement(a, b), z_max = 4.5))
})

test_that("loo_patients flags patients by Pareto k", {
    sim <- small_sim("response")
    d <- quick_fit(sim$step)
    lp <- loo_patients(sim$step, d, k_threshold = 0.5)
    expect_equal(nrow(lp), 50L)
    expect_named(lp, c("patient", "elpd_loo", "pareto_k", "flagged"))
    expect_identical(lp$flagged, lp$pareto_k > 0.5)
})

test_that("approximate leave-one-out agrees with exact refits", {
    sim <- small_sim("response")
    d <- quick_fit(sim$step, iter = 2000L, burn = 500L)
    lp <- loo_patients(sim$step, d)
    for (i in c(3L, 20L, 41L)) {
        exact <- exact_loo(sim$step, i, iter = 2000L, burn = 500L)
        expect_equal(lp$elpd_loo[i], exact, tolerance = 0.5)
    }
})

test_that("refit_flagged replaces only flagged patients with exact scores", {
    sim <- small_sim("response")
    d <- quick_fit(sim$step)
    lp <- loo_patients(sim$step, d)
    lp$flagged <- seq_len(nrow(lp)) %in% c(2L, 7L)
    out <- refit_flagged(sim$step, lp, iter = 400L, burn = 200L)
    expect_equal(out$elpd_final[-c(2, 7)], lp$elpd_loo[-c(2, 7)])
    expect_true(all(is.na(out$elpd_exact[-c(2, 7)])))
    expect_equal(out$elpd_final[c(2, 7)], out$elpd_exact[c(2, 7)])
    expect_equal(
        out$elpd_exact[2],
        exact_loo(sim$step, 2L, iter = 400L, burn = 200L)
    )
})

test_that("cv_elpd and model_table compare models on the same patients", {
    sim <- small_sim("level")
    k2 <- cv_elpd(sim$step, n_folds = 3L, iter = 300L, burn = 150L)
    expect_length(k2, 50L)
    expect_true(all(is.finite(k2)))
    tab <- model_table(list(a = k2, b = k2 - 1, c = k2 - 3))
    expect_equal(tab$model, c("a", "b", "c"))
    expect_equal(tab$elpd_diff, c(0, -50, -150))
    expect_equal(tab$se_diff[1], 0)
})

test_that("make_folds balances patients across folds", {
    f <- make_folds(50L, 5L, seed = 1L)
    expect_equal(as.vector(table(f)), rep(10L, 5))
})

test_that("the reference sampler uses a given noise scale instead of estimating it", {
    st <- readRDS(test_path("..", "fixtures", "response_step.rds"))
    s <- rep(0.5, ncol(st@y))
    expect_false(isTRUE(all.equal(fixed_scale(st), s)))
    expect_equal(fit_reference(st, iter = 20L, burn = 10L, fixed_s = s)@s, s)
})

test_that("sbc_ranks gives a known-scale fitter the true scale and no s otherwise", {
    seen <- list()
    recording <- function(step, iter, burn, seed, ...) {
        seen[[length(seen) + 1L]] <<- list(fixed_s = list(...)$fixed_s)
        fit_reference(step, iter = iter, burn = burn, seed = seed, ...)
    }
    sbc_ranks("response", n_sims = 1L, n = 20L, p = 4L, fitter = recording, iter = 40L, burn = 20L, thin = 5L)
    sbc_ranks("response", n_sims = 1L, n = 20L, p = 4L, fitter = recording, iter = 40L, burn = 20L,
              thin = 5L, known_scale = FALSE)
    expect_length(seen[[1]]$fixed_s, 4L)
    expect_null(seen[[2]]$fixed_s)
})
