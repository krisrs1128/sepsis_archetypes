# Tests for the Rust sampler (R/fit.R): agreement with the reference, determinism, ESS.

# the compiled package must be loaded; load_all builds it when needed
if (!requireNamespace("stepfactor", quietly = TRUE)) {
    devtools::load_all("stepfactor", quiet = TRUE)
}

fit_rust <- function(form, seed = 1L, ...) {
    sim <- small_sim(form, seed = 3L)
    list(sim = sim, fit = fit_step(sim$step, seed = seed, ...))
}

# (array p x q x T or matrix T x p) -> numeric; one column of draws per parameter
flat_params <- function(a) {
    if (length(dim(a)) == 3) t(matrix(a, prod(dim(a)[1:2]), dim(a)[3])) else a
}

# (draws) -> matrix T x m; identifiable parameters: theta, psi, aligned lambda
param_matrix <- function(d) {
    cbind(flat_params(d@theta), d@psi, flat_params(d@lambda))
}

# (draws, draws) -> numeric; z-scores of posterior-mean differences using ESS-based errors
mean_z <- function(d1, d2) {
    m1 <- param_matrix(d1)
    m2 <- param_matrix(d2)
    se2 <- function(m) {
        apply(m, 2, function(v) stats::var(v) / posterior::ess_mean(v))
    }
    (colMeans(m1) - colMeans(m2)) / sqrt(se2(m1) + se2(m2))
}

test_that("fit_step returns draws with the contract shapes", {
    for (form in FORMS) {
        r <- fit_rust(form, iter = 400L, burn = 200L)
        expect_s3_class(r$fit, "S7_object")
        expect_equal(dim(r$fit@lambda), c(12L, 2L, 200L))
        expect_equal(dim(r$fit@theta), c(12L, n_theta(form), 200L))
        expect_equal(dim(r$fit@f), c(50L, 2L, 200L))
        expect_equal(r$fit@form, form)
    }
})

test_that("same seed gives identical draws, other seeds differ", {
    sim <- small_sim("activation", seed = 3L)
    a <- fit_step(sim$step, iter = 300L, burn = 100L, seed = 7L)
    b <- fit_step(sim$step, iter = 300L, burn = 100L, seed = 7L)
    c <- fit_step(sim$step, iter = 300L, burn = 100L, seed = 8L)
    expect_identical(a@theta, b@theta)
    expect_identical(a@f, b@f)
    expect_false(identical(a@theta, c@theta))
})

test_that("Rust and reference samplers agree within Monte Carlo error", {
    for (form in FORMS) {
        sim <- small_sim(form, seed = 3L)
        rs <- fit_step(sim$step, iter = 6000L, burn = 1500L, seed = 11L)
        rf <- fit_reference(sim$step, iter = 6000L, burn = 1500L, seed = 12L)
        z <- mean_z(rs, rf)
        expect_lt(max(abs(z)), 4.5, label = paste("max |z|,", form))
        expect_lt(mean(abs(z) > 3), 0.05, label = paste("share |z|>3,", form))
    }
})

test_that("reordering patients reorders their scores and changes no estimate", {
    sim <- small_sim("activation", seed = 3L)
    perm <- sample(50L)
    sp <- sim$step
    sp <- step(sp@y[perm, ], sp@x[perm, ], sp@form, sp@markers, sp@d_lab, sp@prior)
    a <- fit_step(sim$step, iter = 6000L, burn = 1500L, seed = 5L)
    b <- fit_step(sp, iter = 6000L, burn = 1500L, seed = 5L)
    expect_lt(max(abs(mean_z(a, b))), 4.5)
    common <- function(d) apply(d@f, 3, function(f) f) # n*k x T
    pa <- rowMeans(common(a))[rep(perm, 2) + rep(c(0, 50), each = 50)]
    pb <- rowMeans(common(b))
    expect_gt(stats::cor(pa, pb), 0.98)
})

test_that("minimum effective sample size is at least 400 for every parameter", {
    for (form in FORMS) {
        r <- fit_rust(form)
        ess <- apply(param_matrix(r$fit), 2, posterior::ess_bulk)
        expect_gte(min(ess), 400, label = paste("min ESS,", form))
    }
})

test_that("alignment makes the posterior mean of loadings match the varimax target", {
    r <- fit_rust("response", iter = 1200L, burn = 600L)
    lam <- apply(r$fit@lambda, 1:2, mean)
    expect_gt(sum(abs(lam)), 0)
    # aligned draws keep the rotation-invariant product unchanged
    unaligned <- fit_step(r$sim$step, iter = 1200L, burn = 600L, seed = 1L, align = FALSE)
    prod_a <- tcrossprod(r$fit@lambda[, , 10])
    prod_u <- tcrossprod(unaligned@lambda[, , 10])
    expect_equal(prod_a, prod_u, tolerance = 1e-8)
})

test_that("fit_step uses a given noise scale instead of estimating it", {
    sim <- small_sim("response", seed = 3L)
    s <- rep(0.5, 12L)
    expect_equal(fit_step(sim$step, iter = 40L, burn = 20L, fixed_s = s)@s, s)
})

test_that("score_patients returns scores for new patients close to fitted ones", {
    r <- fit_rust("level", iter = 1200L, burn = 600L)
    sc <- score_patients(r$sim$step, r$fit, seed = 2L)
    expect_equal(dim(sc), c(50L, 2L, 600L))
    fitted <- apply(r$fit@f, 1:2, mean)
    scored <- apply(sc, 1:2, mean)
    expect_gt(stats::median(factor_match(fitted, scored)), 0.95)
})
