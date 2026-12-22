# Tiny inputs only; no fits are read.

load_df <- function() {
    data.frame(
        marker = rep(c("A", "B", "C"), 2), factor = rep(1:2, each = 3),
        mean = c(0.1, 0.9, 0.5, 0.7, 0.2, 0.1), scaled = c(0.3, 0.1, 0.2, 0.05, 0.4, 0.01)
    )
}

test_that("top_markers orders by absolute scaled loading", {
    expect_equal(top_markers(load_df(), 1L, n = 2L), "A, C")
    expect_equal(top_markers(load_df(), 2L, n = 1L), "B")
    expect_equal(top_markers(load_df(), 1L, "mean", 1L), "B")
})

test_that("loadings_keys builds one string per factor", {
    k <- loadings_keys(load_df(), load_df(), load_df())
    expect_equal(k$activation_factor1_top, "A, C, B")
    expect_match(k$level_top, "factor 1: A, C, B; factor 2: B, A, C")
})

test_that("top10_counts splits confident and uncertain", {
    d <- data.frame(factor = 1L, p_top = c(0.95, 0.85, 0.5, 0.3, 0.1))
    expect_equal(top10_counts(d, 1L), list(n80 = 2L, n_uncertain = 2L))
})

test_that("standout_text lists highest first with two decimals", {
    d <- data.frame(factor = c(1L, 1L, 2L), patient = c("#1", "#2", "#3"), p_top = c(0.9, 1, 0.5))
    expect_equal(standout_text(d, 1L), "#2 (1.00), #1 (0.90)")
})

test_that("patient_keys maps factors through the matched index", {
    top10 <- data.frame(factor = c(1L, 2L, 2L), p_top = c(0.9, 0.9, 0.9))
    so <- data.frame(factor = c(1L, 2L), patient = c("#1", "#2"), p_top = c(1, 1))
    k <- patient_keys(top10, so, list(cytokine = 2L, endothelial = 1L))
    expect_equal(k$top10$cytokine_n80, 2L)
    expect_equal(k$patients$endothelial_standouts, "#1 (1.00)")
})

test_that("clinical_keys reports the smallest adjusted p and its test", {
    d <- data.frame(
        variable = c("a", "b"), score = c("s1", "s2"), p = c(0.01, 0.2),
        p_holm = c(0.5, 1), p_bh = c(0.2, 0.4)
    )
    k <- clinical_keys(d)
    expect_equal(k$min_adj_p, 0.2)
    expect_equal(k$n_bh_below_01, 0L)
    expect_equal(k$n_raw_below_05, 1L)
    expect_equal(k$top_variable, "a")
})

test_that("ppc_keys picks observed, p and range per statistic", {
    stats <- c("cor_arms", "frac_up", "skew_no", "cor_within_no", "pc1_top_share")
    d <- data.frame(stat = stats, observed = 1:5, rep_q05 = 0, rep_q95 = 9, p = 0.5)
    k <- ppc_keys(d)
    expect_equal(k$frac_rise_drug, 2L)
    expect_equal(k$max_influence_range, "0 to 9")
})

test_that("refit_keys counts verdicts and reads unstable 3-factor details", {
    v <- data.frame(stable = c(TRUE, FALSE, TRUE))
    s <- data.frame(
        variant = "factors3", step = c("activation", "level"), rho = c(0.8, 0.7),
        overlap = c(6L, 4L), stable = FALSE
    )
    k <- refit_keys(v, s)
    expect_equal(c(k$stable_count, k$unstable_count), c(2L, 1L))
    expect_equal(k$factors3_level_overlap, 4L)
})

test_that("validation_keys reads values and joins steps", {
    t4 <- data.frame(
        test = c(
            "activation score correlation (median)", "response score correlation (median)",
            "activation 90% coverage d_a", "level 90% coverage d_a", "response 90% coverage d_a",
            "activation SBC, 300 datasets, x", "level SBC, 300 datasets, x", "response SBC, 300 datasets, x",
            "activation SBC with s fixed from data", "level SBC with s fixed from data",
            "response SBC with s fixed from data",
            "independence, mean Spearman rho", "independence, median |rho|",
            "pure noise max share, median", "pure noise max share, p95",
            "activation min ESS over 40 fits", "level min ESS over 40 fits", "response min ESS over 40 fits",
            "Rust vs R, fixture max |z|", "Rust vs R, real_activation max |z|"
        ),
        value = c(
            "0.95", "0.96", "0.9", "0.8", "0.7", "0 of 48 (min p 1)", "2 of 48 (min p 1)",
            "1 of 36 (min p 1)", "1 of 48 (min p 1)", "1 of 48 (min p 1)", "1 of 36 (min p 1)",
            "0.01", "0.09", "0.4", "0.6", "900", "800", "700", "1.5", "3.1"
        ),
        pass = TRUE
    )
    k <- validation_keys(t4)
    expect_equal(k$activation_cor, 0.95)
    expect_equal(k$d_coverage, "0.9 / 0.8 / 0.7")
    expect_match(k$sbc, "0 of 48 / 2 of 48 / 1 of 36")
    expect_equal(k$min_ess_sim, 700)
    expect_equal(k$rust_r_agree, "agree (largest |z| 3.1)")
})

test_that("compare_keys parses the evidence table", {
    plan <- c(
        "| Step | Chosen model | Alternatives |", "|---|---|---|",
        "| Activation | **4.5** | log-linear on plasma 1.5; asinh of `_secreted` -1.4; lumen ignoring plasma -7.1 |",
        "| Level | **-0.4** | all baseline, 5 factors -2.5; no baseline, 3 factors -5.0 |",
        "| Response | **10.3** | given level 10.0; given lumen 10.1 |"
    )
    k <- compare_keys(plan)
    expect_equal(k$activation$noplasma, -7.1)
    expect_equal(k$level$chosen, -0.4)
    expect_equal(k$response$given_lumen, 10.1)
})

test_that("max_rhat_matrix is near 1 for independent draws", {
    set.seed(1)
    expect_lt(max_rhat_matrix(matrix(rnorm(4000), 1000)), 1.02)
})

test_that("min_score_cor is 1 for identical scores and drops for noise", {
    set.seed(1)
    a <- matrix(rnorm(100), 50)
    expect_equal(min_score_cor(a, a), 1)
    expect_lt(min_score_cor(a, a + matrix(rnorm(100, sd = 3), 50)), 0.6)
})

test_that("diagnostics_keys takes the smallest ESS over steps", {
    s <- list(ess = list(per_step = list(a = list(min_all = 5), b = list(min_all = 3))))
    expect_equal(diagnostics_keys(s, 1.01), list(min_ess = 3, max_rhat = 1.01))
})
