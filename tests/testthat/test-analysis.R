# Helpers for the real-data fit (R/analysis.R). Tiny inputs; no sampler runs.

# draws with known scores: patient i has score i on factor 1 and -i on factor 2
toy_draws <- function(n = 5L, nt = 4L) {
    f <- array(0, c(n, 2, nt))
    for (t in seq_len(nt)) f[, , t] <- cbind(seq_len(n), -seq_len(n)) + t / 100
    draws(
        lambda = array(0.5, c(3, 2, nt)), psi = matrix(1, nt, 3),
        theta = array(0, c(3, 1, nt)), f = f, s = rep(1, 3), form = "response"
    )
}

toy_step <- function(n = 5L) {
    y <- matrix(seq_len(n * 3), n, 3, dimnames = list(sprintf("#%d", seq_len(n)), c("a", "b", "c")))
    step(y, NULL, "response", c("a", "b", "c"))
}

test_that("score_matrix averages draws and keeps patient names", {
    m <- score_matrix(toy_step(), toy_draws())
    expect_equal(dim(m), c(5L, 2L))
    expect_equal(rownames(m), sprintf("#%d", 1:5))
    expect_equal(unname(m[, 1]), 1:5 + 0.025)
})

test_that("top_probability is one for the highest patients and zero for the rest", {
    p <- top_probability(toy_draws(), top = 2L)
    expect_equal(unname(p[, 1]), c(0, 0, 0, 1, 1))
    expect_equal(unname(p[, 2]), c(1, 1, 0, 0, 0))
})

test_that("match_factors finds a swapped and sign-flipped factor", {
    set.seed(1)
    base <- matrix(rnorm(40), 20, 2)
    alt <- cbind(-base[, 2], base[, 1])
    m <- match_factors(base, alt)
    expect_equal(m$index, c(2L, 1L))
    expect_equal(m$sign, c(1, -1))
})

test_that("top_overlap counts shared members of the two top sets", {
    expect_equal(top_overlap(1:10, c(1:8, 10, 9), top = 3L), 3L)
    expect_equal(top_overlap(1:10, 10:1, top = 3L), 0L)
})

test_that("stability_table labels a rank-preserving refit stable and a shuffled one unstable", {
    set.seed(2)
    base <- matrix(rnorm(60), 30, 2, dimnames = list(sprintf("p%d", 1:30), NULL))
    same <- stability_table(base, -base + rnorm(60, sd = 0.01))
    expect_true(all(same$stable))
    shuffled <- base
    shuffled[] <- base[sample(30), ]
    out <- stability_table(base, shuffled)
    expect_false(any(out$stable))
})

test_that("stability_table compares only the rows both fits share", {
    set.seed(3)
    base <- matrix(rnorm(60), 30, 2, dimnames = list(sprintf("p%d", 1:30), NULL))
    out <- stability_table(base, base[-(1:2), ])
    expect_true(all(out$n == 28L))
})

test_that("column_skewness is zero for symmetric and positive for right-skewed data", {
    s <- column_skewness(cbind(c(-2, -1, 0, 1, 2), c(0, 0, 0, 1, 10)))
    expect_equal(s[[1]], 0)
    expect_gt(s[[2]], 0.5)
})

test_that("arm_stats reports one value per named statistic", {
    set.seed(4)
    no <- matrix(rnorm(60), 20, 3)
    dt <- no + 1 + matrix(rnorm(60, sd = 0.1), 20, 3)
    s <- arm_stats(no, dt)
    expect_true(all(c("cor_arms", "frac_up", "markers_up", "max_z_delta", "pc1_top_share") %in% names(s)))
    expect_gt(s[["cor_arms"]], 0.9)
    expect_equal(s[["frac_up"]], 1)
})

test_that("ppc_summary gives a two-sided p-value near zero for an extreme observed value", {
    rep <- cbind(a = c(0.1, 0.2, 0.3, 0.2), b = c(1, 2, 3, 2))
    out <- ppc_summary(c(a = 0.2, b = 50), rep)
    expect_equal(out$stat, c("a", "b"))
    expect_gt(out$p[1], 0.5)
    expect_lt(out$p[2], 0.5)
})

test_that("drop_patients removes the named rows and keeps the others", {
    s <- drop_patients(toy_step(), c("#2", "#4", "#99"))
    expect_equal(rownames(s@y), c("#1", "#3", "#5"))
})

test_that("step_with_factors changes only k and step_with_fixed_d only the sd of log d", {
    sim <- small_sim("activation")
    k3 <- step_with_factors(sim$step, 3L)
    expect_equal(k3@prior$k, 3L)
    fx <- step_with_fixed_d(sim$step, 1e-3)
    expect_true(all(fx@prior$theta_sd[, 1] == 1e-3))
    expect_equal(fx@prior$theta_sd[, 2], sim$step@prior$theta_sd[, 2])
})

test_that("unclipped_steps keeps raw log values that winsorizing would change", {
    set.seed(5)
    n <- 20
    df <- data.frame(Patient_ID = sprintf("#%04d", 1:n))
    for (m in c("A", "B")) {
        plasma <- exp(rnorm(n, 4, 0.5))
        sec <- exp(rnorm(n, 3, 0.5))
        df[[paste0(m, "_plasma")]] <- plasma
        df[[paste0(m, "_secreted")]] <- sec
        df[[paste0(m, "_lumen")]] <- 0.5 * plasma + sec
        df[[paste0(m, "_NO")]] <- exp(rnorm(n, 3, 0.4))
        df[[paste0(m, "_DT")]] <- exp(rnorm(n, 3.2, 0.4))
    }
    df$A_lumen[3] <- df$A_lumen[3] * 100
    raw <- unclipped_steps(df, c(A = 0.5, B = 0.5))
    expect_equal(raw$activation@y[3, "A"], log(df$A_lumen[3]))
    expect_equal(dim(raw$level@y), c(n, 2L))
    expect_equal(raw$response@y, log(as.matrix(df[, c("A_DT", "B_DT")])) -
        log(as.matrix(df[, c("A_NO", "B_NO")])), ignore_attr = TRUE)
})

test_that("robust_z_capped limits values to three robust standard deviations", {
    z <- robust_z_capped(c(rnorm(30), 100))
    expect_lte(max(abs(z)), 3)
})

test_that("rank_change_table flags patients whose rank moves by the threshold", {
    avg <- c(a = 5, b = 4, c = 3, d = 2, e = 1)
    model <- c(a = 1, b = 4, c = 3, d = 2, e = 5)
    out <- rank_change_table(model, avg, min_shift = 3L, top = 2L)
    expect_equal(out$patient[out$changed], c("a", "e"))
    expect_equal(out$shift[out$patient == "a"], 4)
})

test_that("association_test uses AUC for two-level and rho for continuous outcomes", {
    s <- c(1, 2, 3, 4, 5, 6, 7, 8)
    bin <- association_test(s, c(0, 0, 0, 0, 1, 1, 1, 1))
    expect_equal(bin$type, "binary")
    expect_equal(bin$effect, 1)
    con <- association_test(s, s^2)
    expect_equal(con$type, "continuous")
    expect_equal(con$effect, 1)
    expect_true(is.na(association_test(s, c(0, 0, 0, 0, 0, 0, 0, 1))$p))
})

test_that("clinical_associations adjusts p-values over all tests and drops missing pairs", {
    set.seed(6)
    n <- 30
    sc <- matrix(rnorm(n * 2), n, 2, dimnames = list(sprintf("p%d", 1:n), c("f1", "f2")))
    cl <- data.frame(
        ARDS = rbinom(n, 1, 0.5), mtDNA = rnorm(n),
        row.names = rownames(sc)
    )
    cl$mtDNA[1:5] <- NA
    out <- clinical_associations(sc, cl)
    expect_equal(nrow(out), 4L)
    expect_equal(out$n[out$variable == "mtDNA"], c(25L, 25L))
    expect_true(all(out$p_bh >= out$p))
    expect_true(all(out$p_holm >= out$p_bh - 1e-12))
})

test_that("write_result writes a csv and write_summary a json", {
    dir <- tempfile()
    p <- write_result(data.frame(a = 1:2, b = c("x", "y")), "t", dir)
    expect_equal(utils::read.csv(p)$b, c("x", "y"))
    j <- write_summary(list(a = 1, b = list(c = "x")), file.path(dir, "s.json"))
    expect_equal(jsonlite::read_json(j)$b$c, "x")
})

test_that("combine_scores names columns by step and leaves absent patients missing", {
    a <- matrix(1:4, 2, 2, dimnames = list(c("p1", "p3"), NULL))
    out <- combine_scores(list(act = a), c("p1", "p2", "p3"))
    expect_equal(colnames(out), c("act_f1", "act_f2"))
    expect_true(all(is.na(out["p2", ])))
    expect_equal(out["p3", "act_f1"], 2)
})
