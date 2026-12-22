# synthetic wide table in the layout of the master sheet
toy_master <- function(n = 8, markers = c("A", "B", "C"), seed = 1) {
    set.seed(seed)
    d_true <- c(A = 0.5, B = 0.7, C = 0.8)[markers]
    df <- data.frame(Patient_ID = sprintf("#%04d", seq_len(n)))
    for (m in markers) {
        plasma <- exp(rnorm(n, 4, 0.5))
        secreted <- exp(rnorm(n, 3, 0.5))
        df[[paste0(m, "_plasma")]] <- plasma
        df[[paste0(m, "_secreted")]] <- secreted
        df[[paste0(m, "_lumen")]] <- d_true[[m]] * plasma + secreted
        df[[paste0(m, "_NO")]] <- exp(rnorm(n, 3, 0.4))
        df[[paste0(m, "_DT")]] <- exp(rnorm(n, 3.2, 0.4))
    }
    df$Coverage_NO <- 50
    df$Coverage_DT <- 50
    df
}

test_that("markers are found from the plasma columns", {
    expect_equal(master_markers(toy_master()), c("A", "B", "C"))
})

test_that("NO and DT are recovered from S and Delta before clipping", {
    df <- toy_master()
    no <- log(marker_matrix(df, "NO", c("A", "B", "C")))
    dt <- log(marker_matrix(df, "DT", c("A", "B", "C")))
    sd <- level_contrast(no, dt)
    back <- recover_arms(sd$S, sd$delta)
    expect_equal(back$no, no)
    expect_equal(back$dt, dt)
})

test_that("clipping S leaves Delta unchanged", {
    df <- toy_master()
    no <- log(marker_matrix(df, "NO", c("A", "B", "C")))
    dt <- log(marker_matrix(df, "DT", c("A", "B", "C")))
    sd <- level_contrast(no, dt)
    s_big <- sd$S
    s_big[1, 1] <- s_big[1, 1] + 100
    clipped <- winsorize_mad(s_big)
    expect_lt(clipped[1, 1], s_big[1, 1])
    back <- recover_arms(clipped, sd$delta)
    expect_equal(back$dt - back$no, sd$delta)
})

test_that("winsorize_mad limits to median +- 3 MAD column by column", {
    x <- cbind(c(1:9, 100), seq(2, 20, by = 2))
    w <- winsorize_mad(x)
    hi <- median(x[, 1]) + 3 * mad(x[, 1])
    expect_equal(max(w[, 1]), hi)
    expect_equal(w[, 2], x[, 2])
    expect_equal(count_clipped(x, w), 1L)
})

test_that("zero MAD leaves a column unchanged", {
    x <- cbind(c(1, 1, 1, 1, 9))
    expect_equal(winsorize_mad(x), x)
})

test_that("recovered d_lab is the same for every patient", {
    df <- toy_master()
    mk <- c("A", "B", "C")
    ratios <- carryover_ratios(
        marker_matrix(df, "plasma", mk),
        marker_matrix(df, "lumen", mk),
        marker_matrix(df, "secreted", mk)
    )
    expect_equal(unname(apply(ratios, 2, sd)), rep(0, 3), tolerance = 1e-8)
    d <- recover_d_lab(ratios)
    expect_equal(d, c(A = 0.5, B = 0.7, C = 0.8), tolerance = 1e-8)
})

test_that("residual clipping keeps the curve and clips the residual", {
    set.seed(2)
    x <- matrix(rnorm(40, 4), 40, 1)
    d <- 0.5
    y <- log(d * exp(x) + 20) + matrix(rnorm(40, sd = 0.05), 40, 1)
    y[3] <- y[3] + 2
    fit <- activation_curve(y, x, d)
    w <- clip_residuals(y, fit)
    expect_lt(w[3], y[3])
    expect_equal(count_clipped(y, w), sum(abs(y - fit - median(y - fit)) > 3 * mad(y - fit)))
})

test_that("build_steps returns three valid steps with the right shapes", {
    df <- toy_master(n = 10)
    df$A_NO[10] <- NA # not in the drug experiment
    prep <- prepare_steps(df)
    expect_equal(names(prep$steps), c("activation", "level", "response"))
    expect_equal(nrow(prep$steps$activation@y), 10L)
    expect_equal(nrow(prep$steps$level@y), 9L)
    expect_equal(nrow(prep$steps$response@y), 9L)
    expect_equal(prep$steps$activation@d_lab, c(A = 0.5, B = 0.7, C = 0.8), tolerance = 1e-8, ignore_attr = TRUE)
    expect_null(prep$steps$response@x)
})
