fx <- function(name) readRDS(test_path("..", "fixtures", paste0(name, ".rds")))
st <- function(form) fx(paste0(form, "_step"))
dr <- function(form) fx(paste0(form, "_draws"))

expect_gg <- function(p) {
    expect_s3_class(p, "ggplot")
    tmp <- tempfile(fileext = ".png")
    ggplot2::ggsave(tmp, p, width = 6, height = 4, dpi = 50)
    expect_true(file.exists(tmp))
}

test_that("plasma vs lumen renders for activation and level", {
    expect_gg(plot_curve(st("activation"), dr("activation"), seed = 1))
    expect_gg(plot_curve(st("level"), dr("level"), seed = 1))
})

test_that("NO vs DT renders", {
    p <- plot_no_dt(st("level"), dr("level"), st("response"), dr("response"), seed = 1)
    expect_gg(p)
})

test_that("predictive histograms render for every form", {
    for (form in c("activation", "level", "response")) {
        expect_gg(plot_predictive(st(form), dr(form), seed = 1))
    }
})

test_that("lineup has 20 panels and records the real position", {
    p <- plot_lineup(st("activation"), dr("activation"), seed = 1)
    expect_gg(p)
    pos <- attr(p, "position")
    expect_true(pos %in% 1:20)
    expect_equal(length(unique(p$data$panel)), 20)
    p0 <- plot_lineup(st("activation"), dr("activation"), source = "prior", seed = 1)
    expect_gg(p0)
})

test_that("factor sweep renders for every form", {
    for (form in c("activation", "level", "response")) {
        expect_gg(plot_sweep(st(form), dr(form)))
    }
})

test_that("patient factor plot renders and rejects bad factor pairs", {
    expect_gg(plot_patients(st("activation"), dr("activation")))
    expect_error(plot_patients(st("activation"), dr("activation"), factors = c(1, 5)))
})
