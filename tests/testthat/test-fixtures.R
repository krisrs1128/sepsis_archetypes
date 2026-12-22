test_that("fixtures load as valid step and draws objects", {
  for (form in c("activation", "level", "response")) {
    s <- readRDS(test_path("..", "fixtures", paste0(form, "_step.rds")))
    d <- readRDS(test_path("..", "fixtures", paste0(form, "_draws.rds")))
    expect_equal(s@form, form)
    expect_equal(d@form, form)
    expect_equal(dim(d@f)[1], nrow(s@y))
    expect_equal(dim(d@lambda)[1], ncol(s@y))
  }
})
