mk <- function(form = "response", n = 6, p = 3, ...) {
  y <- matrix(rnorm(n * p), n, p)
  x <- if (form == "response") NULL else matrix(rnorm(n * p), n, p)
  d_lab <- if (form == "activation") rep(0.5, p) else NULL
  step(y, x, form, markers = paste0("m", seq_len(p)), d_lab = d_lab, ...)
}

test_that("valid steps construct for all three forms", {
  for (form in c("activation", "level", "response")) {
    s <- mk(form)
    expect_s3_class(s, "S7_object")
    expect_equal(s@form, form)
    expect_equal(dim(s@prior$theta_mean)[1], 3L)
  }
})

test_that("step rejects bad inputs", {
  y <- matrix(rnorm(18), 6, 3)
  x <- matrix(rnorm(18), 6, 3)
  m <- c("a", "b", "c")
  expect_error(step(y, x, "other", m), "form")
  expect_error(step(replace(y, 1, NA), x, "level", m), "finite")
  expect_error(step(y, NULL, "level", m), "x")
  expect_error(step(y, x, "response", m), "x")
  expect_error(step(y, x[, 1:2], "level", m), "dim")
  expect_error(step(y, x, "level", c("a", "b")), "markers")
  expect_error(step(y, x, "level", c("a", "a", "b")), "unique")
  expect_error(step(y, x, "activation", m), "d_lab")
  expect_error(step(y, x, "activation", m, d_lab = c(1, -1, 1)), "d_lab")
  expect_error(step(y, x, "level", m, d_lab = rep(1, 3)), "d_lab")
})

test_that("step rejects a malformed prior", {
  s <- mk("level")
  bad <- s@prior
  bad$k <- 1L
  expect_error(
    step(s@y, s@x, "level", s@markers, prior = bad), "k"
  )
  bad <- s@prior
  bad$theta_sd[1, 1] <- 0
  expect_error(
    step(s@y, s@x, "level", s@markers, prior = bad), "theta_sd"
  )
})

test_that("draws validates array shapes", {
  n <- 6
  p <- 3
  k <- 2
  nt <- 4
  ok <- list(
    lambda = array(0, c(p, k, nt)), psi = matrix(1, nt, p),
    theta = array(0, c(p, 1, nt)), f = array(0, c(n, k, nt)),
    s = rep(1, p), form = "response"
  )
  expect_s3_class(do.call(draws, ok), "S7_object")
  bad <- ok
  bad$psi <- matrix(1, nt + 1, p)
  expect_error(do.call(draws, bad), "psi")
  bad <- ok
  bad$theta <- array(0, c(p, 2, nt))
  expect_error(do.call(draws, bad), "theta")
  bad <- ok
  bad$s <- rep(-1, p)
  expect_error(do.call(draws, bad), "s")
  bad <- ok
  bad$f <- array(0, c(n, k + 1, nt))
  expect_error(do.call(draws, bad), "f")
})
