fit_small <- function(form, seed = 1L) {
  sim <- small_sim(form, seed = seed)
  list(sim = sim, fit = fit_reference(sim$step, iter = 1200L, burn = 600L, seed = 1L))
}

test_that("reference sampler returns draws with the right shape", {
  r <- fit_small("response")
  expect_s3_class(r$fit, "S7_object")
  expect_equal(dim(r$fit@lambda), c(12L, 2L, 600L))
  expect_equal(dim(r$fit@theta), c(12L, 1L, 600L))
  expect_equal(dim(r$fit@f), c(50L, 2L, 600L))
  expect_equal(r$fit@form, "response")
})

test_that("response step recovers means and factor scores", {
  r <- fit_small("response")
  mu_hat <- rowMeans(r$fit@theta[, 1, ])
  expect_gt(stats::cor(mu_hat, r$sim$truth@theta[, 1, 1]), 0.9)
  f_hat <- apply(r$fit@f, 1:2, mean)
  expect_gte(stats::median(factor_match(r$sim$truth@f[, , 1], f_hat)), 0.8)
})

test_that("level step recovers slopes and factor scores", {
  r <- fit_small("level")
  beta_hat <- rowMeans(r$fit@theta[, 2, ])
  expect_gt(stats::cor(beta_hat, r$sim$truth@theta[, 2, 1]), 0.8)
  f_hat <- apply(r$fit@f, 1:2, mean)
  expect_gte(stats::median(factor_match(r$sim$truth@f[, , 1], f_hat)), 0.8)
})

test_that("activation step recovers decay factors and scores", {
  r <- fit_small("activation")
  q <- apply(r$fit@theta[, 1, ], 1, stats::quantile, c(0.05, 0.95))
  truth <- r$sim$truth@theta[, 1, 1]
  cover <- mean(q[1, ] <= truth & truth <= q[2, ])
  expect_gte(cover, 0.7)
  f_hat <- apply(r$fit@f, 1:2, mean)
  expect_gte(stats::median(factor_match(r$sim$truth@f[, , 1], f_hat)), 0.8)
})

test_that("same seed gives identical draws", {
  sim <- small_sim("activation")
  a <- fit_reference(sim$step, iter = 60L, burn = 30L, seed = 9L)
  b <- fit_reference(sim$step, iter = 60L, burn = 30L, seed = 9L)
  d <- fit_reference(sim$step, iter = 60L, burn = 30L, seed = 10L)
  expect_identical(a@lambda, b@lambda)
  expect_identical(a@theta, b@theta)
  expect_false(identical(a@lambda, d@lambda))
})

test_that("align_draws is idempotent", {
  sim <- small_sim("response")
  a <- fit_reference(sim$step, iter = 100L, burn = 50L, seed = 1L)
  b <- align_draws(a)
  expect_equal(a@lambda, b@lambda, tolerance = 1e-6)
})
