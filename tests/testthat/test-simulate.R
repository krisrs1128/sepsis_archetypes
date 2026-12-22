test_that("simulate_test returns a step and matching truth", {
  for (form in c("activation", "level", "response")) {
    sim <- small_sim(form)
    expect_equal(dim(sim$step@y), c(50L, 12L))
    expect_equal(sim$step@form, form)
    expect_equal(dim(sim$truth@f), c(50L, 2L, 1L))
    expect_equal(sim$truth@form, form)
    expect_equal(is.null(sim$step@x), form == "response")
  }
})

test_that("simulate_test accepts given predictors", {
  x <- matrix(rnorm(30 * 5, 3), 30, 5)
  sim <- simulate_test("activation", x = x, seed = 2L)
  expect_equal(sim$step@x, x)
  expect_equal(dim(sim$step@y), c(30L, 5L))
})

test_that("simulation is deterministic given a seed", {
  a <- small_sim("activation", seed = 3L)
  b <- small_sim("activation", seed = 3L)
  c <- small_sim("activation", seed = 4L)
  expect_identical(a$step@y, b$step@y)
  expect_false(identical(a$step@y, c$step@y))
})

test_that("activation lumen is positive-carryover shaped", {
  sim <- small_sim("activation")
  truth_mean <- mean_value(
    "activation", sim$step@x, sim$truth@theta[, , 1], sim$step@prior$center
  )
  resid <- sweep(sim$step@y - truth_mean, 2, sim$truth@s, "/")
  expect_lt(max(abs(stats::sd(resid) - 1)), 0.5)
})

test_that("draw_prior returns draws with the requested count", {
  s <- small_sim("level")$step
  d <- draw_prior(s, s = rep(1, 12), n_draws = 7L, seed = 1L)
  expect_equal(dim(d@lambda), c(12L, 2L, 7L))
  expect_equal(dim(d@theta), c(12L, 2L, 7L))
  expect_equal(dim(d@f), c(50L, 2L, 7L))
  expect_true(all(d@psi > 0))
})

test_that("simulate_from_draws keeps x and replaces y", {
  sim <- small_sim("response")
  rep1 <- simulate_from_draws(sim$step, sim$truth, 1L, seed = 5L)
  rep2 <- simulate_from_draws(sim$step, sim$truth, 1L, seed = 5L)
  expect_identical(rep1@y, rep2@y)
  expect_false(identical(rep1@y, sim$step@y))
  expect_equal(dim(rep1@y), dim(sim$step@y))
  same_f <- simulate_from_draws(sim$step, sim$truth, 1L, new_f = FALSE)
  expect_equal(dim(same_f@y), dim(sim$step@y))
})
