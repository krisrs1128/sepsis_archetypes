# tiny simulated set for the tests; n x p kept small so the sampler is quick
small_sim <- function(form, n = 50L, p = 12L, seed = 1L) {
  simulate_test(form, n = n, p = p, seed = seed)
}

# best of the two column matchings of 2 estimated factors to 2 true factors, as |cor| per true factor
factor_match <- function(f_true, f_hat) {
  cc <- abs(stats::cor(f_true, f_hat))
  straight <- diag(cc)
  swapped <- c(cc[1, 2], cc[2, 1])
  if (sum(straight) >= sum(swapped)) straight else swapped
}
