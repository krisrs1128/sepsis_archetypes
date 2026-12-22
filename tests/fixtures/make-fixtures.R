# Regenerates tests/fixtures/{form}_{step,draws}.rds from simulation only (no patient data).
# Run from the repository root: Rscript tests/fixtures/make-fixtures.R
pkgload::load_all(quiet = TRUE)

for (form in c("activation", "level", "response")) {
  sim <- simulate_test(form, n = 50L, p = 12L, seed = 2026L)
  fit <- fit_reference(sim$step, iter = 600L, burn = 300L, seed = 1L)
  saveRDS(sim$step, file.path("tests/fixtures", paste0(form, "_step.rds")))
  saveRDS(fit, file.path("tests/fixtures", paste0(form, "_draws.rds")))
}
