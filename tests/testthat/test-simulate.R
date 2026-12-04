test_that("simulated paths have the model's mean and variance level", {
  set.seed(5)
  sim <- simulate_model_m(brussels, n_days = 365 * 30, n_paths = 10)
  # Mean temperature tracks s(t)
  expect_equal(mean(sim$temp), mean(seasonal_mean(brussels, sim$t)), tolerance = 0.02)
  # Long-run mean of the variance is gamma0 (the seasonal terms average out over whole years)
  expect_equal(mean(sim$zeta), brussels[["gamma0"]], tolerance = 0.02)
  expect_true(all(sim$zeta >= 0))
})

test_that("one day of the variance step has the CIR mean", {
  # Exact one-day CIR mean with sigma2 frozen at mid-day: zeta e^{-K} + sigma2 (1 - e^{-K})
  p <- brussels
  set.seed(6)
  sim <- simulate_model_m(p, n_days = 1, n_paths = 2e5, zeta0 = 6)
  level <- seasonal_variance(p, 0.5)
  expected <- 6 * exp(-p[["K"]]) + level * (1 - exp(-p[["K"]]))
  expect_equal(mean(sim$zeta[2, ]), expected, tolerance = 5e-3)
})

test_that("the scheme's condition is enforced", {
  p <- brussels
  p[["eta2"]] <- 10
  expect_error(simulate_model_m(p, n_days = 10), "eta2 / 4")
  expect_error(simulate_model_m(brussels[-1], n_days = 10), "lacks alpha0")
})
