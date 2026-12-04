test_that("realized variance uses the Q increments from day iQ to day (i+1)Q", {
  set.seed(10)
  daily <- data.frame(t = 0:40, temp = 10 + cumsum(rnorm(41)))
  tf <- fit_temperature(daily)
  rv <- realized_variance(tf, Q = 4)
  kappa <- tf$coefficients[["kappa"]]
  x <- tf$deviation
  scale <- 2 * kappa / (1 - exp(-2 * kappa))
  # 40 one-day increments make 10 blocks; block i starts on day 4i.
  expect_equal(nrow(rv), 10)
  expect_equal(rv$t, 4 * (0:9))
  for (i in 0:9) {
    days <- 4 * i + 1:4                          # end days of the block's increments
    incr <- x[days + 1] - exp(-kappa) * x[days]  # x[1] is day 0
    expect_equal(rv$zeta_hat[i + 1], scale * mean(incr^2))
  }
})

test_that("an incomplete last block is dropped", {
  set.seed(11)
  daily <- data.frame(t = 0:43, temp = 10 + cumsum(rnorm(44)))
  expect_equal(nrow(realized_variance(fit_temperature(daily), Q = 4)), 10)
})

test_that("fit_temperature recovers kappa and s(t) from simulated data", {
  set.seed(1)
  sim <- simulate_model_m(brussels, n_days = 365 * 41, n_paths = 20)
  est <- sapply(1:20, function(j) fit_temperature(sim_daily(sim, j))$coefficients)
  m <- rowMeans(est)
  se <- apply(est, 1, sd) / sqrt(20)
  truth <- brussels[rownames(est)]
  # Averaged over 20 paths of 41 years, every estimate is within 4 standard errors
  expect_true(all(abs(m - truth) < 4 * se))
  expect_equal(m[["kappa"]], brussels[["kappa"]], tolerance = 0.02)
})

test_that("variance parameters are recovered when the variance itself is observed", {
  # With the true variance sampled every Q days, the regression of eq. (12) has
  # no measurement noise, so (K, gamma, delta), eta^2 and rho come out unbiased.
  p <- brussels
  p[["rho"]] <- -0.5
  set.seed(2)
  sim <- simulate_model_m(p, n_days = 365 * 100, n_paths = 8)
  Q <- 2
  est <- sapply(1:8, function(j) {
    daily <- sim_daily(sim, j)
    rv <- true_variance_blocks(sim, j, Q)
    vf <- fit_volatility(rv)
    eta2 <- fit_eta2(rv, vf)
    c(vf$coefficients, eta2 = eta2, rho = fit_rho(fit_temperature(daily), rv, vf, eta2))
  })
  m <- rowMeans(est)
  se <- apply(est, 1, sd) / sqrt(8)
  truth <- p[rownames(est)]
  expect_true(all(abs(m - truth) < 4 * se + 0.02 * abs(truth)))
  expect_equal(m[["K"]], p[["K"]], tolerance = 0.05)
  expect_equal(m[["eta2"]], p[["eta2"]], tolerance = 0.05)
  expect_equal(m[["rho"]], p[["rho"]], tolerance = 0.1)
})

test_that("with realized variance, K matches the paper's simulation study at each Q", {
  skip_on_cran()
  # Alfonsi and Vadillo (2024), section 2.2.3 and Table 9: Brussels parameters
  # with the trigonometric terms of sigma^2 set to 0, true K = 0.255. Noise in
  # the realized variance biases K upwards when Q is small; averaging over the
  # block biases it downwards when Q is large.
  # For eta^2 (Table 10) this implementation gives about 1.4 times the paper's
  # value at every Q (0.89 against 0.599 at Q = 10); see NEWS.md.
  p <- brussels
  p[c("gamma1", "gamma2", "delta1", "delta2", "rho")] <- 0
  set.seed(3)
  sim <- simulate_model_m(p, n_days = 365 * 41, n_paths = 40)
  fits <- lapply(1:40, function(j) fit_temperature(sim_daily(sim, j)))
  paper <- c(`2` = 1.042, `5` = 0.401, `10` = 0.228)
  for (Q in c(2, 5, 10)) {
    K <- vapply(fits, function(tf) fit_volatility(realized_variance(tf, Q))$coefficients[["K"]],
                numeric(1))
    expect_equal(median(K), paper[[as.character(Q)]], tolerance = 0.05)
  }
})

test_that("fit_model_m returns all 13 parameters", {
  set.seed(4)
  sim <- simulate_model_m(brussels, n_days = 365 * 20)
  fit <- fit_model_m(sim_daily(sim, 1))
  expect_named(coef(fit), names(brussels))
  expect_true(all(is.finite(coef(fit))))
  expect_output(print(fit), "Model M fit")
})

test_that("inputs are checked", {
  expect_error(fit_temperature(data.frame(t = c(0, 2, 3), temp = 1:3)), "at least 30 days")
  expect_error(fit_temperature(data.frame(t = c(0:29, 31), temp = rnorm(31))), "increase by exactly 1")
  set.seed(12)
  tf <- fit_temperature(data.frame(t = 0:99, temp = 10 + as.numeric(stats::filter(rnorm(100), 0.8, "recursive"))))
  expect_error(realized_variance(tf, Q = 1.5), "whole number")
  expect_error(realized_variance(tf, Q = 20), "complete blocks")
})
