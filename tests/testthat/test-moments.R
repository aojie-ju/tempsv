# The estimators rest on closed forms for the conditional mean, variance and
# covariance of Model M over one step of h days. Each is checked here against
# direct numerical integration of its definition.

p <- brussels
g <- p[c("gamma1", "gamma2")]
d <- p[c("delta1", "delta2")]

test_that("conditional mean of the variance matches numerical integration", {
  for (h in c(1, 10)) {
    for (t in c(0, 123.4, 300)) {
      co <- cir_mean_coefs(p[["K"]], p[["gamma0"]], g, d, h)
      expect_equal(eval_coefs(co, 3.7, t), cond_mean_numeric(t + h, t, 3.7, p), tolerance = 1e-9)
    }
  }
})

test_that("conditional variance of the variance matches numerical integration", {
  # Var[zeta_{t+h} | zeta_t] / eta^2 = int_t^{t+h} exp(-2K (t+h-u)) E[zeta_u | zeta_t] du
  for (h in c(1, 10)) {
    for (t in c(0, 123.4)) {
      co <- cir_var_coefs(p[["K"]], p[["gamma0"]], g, d, h)
      expect_equal(eval_coefs(co, 3.7, t),
                   weighted_mean_integral(2 * p[["K"]], t, h, 3.7, p), tolerance = 1e-8)
    }
  }
})

test_that("conditional covariance of temperature and variance matches numerical integration", {
  # Cov[T_{t+h}, zeta_{t+h} | F_t] / (rho eta) = int_t^{t+h} exp(-(kappa+K)(t+h-u)) E[zeta_u | zeta_t] du
  for (h in c(1, 10)) {
    for (t in c(0, 123.4)) {
      co <- cov_coefs(p[["kappa"]], p[["K"]], p[["gamma0"]], g, d, h)
      expect_equal(eval_coefs(co, 3.7, t),
                   weighted_mean_integral(p[["kappa"]] + p[["K"]], t, h, 3.7, p), tolerance = 1e-8)
    }
  }
})

test_that("eq. (11) inverts the conditional mean", {
  h <- 10
  co <- cir_mean_coefs(p[["K"]], p[["gamma0"]], g, d, h)
  K <- -log(co[["phi0"]]) / h
  expect_equal(K, p[["K"]])
  expect_equal(co[["theta0"]] / (1 - co[["phi0"]]), p[["gamma0"]])
  for (k in 1:2) {
    m <- abcd(K, h, k)
    th <- co[[paste0("theta", k)]]
    ph <- co[[paste0("phi", k)]]
    expect_equal((th * m$D - ph * m$B) / (m$A * m$D - m$C * m$B), g[[k]])
    expect_equal((th * m$C - ph * m$A) / (m$C * m$B - m$A * m$D), d[[k]])
  }
})

test_that("the temperature regression coefficients map to the parameters and back", {
  for (h in c(1, 10)) {
    lam <- params_to_lambda(p, h)
    expect_equal(lambda_to_params(lam, h), p[c("alpha0", "beta0", "alpha1", "beta1", "kappa")])
    # lambda' X_t is E[T_{t+h} | T_t] = s(t+h) + exp(-kappa h) (T_t - s(t))
    t <- c(0, 17, 400.5)
    temp <- c(5, -2, 20)
    expect_equal(drop(temperature_design(temp, t) %*% lam),
                 seasonal_mean(p, t + h) + exp(-p[["kappa"]] * h) * (temp - seasonal_mean(p, t)))
  }
})
