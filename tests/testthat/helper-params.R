# Brussels estimates in Alfonsi and Vadillo (2024): Tables 2, 3, 5 and 6.
brussels <- c(
  alpha0 = 9.746, beta0 = 0.00012, alpha1 = -3.467, beta1 = -6.761, kappa = 0.195,
  gamma0 = 4.490, gamma1 = 0.266, gamma2 = -0.337, delta1 = 0.298, delta2 = 0.431,
  K = 0.255, eta2 = 0.713, rho = -0.014
)

# E[zeta_u | zeta_t] by numerical integration of
# E[zeta_u | zeta_t] = exp(-K (u - t)) zeta_t + K int_t^u exp(-K (u - v)) sigma2(v) dv.
cond_mean_numeric <- function(u, t, zeta_t, p) {
  if (u <= t) return(zeta_t)
  f <- function(v) exp(-p[["K"]] * (u - v)) * seasonal_variance(p, v)
  exp(-p[["K"]] * (u - t)) * zeta_t +
    p[["K"]] * stats::integrate(f, t, u, rel.tol = 1e-12)$value
}

# int_t^{t+h} exp(-rate (t + h - u)) E[zeta_u | zeta_t] du.
weighted_mean_integral <- function(rate, t, h, zeta_t, p) {
  f <- function(u) {
    vapply(u, function(ui) exp(-rate * (t + h - ui)) * cond_mean_numeric(ui, t, zeta_t, p),
           numeric(1))
  }
  stats::integrate(f, t, t + h, rel.tol = 1e-12)$value
}

# A daily series from path j of a simulation.
sim_daily <- function(sim, j) as.data.frame(sim, path = j)

# The true variance of path j, sampled every Q days, in the form realized_variance() returns.
true_variance_blocks <- function(sim, j, Q) {
  idx <- seq(1, length(sim$t), by = Q)
  structure(data.frame(t = sim$t[idx], zeta_hat = sim$zeta[idx, j]), Q = Q)
}
