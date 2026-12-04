# Building blocks of Model M shared by the estimators and the simulator.
# Time is in days and xi_k = 2 * pi * k / 365.

param_names <- c(
  "alpha0", "beta0", "alpha1", "beta1", "kappa",
  "gamma0", "gamma1", "gamma2", "delta1", "delta2",
  "K", "eta2", "rho"
)

xi_k <- function(k) 2 * pi * k / 365

#' Seasonal mean and seasonal variance level of Model M
#'
#' `seasonal_mean()` evaluates the trend and seasonality of the temperature,
#' \eqn{s(t) = \alpha_0 + \beta_0 t + \alpha_1 \sin(\xi t) + \beta_1 \cos(\xi t)}.
#' `seasonal_variance()` evaluates the level the variance reverts to,
#' \eqn{\sigma^2(t) = \gamma_0 + \sum_{k=1}^{2} \gamma_k \sin(k \xi t) + \delta_k \cos(k \xi t)}.
#'
#' @param params Named numeric vector of Model M parameters, such as
#'   `coef()` of a [fit_model_m()] result. Only the names used are needed.
#' @param t Time in days.
#' @return Numeric vector the length of `t`.
#' @export
#' @examples
#' p <- c(alpha0 = 9.746, beta0 = 0.00012, alpha1 = -3.467, beta1 = -6.761)
#' seasonal_mean(p, t = c(0, 182, 365))
seasonal_mean <- function(params, t) {
  p <- as.list(params)
  p$alpha0 + p$beta0 * t + p$alpha1 * sin(xi_k(1) * t) + p$beta1 * cos(xi_k(1) * t)
}

#' @rdname seasonal_mean
#' @export
seasonal_variance <- function(params, t) {
  p <- as.list(params)
  p$gamma0 +
    p$gamma1 * sin(xi_k(1) * t) + p$delta1 * cos(xi_k(1) * t) +
    p$gamma2 * sin(xi_k(2) * t) + p$delta2 * cos(xi_k(2) * t)
}

# All three conditional moments used by the estimators have the form
#   theta0 + phi0 * zeta_t + sum_k theta_k sin(xi_k t) + phi_k cos(xi_k t),
# where t is the start of the step and h its length. The functions below return
# c(theta0, phi0, theta1, theta2, phi1, phi2), the order of the paper's eq. (12).

# A_k, B_k, C_k, D_k of the paper's eq. (11) for a step of h days.
abcd <- function(K, h, k) {
  xi <- xi_k(k)
  e <- exp(-K * h)
  a <- K * (K * (cos(xi * h) - e) + xi * sin(xi * h)) / (K^2 + xi^2)
  c <- K * (K * sin(xi * h) - xi * (cos(xi * h) - e)) / (K^2 + xi^2)
  list(A = a, B = -c, C = c, D = a)
}

# E[zeta_{t+h} | zeta_t] (paper, eq. 11 and Proposition D.1).
cir_mean_coefs <- function(K, gamma0, gamma, delta, h) {
  th <- ph <- numeric(2)
  for (k in 1:2) {
    m <- abcd(K, h, k)
    th[k] <- m$A * gamma[[k]] + m$B * delta[[k]]
    ph[k] <- m$C * gamma[[k]] + m$D * delta[[k]]
  }
  phi0 <- exp(-K * h)
  c(theta0 = gamma0 * (1 - phi0), phi0 = phi0,
    theta1 = th[1], theta2 = th[2], phi1 = ph[1], phi2 = ph[2])
}

# Var[zeta_{t+h} | zeta_t] / eta^2 (paper, eq. 14 and Proposition E.1).
cir_var_coefs <- function(K, gamma0, gamma, delta, h) {
  e1 <- exp(-K * h)
  e2 <- exp(-2 * K * h)
  phi0 <- e1 * (1 - e1) / K
  th <- ph <- numeric(2)
  for (k in 1:2) {
    xi <- xi_k(k)
    a_p <- (2 * K * (cos(xi * h) - e2) + xi * sin(xi * h)) / (4 * K^2 + xi^2)
    b_p <- (2 * K * sin(xi * h) - xi * (cos(xi * h) - e2)) / (4 * K^2 + xi^2)
    a <- K * (K * (a_p - phi0) + xi * b_p) / (K^2 + xi^2)
    c <- K * (K * b_p - xi * (a_p - phi0)) / (K^2 + xi^2)
    th[k] <- gamma[[k]] * a - delta[[k]] * c
    ph[k] <- gamma[[k]] * c + delta[[k]] * a
  }
  c(theta0 = gamma0 * (1 - e1)^2 / (2 * K), phi0 = phi0,
    theta1 = th[1], theta2 = th[2], phi1 = ph[1], phi2 = ph[2])
}

# Cov[T_{t+h}, zeta_{t+h} | F_t] / (rho * eta) (paper, eq. 16 and Proposition E.2).
# The paper's eq. (49) defines phi0'' with the factor eta and reuses it inside
# the brackets (A''_k - phi0''). The integral needs the eta-free term there,
# which is `j3` below; tests/testthat/test-moments.R checks the result against
# numerical integration.
cov_coefs <- function(kappa, K, gamma0, gamma, delta, h) {
  L <- kappa + K
  e_l <- exp(-L * h)
  j3 <- exp(-K * h) * (1 - exp(-kappa * h)) / kappa
  th <- ph <- numeric(2)
  for (k in 1:2) {
    xi <- xi_k(k)
    a_pp <- (L * (cos(xi * h) - e_l) + xi * sin(xi * h)) / (L^2 + xi^2)
    b_pp <- (L * sin(xi * h) - xi * (cos(xi * h) - e_l)) / (L^2 + xi^2)
    a <- K * (K * (a_pp - j3) + xi * b_pp) / (K^2 + xi^2)
    c <- K * (K * b_pp - xi * (a_pp - j3)) / (K^2 + xi^2)
    th[k] <- gamma[[k]] * a - delta[[k]] * c
    ph[k] <- gamma[[k]] * c + delta[[k]] * a
  }
  c(theta0 = gamma0 * ((1 - e_l) / L + (e_l - exp(-K * h)) / kappa), phi0 = j3,
    theta1 = th[1], theta2 = th[2], phi1 = ph[1], phi2 = ph[2])
}

# theta0 + phi0 * zeta + sum_k theta_k sin(xi_k t) + phi_k cos(xi_k t).
eval_coefs <- function(coefs, zeta, t) {
  drop(vol_design(zeta, t) %*% coefs[c("theta0", "phi0", "theta1", "theta2", "phi1", "phi2")])
}

# Regressors of the paper's eq. (12).
vol_design <- function(zeta, t) {
  cbind(1, zeta, sin(xi_k(1) * t), sin(xi_k(2) * t), cos(xi_k(1) * t), cos(xi_k(2) * t))
}

# Regressors of the paper's eq. (30): (1, t, T_t, sin(xi t), cos(xi t)).
temperature_design <- function(temp, t) {
  cbind(1, t, temp, sin(xi_k(1) * t), cos(xi_k(1) * t))
}

# Coefficients lambda of E[T_{t+h} | T_t] = lambda' X_t implied by the
# parameters (inverse of lambda_to_params()).
params_to_lambda <- function(params, h) {
  p <- as.list(params)
  phi <- exp(-p$kappa * h)
  cs <- cos(xi_k(1) * h)
  sn <- sin(xi_k(1) * h)
  c(lambda0 = p$alpha0 * (1 - phi) + p$beta0 * h,
    lambda1 = p$beta0 * (1 - phi),
    lambda2 = phi,
    lambda3 = p$alpha1 * (cs - phi) - p$beta1 * sn,
    lambda4 = p$alpha1 * sn + p$beta1 * (cs - phi))
}

# Parameters (alpha0, beta0, alpha1, beta1, kappa) from the regression
# coefficients lambda (paper, Proposition C.1).
lambda_to_params <- function(lambda, h) {
  phi <- lambda[[3]]
  if (!is.finite(phi) || phi <= 0 || phi >= 1) {
    stop("The estimated autoregressive coefficient exp(-kappa * h) is ",
         signif(phi, 3), ", outside (0, 1), so kappa is undefined.", call. = FALSE)
  }
  cs <- cos(xi_k(1) * h)
  sn <- sin(xi_k(1) * h)
  den <- (cs - phi)^2 + sn^2
  c(alpha0 = lambda[[1]] / (1 - phi) - lambda[[2]] * h / (1 - phi)^2,
    beta0 = lambda[[2]] / (1 - phi),
    alpha1 = (lambda[[4]] * (cs - phi) + lambda[[5]] * sn) / den,
    beta1 = (lambda[[5]] * (cs - phi) - lambda[[4]] * sn) / den,
    kappa = -log(phi) / h)
}

# Least squares of T_{i+1} on X_i for an equally spaced series.
temperature_regression <- function(temp, t) {
  n <- length(temp)
  X <- temperature_design(temp[-n], t[-n])
  lambda <- qr.coef(qr(X), temp[-1])
  if (anyNA(lambda)) {
    stop("The temperature regression is rank deficient.", call. = FALSE)
  }
  names(lambda) <- paste0("lambda", 0:4)
  list(lambda = lambda, residuals = temp[-1] - drop(X %*% lambda))
}

check_params <- function(params) {
  missing <- setdiff(param_names, names(params))
  if (length(missing) > 0) {
    stop("`params` lacks ", paste(missing, collapse = ", "), ".", call. = FALSE)
  }
  p <- as.list(params[param_names])
  if (!all(vapply(p, function(x) is.numeric(x) && length(x) == 1 && is.finite(x), logical(1)))) {
    stop("Every parameter must be a single finite number.", call. = FALSE)
  }
  if (p$kappa <= 0 || p$K <= 0 || p$eta2 < 0 || abs(p$rho) > 1) {
    stop("Model M needs kappa > 0, K > 0, eta2 >= 0 and -1 <= rho <= 1.", call. = FALSE)
  }
  p
}
