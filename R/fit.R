#' Estimate the temperature part of Model M
#'
#' Conditional least squares for the mean reversion \eqn{\kappa} and the
#' seasonal mean \eqn{s(t)} (Alfonsi and Vadillo, 2024, section 2.1.1 and
#' Proposition C.1). The next day's temperature \eqn{T_{i+1}} is regressed on
#' \eqn{(1, t_i, T_i, \sin(\xi t_i), \cos(\xi t_i))}; the coefficient on
#' \eqn{T_i} is \eqn{e^{-\kappa}}, and the other four map to
#' \eqn{\alpha_0, \beta_0, \alpha_1, \beta_1}.
#'
#' @param daily Data frame with columns `t` (days, increasing by 1) and `temp`,
#'   and optionally `date`, as returned by [prepare_daily()].
#' @return A list of class `tempsv_temperature` with `coefficients`
#'   (`alpha0`, `beta0`, `alpha1`, `beta1`, `kappa`), the regression
#'   coefficients `lambda`, and `deviation`, the deseasonalised temperature
#'   \eqn{\tilde T_t = T_t - \hat s(t)} on every day.
#' @export
#' @examples
#' p <- c(alpha0 = 10, beta0 = 1e-4, alpha1 = -3.5, beta1 = -6.8, kappa = 0.2,
#'        gamma0 = 4.5, gamma1 = 0.3, gamma2 = -0.3, delta1 = 0.3, delta2 = 0.4,
#'        K = 0.25, eta2 = 0.7, rho = 0)
#' set.seed(1)
#' sim <- simulate_model_m(p, n_days = 365 * 20)
#' fit_temperature(as.data.frame(sim))$coefficients
fit_temperature <- function(daily) {
  check_daily(daily)
  reg <- temperature_regression(daily$temp, daily$t)
  coefs <- lambda_to_params(reg$lambda, h = 1)
  structure(
    list(
      coefficients = coefs,
      lambda = reg$lambda,
      deviation = daily$temp - seasonal_mean(coefs, daily$t),
      t = daily$t,
      temp = daily$temp,
      date = daily$date
    ),
    class = "tempsv_temperature"
  )
}

#' Realized variance over blocks of Q days
#'
#' Approximates the unobserved variance \eqn{\zeta} by the realized variance of
#' Alfonsi and Vadillo (2024, eq. 8). Block \eqn{i = 0, 1, \dots} uses the
#' \eqn{Q} one-day increments from day \eqn{iQ} to day \eqn{(i+1)Q},
#' \deqn{\hat\zeta_{iQ} = \frac{1}{Q} \sum_{j=1}^{Q}
#'   \frac{2\hat\kappa}{1 - e^{-2\hat\kappa}}
#'   \left(\tilde T_{iQ+j} - e^{-\hat\kappa} \tilde T_{iQ+j-1}\right)^2,}
#' and is dated at its first day. Each squared increment, scaled this way, has
#' expectation \eqn{\zeta} when \eqn{\zeta} is constant over the day.
#'
#' @param temp_fit Result of [fit_temperature()].
#' @param Q Block length in days; the paper uses 10.
#' @return Data frame with one row per complete block: `block` (0, 1, ...),
#'   `t` (first day of the block), `date` (if the series had dates) and
#'   `zeta_hat`. Attribute `Q` stores the block length.
#' @export
realized_variance <- function(temp_fit, Q = 10) {
  if (!inherits(temp_fit, "tempsv_temperature")) {
    stop("`temp_fit` must be a result of fit_temperature().", call. = FALSE)
  }
  if (length(Q) != 1 || !is.numeric(Q) || Q < 2 || Q != round(Q)) {
    stop("`Q` must be a whole number of days, at least 2.", call. = FALSE)
  }
  x <- temp_fit$deviation
  n <- length(x)
  n_blocks <- (n - 1) %/% Q
  if (n_blocks < 10) {
    stop("The series has only ", n_blocks, " complete blocks of ", Q, " days; at least 10 are needed.",
         call. = FALSE)
  }
  kappa <- temp_fit$coefficients[["kappa"]]
  incr <- x[-1] - exp(-kappa) * x[-n]
  incr <- incr[seq_len(n_blocks * Q)]
  scale <- 2 * kappa / (1 - exp(-2 * kappa))
  first <- 1 + (seq_len(n_blocks) - 1) * Q
  out <- data.frame(block = seq_len(n_blocks) - 1, t = temp_fit$t[first])
  if (!is.null(temp_fit$date)) out$date <- temp_fit$date[first]
  out$zeta_hat <- scale * colMeans(matrix(incr^2, nrow = Q))
  attr(out, "Q") <- Q
  out
}

#' Estimate the variance dynamics
#'
#' Conditional least squares on the realized variance (Alfonsi and Vadillo,
#' 2024, eqs. 10-12): \eqn{\hat\zeta_{(i+1)Q}} is regressed on
#' \eqn{(1, \hat\zeta_{iQ}, \sin(\xi_1 iQ), \sin(\xi_2 iQ), \cos(\xi_1 iQ), \cos(\xi_2 iQ))}.
#' The coefficient on \eqn{\hat\zeta_{iQ}} is \eqn{e^{-KQ}}; eq. (11) converts
#' the others to \eqn{\gamma_0, \gamma_k, \delta_k}.
#'
#' @param rv Result of [realized_variance()]. Any data frame with columns `t`
#'   (spaced `Q` days apart) and `zeta_hat` and a `Q` attribute works, for
#'   example the true variance of a simulation sampled every `Q` days.
#' @return A list with `coefficients` (`gamma0`, `gamma1`, `gamma2`, `delta1`,
#'   `delta2`, `K`), the regression coefficients `regression`, and the
#'   `residuals` \eqn{\hat\zeta_{(i+1)Q} - \hat E[\hat\zeta_{(i+1)Q} \mid \hat\zeta_{iQ}]}.
#' @export
fit_volatility <- function(rv) {
  Q <- check_rv(rv)
  z <- rv$zeta_hat
  t <- rv$t
  n <- length(z)
  X <- vol_design(z[-n], t[-n])
  b <- qr.coef(qr(X), z[-1])
  if (anyNA(b)) stop("The variance regression is rank deficient.", call. = FALSE)
  names(b) <- c("theta0", "phi0", "theta1", "theta2", "phi1", "phi2")
  if (b[["phi0"]] <= 0 || b[["phi0"]] >= 1) {
    stop("The estimated autoregressive coefficient exp(-K * Q) is ", signif(b[["phi0"]], 3),
         ", outside (0, 1), so K is undefined. Noise in the realized variance pulls this ",
         "coefficient towards 0 when Q is small; try a larger Q.", call. = FALSE)
  }
  K <- -log(b[["phi0"]]) / Q
  g <- d <- numeric(2)
  for (k in 1:2) {
    m <- abcd(K, Q, k)
    th <- b[[paste0("theta", k)]]
    ph <- b[[paste0("phi", k)]]
    g[k] <- (th * m$D - ph * m$B) / (m$A * m$D - m$C * m$B)
    d[k] <- (th * m$C - ph * m$A) / (m$C * m$B - m$A * m$D)
  }
  list(
    coefficients = c(gamma0 = b[["theta0"]] / (1 - b[["phi0"]]),
                     gamma1 = g[1], gamma2 = g[2], delta1 = d[1], delta2 = d[2], K = K),
    regression = b,
    residuals = z[-1] - drop(X %*% b)
  )
}

#' Estimate the volatility of the variance
#'
#' Conditional least squares on squared residuals (Alfonsi and Vadillo, 2024,
#' eqs. 13-14). The conditional variance of the variance process over one block
#' is \eqn{\eta^2 Y_i}, where \eqn{Y_i} is linear in \eqn{\hat\zeta_{iQ}} and
#' in the seasonal terms with weights set by \eqn{K, \gamma, \delta} and the
#' block length \eqn{Q}; then
#' \deqn{\hat\eta^2 = \frac{\sum_i Y_i r_i^2}{\sum_i Y_i^2},}
#' with \eqn{r_i} the residuals of [fit_volatility()].
#'
#' @param rv Result of [realized_variance()].
#' @param vol_fit Result of [fit_volatility()] on `rv`.
#' @return The estimate of \eqn{\eta^2}.
#' @export
fit_eta2 <- function(rv, vol_fit) {
  Q <- check_rv(rv)
  n <- nrow(rv)
  v <- vol_fit$coefficients
  w <- cir_var_coefs(v[["K"]], v[["gamma0"]], v[c("gamma1", "gamma2")],
                     v[c("delta1", "delta2")], h = Q)
  y <- eval_coefs(w, rv$zeta_hat[-n], rv$t[-n])
  r <- vol_fit$residuals
  sum(y * r^2) / sum(y^2)
}

#' Estimate the correlation between temperature and variance shocks
#'
#' Conditional least squares on products of residuals (Alfonsi and Vadillo,
#' 2024, eqs. 15-16). Over one block the conditional covariance of the
#' temperature and the variance is \eqn{\rho \eta Y'_i}, with \eqn{Y'_i}
#' linear in \eqn{\hat\zeta_{iQ}} and the seasonal terms. The temperature
#' residual is the \eqn{Q}-day-ahead residual
#' \eqn{T_{(i+1)Q} - \hat E[T_{(i+1)Q} \mid T_{iQ}]}, from the regression of
#' [fit_temperature()] run on the temperatures at the block start days, so that
#' it covers the same days as the variance residual \eqn{r_i}. Then
#' \deqn{\hat\rho = \frac{\sum_i Y'_i\, r^T_i\, r_i}{\hat\eta \sum_i Y'^2_i}.}
#'
#' @param temp_fit Result of [fit_temperature()].
#' @param rv Result of [realized_variance()].
#' @param vol_fit Result of [fit_volatility()].
#' @param eta2 Result of [fit_eta2()].
#' @return The estimate of \eqn{\rho}. It is not constrained to \eqn{[-1, 1]}.
#' @export
fit_rho <- function(temp_fit, rv, vol_fit, eta2) {
  Q <- check_rv(rv)
  n <- nrow(rv)
  pos <- match(rv$t, temp_fit$t)
  if (anyNA(pos)) stop("`rv$t` must be days of `temp_fit`.", call. = FALSE)
  r_temp <- temperature_regression(temp_fit$temp[pos], temp_fit$t[pos])$residuals
  v <- vol_fit$coefficients
  w <- cov_coefs(temp_fit$coefficients[["kappa"]], v[["K"]], v[["gamma0"]],
                 v[c("gamma1", "gamma2")], v[c("delta1", "delta2")], h = Q)
  y <- eval_coefs(w, rv$zeta_hat[-n], rv$t[-n])
  sum(y * r_temp * vol_fit$residuals) / (sqrt(eta2) * sum(y^2))
}

#' Calibrate Model M to a daily temperature series
#'
#' Runs the estimation steps of Alfonsi and Vadillo (2024, section 2.1) in
#' order: [fit_temperature()], [realized_variance()], [fit_volatility()],
#' [fit_eta2()] and [fit_rho()].
#'
#' The variance is not observed, so its parameters are estimated from the
#' realized variance over blocks of `Q` days. Small `Q` leaves more noise in
#' the realized variance and biases \eqn{K} and \eqn{\eta^2} upwards; large `Q`
#' averages the variance and biases them downwards. The paper's simulations
#' (its section 2.2.3) favour `Q` between 5 and 10.
#'
#' @param daily Data frame with columns `t` and `temp` (and optionally
#'   `date`), as returned by [prepare_daily()].
#' @param Q Block length in days for the realized variance.
#' @return An object of class `model_m_fit`. `coef()` returns the 13
#'   parameters; the steps' results are kept as `temperature`,
#'   `realized_variance` and `volatility`.
#' @export
#' @examples
#' p <- c(alpha0 = 10, beta0 = 1e-4, alpha1 = -3.5, beta1 = -6.8, kappa = 0.2,
#'        gamma0 = 4.5, gamma1 = 0.3, gamma2 = -0.3, delta1 = 0.3, delta2 = 0.4,
#'        K = 0.25, eta2 = 0.7, rho = 0)
#' set.seed(1)
#' sim <- simulate_model_m(p, n_days = 365 * 40)
#' fit_model_m(as.data.frame(sim))
fit_model_m <- function(daily, Q = 10) {
  temp_fit <- fit_temperature(daily)
  rv <- realized_variance(temp_fit, Q)
  vol_fit <- fit_volatility(rv)
  eta2 <- fit_eta2(rv, vol_fit)
  rho <- fit_rho(temp_fit, rv, vol_fit, eta2)
  structure(
    list(
      coefficients = c(temp_fit$coefficients, vol_fit$coefficients, eta2 = eta2, rho = rho)[param_names],
      Q = Q,
      n_days = nrow(daily),
      dates = if (!is.null(daily$date)) range(daily$date),
      temperature = temp_fit,
      realized_variance = rv,
      volatility = vol_fit
    ),
    class = "model_m_fit"
  )
}

#' @export
coef.model_m_fit <- function(object, ...) object$coefficients

#' @export
print.model_m_fit <- function(x, digits = 3, ...) {
  p <- x$coefficients
  cat("Model M fit (Alfonsi and Vadillo, 2024)\n")
  span <- if (!is.null(x$dates)) paste0(", ", format(x$dates[1]), " to ", format(x$dates[2])) else ""
  cat(x$n_days, " days", span, "; realized variance over ", x$Q, "-day blocks (",
      nrow(x$realized_variance), " blocks)\n\n", sep = "")
  show <- function(label, names) {
    cat(label, "\n", sep = "")
    print(noquote(vapply(p[names], function(v) format(signif(v, digits)), character(1))))
    cat("\n")
  }
  show("Temperature: s(t) = alpha0 + beta0 t + alpha1 sin(xi t) + beta1 cos(xi t); mean reversion kappa",
       c("alpha0", "beta0", "alpha1", "beta1", "kappa"))
  show("Variance level: sigma2(t) = gamma0 + sum_k gamma_k sin(k xi t) + delta_k cos(k xi t); mean reversion K",
       c("gamma0", "gamma1", "gamma2", "delta1", "delta2", "K"))
  show("Volatility of variance eta2 and correlation rho", c("eta2", "rho"))
  invisible(x)
}

check_daily <- function(daily) {
  if (!is.data.frame(daily) || !all(c("t", "temp") %in% names(daily))) {
    stop("`daily` must be a data frame with columns `t` and `temp`; see prepare_daily().",
         call. = FALSE)
  }
  if (!is.numeric(daily$temp) || anyNA(daily$temp)) {
    stop("`daily$temp` must be numeric without missing values.", call. = FALSE)
  }
  if (nrow(daily) < 30) stop("`daily` needs at least 30 days.", call. = FALSE)
  if (any(abs(diff(daily$t) - 1) > 1e-8)) {
    stop("`daily$t` must increase by exactly 1 from one row to the next.", call. = FALSE)
  }
  invisible(daily)
}

check_rv <- function(rv) {
  Q <- attr(rv, "Q")
  if (!is.data.frame(rv) || !all(c("t", "zeta_hat") %in% names(rv)) || is.null(Q)) {
    stop("`rv` must come from realized_variance(): a data frame with `t`, `zeta_hat` ",
         "and a `Q` attribute.", call. = FALSE)
  }
  if (any(abs(diff(rv$t) - Q) > 1e-8)) {
    stop("`rv$t` must be spaced `Q` days apart.", call. = FALSE)
  }
  Q
}
