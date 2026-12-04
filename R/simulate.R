#' Simulate Model M
#'
#' Simulates daily temperature and variance with the second-order scheme of
#' Alfonsi and Vadillo (2024, Appendix B, eq. 28). The temperature step is
#' \deqn{T_{i+1} = s(i+1) + e^{-\kappa}(T_i - s(i)) +
#'   \sqrt{\frac{1 - e^{-2\kappa}}{2\kappa} \cdot \frac{\zeta_i + \zeta_{i+1}}{2}}\;
#'   (\rho Y_i + \sqrt{1-\rho^2} Z_i),}
#' and the variance step is the Ninomiya-Victoir scheme for the
#' Cox-Ingersoll-Ross process with \eqn{\sigma^2} frozen at mid-day, driven by
#' the same standard normal \eqn{Y_i}. The scheme needs
#' \eqn{K \sigma^2(t) \ge \eta^2 / 4} at all times, which holds for the
#' estimates in the paper.
#'
#' @param params Named vector of the 13 Model M parameters, such as `coef()`
#'   of a [fit_model_m()] result.
#' @param n_days Number of daily steps.
#' @param n_paths Number of independent paths.
#' @param t0 Day the paths start on, which sets the season and the trend.
#' @param temp0,zeta0 Starting temperature and variance; by default
#'   \eqn{s(t_0)} and \eqn{\sigma^2(t_0)}.
#' @return A list of class `model_m_sim` with `t` (days `t0` to
#'   `t0 + n_days`), matrices `temp` and `zeta` with one column per path, and
#'   `params`. Use [as.data.frame()] with `path =` to get one path as a daily
#'   series for [fit_model_m()].
#' @export
#' @examples
#' p <- c(alpha0 = 10, beta0 = 1e-4, alpha1 = -3.5, beta1 = -6.8, kappa = 0.2,
#'        gamma0 = 4.5, gamma1 = 0.3, gamma2 = -0.3, delta1 = 0.3, delta2 = 0.4,
#'        K = 0.25, eta2 = 0.7, rho = 0)
#' set.seed(1)
#' sim <- simulate_model_m(p, n_days = 365, n_paths = 3)
#' head(as.data.frame(sim, path = 2))
simulate_model_m <- function(params, n_days, n_paths = 1, t0 = 0, temp0 = NULL, zeta0 = NULL) {
  p <- check_params(params)
  if (length(n_days) != 1 || n_days < 1 || n_days != round(n_days)) {
    stop("`n_days` must be a positive whole number.", call. = FALSE)
  }
  t <- t0 + 0:n_days
  s <- seasonal_mean(p, t)
  level <- seasonal_variance(p, t[-length(t)] + 0.5)
  if (any(p$K * level < p$eta2 / 4)) {
    stop("simulate_model_m() needs K * sigma2(t) >= eta2 / 4 at all times ",
         "(condition of the Ninomiya-Victoir step).", call. = FALSE)
  }
  if (is.null(temp0)) temp0 <- s[1]
  if (is.null(zeta0)) zeta0 <- seasonal_variance(p, t0)
  temp <- zeta <- matrix(NA_real_, n_days + 1, n_paths)
  temp[1, ] <- temp0
  zeta[1, ] <- zeta0
  decay <- exp(-p$kappa)
  step_var <- (1 - exp(-2 * p$kappa)) / (2 * p$kappa)
  half <- exp(-p$K / 2)
  psi_half <- (1 - half) / p$K
  eta <- sqrt(p$eta2)
  w_z <- sqrt(1 - p$rho^2)
  for (i in seq_len(n_days)) {
    y <- stats::rnorm(n_paths)
    z <- stats::rnorm(n_paths)
    a <- (p$K * level[i] - p$eta2 / 4) * psi_half
    z_old <- zeta[i, ]
    z_new <- half * (sqrt(a + z_old * half) + eta * y / 2)^2 + a
    zeta[i + 1, ] <- z_new
    temp[i + 1, ] <- s[i + 1] + decay * (temp[i, ] - s[i]) +
      sqrt(step_var * (z_old + z_new) / 2) * (p$rho * y + w_z * z)
  }
  structure(list(t = t, temp = temp, zeta = zeta, params = unlist(p)),
            class = "model_m_sim")
}

#' @export
as.data.frame.model_m_sim <- function(x, row.names = NULL, optional = FALSE, path = 1, ...) {
  data.frame(t = x$t, temp = x$temp[, path], zeta = x$zeta[, path])
}

#' @export
print.model_m_sim <- function(x, ...) {
  cat("Model M simulation: ", ncol(x$temp), " path(s) over days ", x$t[1], " to ",
      x$t[length(x$t)], "\n", sep = "")
  invisible(x)
}
