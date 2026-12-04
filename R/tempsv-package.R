#' tempsv: calibrate a stochastic volatility model for daily temperature
#'
#' Implements "Model M" of Alfonsi and Vadillo (2024). Daily temperature is
#' \eqn{T_t = s(t) + \tilde T_t}, where
#' \deqn{d\tilde T_t = -\kappa \tilde T_t\,dt + \sqrt{\zeta_t}\,(\rho\,dW_t + \sqrt{1-\rho^2}\,dZ_t),}
#' \deqn{d\zeta_t = -K(\zeta_t - \sigma^2(t))\,dt + \eta\sqrt{\zeta_t}\,dW_t,}
#' \eqn{s(t) = \alpha_0 + \beta_0 t + \alpha_1 \sin(\xi t) + \beta_1 \cos(\xi t)},
#' \eqn{\sigma^2(t) = \gamma_0 + \sum_{k=1}^{2} \gamma_k \sin(k \xi t) + \delta_k \cos(k \xi t)},
#' \eqn{\xi = 2\pi/365}, and time \eqn{t} is measured in days.
#'
#' The usual workflow is [fetch_era5_daily()], [prepare_daily()],
#' [fit_model_m()] and [simulate_model_m()]. The estimation steps are also
#' exported one by one: [fit_temperature()], [realized_variance()],
#' [fit_volatility()], [fit_eta2()] and [fit_rho()].
#'
#' @references
#' Alfonsi, A. and Vadillo, N. (2024). A stochastic volatility model for the
#' valuation of temperature derivatives. *IMA Journal of Management
#' Mathematics*. Preprint: \doi{10.48550/arXiv.2209.05918}.
#' @keywords internal
#' @importFrom stats coef
"_PACKAGE"
