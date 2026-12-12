#' Lag-response of wildfire \ifelse{html}{\out{PM<sub>2.5</sub>}}{\eqn{\mathrm{PM}_{2.5}}{PM2.5}} exceedance days on TB notifications, Brazil
#'
#' Log rate ratio of TB notifications per additional day with GFED
#' fire-sourced \ifelse{html}{\out{PM<sub>2.5</sub>}}{\eqn{\mathrm{PM}_{2.5}}{PM2.5}} above 25 µg/m³, at lags of 1 to 24 months, from the
#' main model of the Brazil analysis (2003-2023; penalized P-spline, k = 6).
#' The cumulative rate ratio per 14 additional days in every month of the lag
#' window is `exp(14 * sum(brazil_pm25_effect))`, about 1.99.
#'
#' Useful as the `effect` of [simulate_dlm()] and [power_dlm()] to ask
#' whether another panel could detect an effect of this size.
#'
#' @format A numeric vector of length 24 (lags 1 to 24 months).
#' @source Pham TM et al. Impact of wildfire-related fine particulate matter
#'   on tuberculosis notifications in Brazil. Preprint,
#'   \doi{10.64898/2026.07.01.26356762}.
"brazil_pm25_effect"
