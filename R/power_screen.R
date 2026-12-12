#' Synthetic count panel from exposure, population and a national rate
#'
#' Builds a unit-month panel for a country before its surveillance data are
#' available, for power screening ([power_screen()]). Expected counts are
#' \deqn{\mu_{it} = \frac{\text{rate}}{10^5 \cdot 12}\, P_{it}\, e^{u_i}}
#' with unit effects \eqn{u_i \sim N(-\sigma^2/2, \sigma^2)} (so the national
#' rate is preserved on average) and counts are drawn as negative binomial
#' with size `theta` and optional correlated noise. There is no exposure
#' effect; [power_screen()] plants one.
#'
#' Default heterogeneity and overdispersion are calibrated on Brazilian TB
#' notifications, 2003-2023: the within-state SD of log municipal rates is
#' about 0.5, and the negative binomial size at municipality-month level
#' about 6.
#'
#' @param units Data frame with one row per unit: `id`, `admin1` (fixed-effect
#'   grouping, e.g. state), `lat`, `lon`.
#' @param population Data frame with `id` and `population`, and optionally
#'   `year` (otherwise constant over time).
#' @param exposure Data frame with `id`, `month` (Date, 1st of month) and
#'   `days` (monthly exposure, e.g. days above 25 µg/m³).
#' @param rate_per_100k National notification rate per 100,000 per year.
#' @param unit_sd SD of log unit-level rates.
#' @param theta Negative binomial size; `Inf` for Poisson.
#' @param noise `NULL` or a [noise_control()].
#' @param seed Random seed, or `NULL` (default) to use the current RNG state.
#' @return A data frame with `id`, `admin1`, `month`, `year`, `lat`, `lon`,
#'   `population`, `days`, `admin1_year`, `admin1_month`, `cases`; the
#'   expected counts are in attribute `"mu"`.
#' @examples
#' d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
#' units <- unique(data.frame(id = d$unit, admin1 = d$region,
#'                            lat = d$lat, lon = d$lon))
#' population <- unique(data.frame(id = d$unit, population = d$population))
#' exposure <- data.frame(id = d$unit, month = d$month, days = d$exceed_days)
#' p <- synthetic_panel(units, population, exposure, rate_per_100k = 50,
#'                      seed = 1)
#' head(p)
#' @export
synthetic_panel <- function(units, population, exposure, rate_per_100k,
                            unit_sd = 0.5, theta = 6,
                            noise = noise_control(0.10, 150, 0.5), seed = NULL) {
  check_columns(units, c("id", "admin1", "lat", "lon"), "Unit columns")
  check_columns(population, c("id", "population"), "Population columns")
  check_columns(exposure, c("id", "month", "days"), "Exposure columns")
  if (!is.null(seed)) set.seed(seed)
  units$id <- as.character(units$id)
  population$id <- as.character(population$id)
  exposure$id <- as.character(exposure$id)
  exposure <- exposure[exposure$id %in% units$id, ]

  d <- merge(exposure[, c("id", "month", "days")], units, by = "id")
  d <- d[order(d$id, d$month), ]
  d$year <- as.integer(format(d$month, "%Y"))
  by <- if ("year" %in% names(population)) c("id", "year") else "id"
  d <- merge(d, population[, c(by, "population")], by = by, all.x = TRUE)
  d <- d[order(d$id, d$month), ]
  d <- d[!is.na(d$population) & d$population > 0, ]
  rownames(d) <- NULL
  d$admin1_year <- paste(d$admin1, d$year, sep = "_")
  d$admin1_month <- paste(d$admin1, format(d$month, "%m"), sep = "_")

  u <- stats::rnorm(nrow(units), -unit_sd^2 / 2, unit_sd)
  names(u) <- units$id
  mu <- rate_per_100k / 1e5 / 12 * d$population * exp(u[d$id])
  eps <- if (is.null(noise)) 0 else
    noise_sampler(noise, d$lat, d$lon, month_index(d$month))()
  m <- mu * exp(eps)
  d$cases <- if (is.infinite(theta)) stats::rpois(nrow(d), m) else
    stats::rnbinom(nrow(d), size = theta, mu = m)
  attr(d, "mu") <- mu
  d
}

#' Power screen for a country before collecting its surveillance data
#'
#' Estimates the power to detect a given exposure lag-response (by default
#' the Brazil wildfire \ifelse{html}{\out{PM<sub>2.5</sub>}}{\eqn{\mathrm{PM}_{2.5}}{PM2.5}} effect) in a country, from its exposure data,
#' population and national notification rate alone:
#' 1. [synthetic_panel()] builds a unit-month panel without exposure effect;
#' 2. the distributed lag model is fitted to it, giving the baseline
#'    (unit and admin-1 x year and admin-1 x month fixed effects,
#'    population offset);
#' 3. [power_dlm()] plants the effect at each of `scales`, draws counts with
#'    the same overdispersion and noise, and refits the model.
#'
#' Summary statistics of the exposure contrast are returned as well: the
#' share of unit-months with any exposure in their lag window and the
#' expected cases in those unit-months. These are what drive power.
#'
#' @inheritParams synthetic_panel
#' @param lags Lags of the exposure (months); must match `effect`.
#' @param k P-spline basis dimension.
#' @param effect True log rate ratio per unit exposure at each lag.
#' @param scales Effect scales to simulate.
#' @param n_sim Replicates per scale.
#' @param per Exposure increment for reporting rate ratios.
#' @param conley_km Conley cutoff (km), or `NULL` for Bayesian SEs.
#' @param cores Parallel workers for [simulate_dlm()].
#' @param verbose Print progress.
#' @return A list with `power` (the [power_dlm()] table), `mde_scale`,
#'   `mde_rr`, `exposure` (summary of the exposure contrast), and the
#'   settings.
#' @examples
#' d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
#' units <- unique(data.frame(id = d$unit, admin1 = d$region,
#'                            lat = d$lat, lon = d$lon))
#' population <- unique(data.frame(id = d$unit, population = d$population))
#' exposure <- data.frame(id = d$unit, month = d$month, days = d$exceed_days)
#' # Use a hundred or more replicates per scale in practice.
#' ps <- power_screen(units, population, exposure, rate_per_100k = 50,
#'                    lags = 1:12, effect = rep(0.004, 12), scales = c(0, 1),
#'                    n_sim = 2, conley_km = 200, seed = 1)
#' ps$power
#' ps$exposure
#' @export
power_screen <- function(units, population, exposure, rate_per_100k,
                         lags = 1:24, k = 6, effect = brazil_pm25_effect,
                         scales = c(0.5, 1, 2), n_sim = 50, per = 14,
                         unit_sd = 0.5, theta = 6,
                         noise = noise_control(0.10, 150, 0.5),
                         conley_km = 300, cores = 1, seed = NULL,
                         verbose = FALSE) {
  if (length(effect) != length(lags)) {
    stop("`effect` needs one value per lag.", call. = FALSE)
  }
  d <- synthetic_panel(units, population, exposure, rate_per_100k,
                       unit_sd = unit_sd, theta = theta, noise = noise,
                       seed = seed)
  X <- lag_matrix(d, "days", lags, "id", "month")
  window <- rowSums(X)
  ok <- !is.na(window)
  mu <- attr(d, "mu")
  expo <- data.frame(
    units = length(unique(d$id)),
    months = length(unique(d$month[ok])),
    unit_months = sum(ok),
    expected_cases_per_year = sum(mu[ok]) / (sum(ok) / length(unique(d$id))) * 12,
    pct_unit_months_exposed = 100 * mean(window[ok] > 0),
    expected_cases_exposed = sum(mu[ok][window[ok] > 0]),
    mean_days_in_window = mean(window[ok])
  )
  if (verbose) {
    message(sprintf("%d units, %d months; %.1f%% of unit-months exposed",
                    expo$units, expo$months, expo$pct_unit_months_exposed))
  }
  if (expo$pct_unit_months_exposed == 0) {
    return(list(power = NULL, mde_scale = NA_real_, mde_rr = NA_real_,
                exposure = expo, note = "No exposure in any lag window."))
  }
  fit <- fit_dlm(d, outcome = "cases",
                 exposure = lag_block("days", lags = lags, k = k),
                 id = "id", time = "month",
                 fe = c("id", "admin1_year", "admin1_month"),
                 offset = "population",
                 conley = if (is.null(conley_km)) NULL else conley_control(conley_km))
  pw <- power_dlm(fit, d, effect = effect, scales = scales, n_sim = n_sim,
                  per = per, theta = theta, noise = noise, cores = cores,
                  seed = seed, verbose = verbose)
  list(power = pw, mde_scale = attr(pw, "mde_scale"), mde_rr = attr(pw, "mde_rr"),
       exposure = expo,
       settings = list(rate_per_100k = rate_per_100k, lags = lags, k = k,
                       scales = scales, n_sim = n_sim, per = per,
                       unit_sd = unit_sd, theta = theta, noise = noise,
                       conley_km = conley_km))
}
