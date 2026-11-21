#' Simulate a monthly area-level count panel
#'
#' Generates a panel with a known exposure lag-response, for examples and
#' tests. Units sit at random locations in `n_regions` regions. The exposure
#' is a count of "exceedance days" per month with a regional fire season,
#' and counts are Poisson with unit effects, region-by-month effects, a
#' population offset and the lag-response `log_rr(l)` per exceedance day.
#'
#' @param n_units Number of units.
#' @param n_months Number of months.
#' @param max_lag Longest lag with a non-zero effect.
#' @param log_rr Function of the lag giving the log rate ratio per exposure
#'   unit, or a list of such functions, one per region, for heterogeneous
#'   effects.
#' @param n_regions Number of regions.
#' @param rate Baseline cases per person-month.
#' @param seed Random seed, or `NULL` (default) to use the current RNG state.
#'
#' @return A data frame with columns `unit`, `region`, `month` (Date),
#'   `year`, `lat`, `lon`, `population`, `exceed_days`, `temp`, `cases`, and
#'   helper fixed-effect columns `region_year` and `region_month`. The true
#'   lag-response is in attribute `"truth"`.
#' @export
#' @examples
#' d <- simulate_panel(n_units = 50, n_months = 60)
#' head(d)
simulate_panel <- function(n_units = 300, n_months = 120, max_lag = 12,
                           log_rr = function(l) 0.004 * exp(-(l - 4)^2 / 8),
                           n_regions = 3, rate = 5e-4, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  region <- sample(seq_len(n_regions), n_units, replace = TRUE)
  units <- data.frame(
    unit = sprintf("u%03d", seq_len(n_units)),
    region = factor(paste0("region_", LETTERS[region])),
    lat = -5 - 3 * region + stats::runif(n_units, -1.5, 1.5),
    lon = -60 + stats::runif(n_units, -4, 4),
    population = round(exp(stats::rnorm(n_units, log(3e4), 1))),
    unit_eff = stats::rnorm(n_units, 0, 0.3)
  )
  months <- seq(as.Date("2010-01-01"), by = "month", length.out = n_months)
  d <- merge(units, data.frame(month = months), by = NULL)
  d <- d[order(d$unit, d$month), ]
  rownames(d) <- NULL
  d$year <- as.integer(format(d$month, "%Y"))
  moy <- as.integer(format(d$month, "%m"))
  r <- as.integer(d$region)

  # Fire season peaking in a region-specific month, with year-to-year and
  # unit-level variation; capped at the number of days in a month.
  peak <- c(8, 9, 2, 10, 3)[(r - 1) %% 5 + 1]
  season <- exp(-((moy - peak + 6) %% 12 - 6)^2 / 3)
  yr_eff <- stats::rgamma(n_months, 2, 2)[match(d$month, months)]
  lambda <- 6 * season * yr_eff * stats::rgamma(nrow(d), 3, 3)
  d$exceed_days <- pmin(stats::rpois(nrow(d), lambda), 30)
  d$temp <- 25 + 3 * sin(2 * pi * (moy - peak) / 12) + stats::rnorm(nrow(d))

  lags <- 1:max_lag
  X <- lag_matrix(d, "exceed_days", lags, id = "unit", time = "month")
  fns <- if (is.function(log_rr)) rep(list(log_rr), n_regions) else log_rr
  stopifnot(length(fns) == n_regions)
  eff <- vapply(seq_len(n_regions), function(j) fns[[j]](lags), numeric(max_lag))
  dl <- rowSums(X * t(eff[, r]))
  dl[is.na(dl)] <- 0

  rm_eff <- stats::rnorm(n_regions * 12, 0, 0.15)[(r - 1) * 12 + moy]
  trend <- 0.02 * (d$year - min(d$year))
  eta <- log(rate) + log(d$population) + d$unit_eff[match(d$unit, units$unit)] +
    rm_eff + trend + 0.01 * (d$temp - 25) + dl
  d$cases <- stats::rpois(nrow(d), exp(eta))
  d$region_year <- interaction(d$region, d$year, drop = TRUE)
  d$region_month <- interaction(d$region, moy, drop = TRUE)
  d$unit_eff <- NULL

  truth <- data.frame(group = rep(levels(d$region), each = max_lag),
                      lag = rep(lags, n_regions), log_rr = as.vector(eff))
  attr(d, "truth") <- truth
  d
}
