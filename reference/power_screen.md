# Power screen for a country before collecting its surveillance data

Estimates the power to detect a given exposure lag-response (by default
the Brazil wildfire PM_(2.5) effect) in a country, from its exposure
data, population and national notification rate alone:

1.  [`synthetic_panel()`](https://tm-pham.github.io/paneldlm/reference/synthetic_panel.md)
    builds a unit-month panel without exposure effect;

2.  the distributed lag model is fitted to it, giving the baseline (unit
    and admin-1 x year and admin-1 x month fixed effects, population
    offset);

3.  [`power_dlm()`](https://tm-pham.github.io/paneldlm/reference/power_dlm.md)
    plants the effect at each of `scales`, draws counts with the same
    overdispersion and noise, and refits the model.

## Usage

``` r
power_screen(
  units,
  population,
  exposure,
  rate_per_100k,
  lags = 1:24,
  k = 6,
  effect = brazil_pm25_effect,
  scales = c(0.5, 1, 2),
  n_sim = 50,
  per = 14,
  unit_sd = 0.5,
  theta = 6,
  noise = noise_control(0.1, 150, 0.5),
  conley_km = 300,
  cores = 1,
  seed = NULL,
  verbose = FALSE
)
```

## Arguments

- units:

  Data frame with one row per unit: `id`, `admin1` (fixed-effect
  grouping, e.g. state), `lat`, `lon`.

- population:

  Data frame with `id` and `population`, and optionally `year`
  (otherwise constant over time).

- exposure:

  Data frame with `id`, `month` (Date, 1st of month) and `days` (monthly
  exposure, e.g. days above 25 µg/m³).

- rate_per_100k:

  National notification rate per 100,000 per year.

- lags:

  Lags of the exposure (months); must match `effect`.

- k:

  P-spline basis dimension.

- effect:

  True log rate ratio per unit exposure at each lag.

- scales:

  Effect scales to simulate.

- n_sim:

  Replicates per scale.

- per:

  Exposure increment for reporting rate ratios.

- unit_sd:

  SD of log unit-level rates.

- theta:

  Negative binomial size; `Inf` for Poisson.

- noise:

  `NULL` or a
  [`noise_control()`](https://tm-pham.github.io/paneldlm/reference/noise_control.md).

- conley_km:

  Conley cutoff (km), or `NULL` for Bayesian SEs.

- cores:

  Parallel workers for
  [`simulate_dlm()`](https://tm-pham.github.io/paneldlm/reference/simulate_dlm.md).

- seed:

  Random seed, or `NULL` (default) to use the current RNG state.

- verbose:

  Print progress.

## Value

A list with `power` (the
[`power_dlm()`](https://tm-pham.github.io/paneldlm/reference/power_dlm.md)
table), `mde_scale`, `mde_rr`, `exposure` (summary of the exposure
contrast), and the settings.

## Details

Summary statistics of the exposure contrast are returned as well: the
share of unit-months with any exposure in their lag window and the
expected cases in those unit-months. These are what drive power.

## Examples

``` r
d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
units <- unique(data.frame(id = d$unit, admin1 = d$region,
                           lat = d$lat, lon = d$lon))
population <- unique(data.frame(id = d$unit, population = d$population))
exposure <- data.frame(id = d$unit, month = d$month, days = d$exceed_days)
# Use a hundred or more replicates per scale in practice.
ps <- power_screen(units, population, exposure, rate_per_100k = 50,
                   lags = 1:12, effect = rep(0.004, 12), scales = c(0, 1),
                   n_sim = 2, conley_km = 200, seed = 1)
ps$power
#>   effect_scale true_cum_rr n_ok power_bayes coverage_bayes power_conley
#> 1            0     1.00000    2           0              1            0
#> 2            1     1.95815    2           0              1            0
#>   coverage_conley
#> 1               1
#> 2               1
ps$exposure
#>   units months unit_months expected_cases_per_year pct_unit_months_exposed
#> 1    60     36        2160                 1048.17                     100
#>   expected_cases_exposed mean_days_in_window
#> 1                3144.51            17.50509
```
