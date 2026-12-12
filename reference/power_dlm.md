# Power to detect an exposure effect in a panel

Runs
[`simulate_dlm()`](https://tm-pham.github.io/paneldlm/reference/simulate_dlm.md)
for a range of effect sizes and reports, for each, the share of
replicates in which the cumulative effect is significant (two-sided, at
`1 - ci_level`) and the coverage. The minimum detectable effect is the
smallest effect scale with power `target`, interpolated linearly between
the neighbouring scales run (they are sorted first). If the smallest
scale run already reaches `target`, the true minimum detectable effect
may be smaller and the value is only an upper bound; include `0` or
smaller scales to bracket it. Attribute `"mde_status"` says which case
applies.

## Usage

``` r
power_dlm(
  fit,
  data,
  effect = NULL,
  scales = c(0, 0.5, 1, 1.5, 2),
  n_sim = 100,
  per = 1,
  target = 0.8,
  seed = NULL,
  ...
)
```

## Arguments

- fit:

  A `paneldlm` fit without `by`, fitted by paneldlm \>= 0.1.0 (it must
  store its fitted means).

- data:

  The data `fit` was fitted on.

- effect:

  True lag-response: log rate ratio per unit of exposure at each lag of
  the exposure block. Default: the lag-response estimated by `fit`. Use
  an effect estimated elsewhere (e.g.
  [brazil_pm25_effect](https://tm-pham.github.io/paneldlm/reference/brazil_pm25_effect.md))
  to ask what this panel could detect.

- scales:

  Effect scales to simulate (1 = `effect` as given).

- n_sim:

  Number of replicates.

- per:

  Exposure increment for reporting rate ratios (e.g. 14 days).

- target:

  Power level defining the minimum detectable effect.

- seed:

  Base seed passed to
  [`simulate_dlm()`](https://tm-pham.github.io/paneldlm/reference/simulate_dlm.md).
  All scales use the same seed (common random numbers), which makes the
  power curve smoother. If `NULL` (default), it is drawn once from the
  current RNG state.

- ...:

  Passed to
  [`simulate_dlm()`](https://tm-pham.github.io/paneldlm/reference/simulate_dlm.md)
  (`theta`, `noise`, `cores`, ...).

## Value

A data frame with one row per scale: `effect_scale`, `true_cum_rr`
(cumulative rate ratio per `per` units), and power and coverage for the
Bayesian and (if the fit has them) Conley standard errors. The minimum
detectable scale and rate ratio are in attributes `"mde_scale"` and
`"mde_rr"`, and `"mde_status"` is `"interpolated"`, `"upper_bound"` (the
smallest scale run already reached `target`) or `"not_reached"` (no
scale reached it; `mde_scale` is `NA`).

## Details

Typical use: fit the model of interest to a candidate country's panel
(the estimate itself does not matter), then ask whether it could detect
the effect found elsewhere, e.g. `effect = brazil_pm25_effect`.

## Examples

``` r
d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
fit <- fit_dlm(d, outcome = "cases",
               exposure = lag_block("exceed_days", lags = 1:12, k = 6),
               id = "unit", time = "month",
               fe = c("unit", "region_year", "region_month"),
               offset = "population",
               conley = conley_control(cutoff = 200))
# Use a hundred or more replicates per scale in practice.
pw <- power_dlm(fit, d, scales = c(0, 1, 2), n_sim = 3, per = 14, seed = 1)
pw
#>   effect_scale true_cum_rr n_ok power_bayes coverage_bayes power_conley
#> 1            0    1.000000    3   0.0000000      1.0000000            0
#> 2            1    1.281036    3   0.6666667      1.0000000            1
#> 3            2    1.641054    3   1.0000000      0.6666667            1
#>   coverage_conley
#> 1       1.0000000
#> 2       1.0000000
#> 3       0.6666667
attr(pw, "mde_rr")
#> [1] 1.219128
```
