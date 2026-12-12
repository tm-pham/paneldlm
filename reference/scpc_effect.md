# Average exposure effect with SCPC / C-SCPC intervals

Average exposure effect with SCPC / C-SCPC intervals

## Usage

``` r
scpc_effect(fit, scale = 1)
```

## Arguments

- fit:

  A `paneldlm` fit with `scpc = scpc_control(...)`.

- scale:

  Exposure increment the effects refer to.

## Value

A data frame with one row per group, method and `rho_max`: `q`, critical
value `cv`, `se` and the estimate and interval as log rate ratio
(`beta`, `beta_lower`, `beta_upper`) and as average percent change per
lag (`avg_pct_change`, `_lower`, `_upper`), and the p-value.

## Examples

``` r
d <- simulate_panel(n_units = 40, n_months = 48, seed = 1)
fit <- fit_dlm(d, outcome = "cases",
               exposure = lag_block("exceed_days", lags = 1:12, k = 6),
               id = "unit", time = "month",
               fe = c("unit", "region_year", "region_month"),
               offset = "population",
               scpc = scpc_control(rho_max = 0.03, q_max = 10))
scpc_effect(fit, scale = 14)
#>   group method rho_max q       cv         p scale         se        beta
#> 1  <NA>   SCPC    0.03 7 2.525572 0.7352394    14 0.01001168 0.003826381
#> 2  <NA> C-SCPC    0.03 7 2.750655 0.7531615    14 0.01001168 0.003826381
#>    beta_lower beta_upper avg_pct_change avg_pct_change_lower
#> 1 -0.02145884 0.02911161       0.383371            -2.123024
#> 2 -0.02371230 0.03136506       0.383371            -2.343337
#>   avg_pct_change_upper
#> 1             2.953949
#> 2             3.186213
```
