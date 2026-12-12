# Covariance of the lag coefficients

Covariance of the lag coefficients

## Usage

``` r
# S3 method for class 'paneldlm'
vcov(object, type = NULL, ...)
```

## Arguments

- object:

  A `paneldlm` fit.

- type:

  `"conley"` (default when available), `"bayes"` (`Vp`) or
  `"bayes_unconditional"` (`Vc`).

- ...:

  Unused.

## Value

A covariance matrix. For `"conley"` it covers the exposure coefficients
only.

## Examples

``` r
d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
fit <- fit_dlm(d, outcome = "cases",
               exposure = lag_block("exceed_days", lags = 1:12, k = 6),
               id = "unit", time = "month",
               fe = c("unit", "region_year", "region_month"),
               offset = "population",
               conley = conley_control(cutoff = 200))
dim(vcov(fit))                  # Conley, exposure coefficients only
#> [1] 6 6
dim(vcov(fit, type = "bayes"))  # all model coefficients
#> [1] 6 6
```
