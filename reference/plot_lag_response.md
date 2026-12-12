# Plot a lag-response curve

Plot a lag-response curve

## Usage

``` r
plot_lag_response(x, scale_type = c("pct_change", "rr", "beta"), ...)
```

## Arguments

- x:

  Output of
  [`lag_response()`](https://tm-pham.github.io/paneldlm/reference/lag_response.md).

- scale_type:

  `"pct_change"` (default), `"rr"` or `"beta"`.

- ...:

  Unused.

## Value

A `ggplot` object, faceted by group when there are several.

## Examples

``` r
d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
fit <- fit_dlm(d, outcome = "cases",
               exposure = lag_block("exceed_days", lags = 1:12, k = 6),
               id = "unit", time = "month",
               fe = c("unit", "region_year", "region_month"),
               offset = "population",
               conley = conley_control(cutoff = 200))
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_lag_response(lag_response(fit, scale = 14))
}
```
