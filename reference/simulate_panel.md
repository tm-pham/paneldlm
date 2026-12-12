# Simulate a monthly area-level count panel

Generates a panel with a known exposure lag-response, for examples and
tests. Units sit at random locations in `n_regions` regions. The
exposure is a count of "exceedance days" per month with a regional fire
season, and counts are Poisson with unit effects, region-by-month
effects, a population offset and the lag-response `log_rr(l)` per
exceedance day.

## Usage

``` r
simulate_panel(
  n_units = 300,
  n_months = 120,
  max_lag = 12,
  log_rr = function(l) 0.004 * exp(-(l - 4)^2/8),
  n_regions = 3,
  rate = 5e-04,
  seed = NULL
)
```

## Arguments

- n_units:

  Number of units.

- n_months:

  Number of months.

- max_lag:

  Longest lag with a non-zero effect.

- log_rr:

  Function of the lag giving the log rate ratio per exposure unit, or a
  list of such functions, one per region, for heterogeneous effects.

- n_regions:

  Number of regions.

- rate:

  Baseline cases per person-month.

- seed:

  Random seed, or `NULL` (default) to use the current RNG state.

## Value

A data frame with columns `unit`, `region`, `month` (Date), `year`,
`lat`, `lon`, `population`, `exceed_days`, `temp`, `cases`, and helper
fixed-effect columns `region_year` and `region_month`. The true
lag-response is in attribute `"truth"`.

## Examples

``` r
d <- simulate_panel(n_units = 50, n_months = 60)
head(d)
#>   unit   region       lat       lon population      month year exceed_days
#> 1 u001 region_C -13.36846 -62.50482     109445 2010-01-01 2010           0
#> 2 u001 region_C -13.36846 -62.50482     109445 2010-02-01 2010          16
#> 3 u001 region_C -13.36846 -62.50482     109445 2010-03-01 2010           4
#> 4 u001 region_C -13.36846 -62.50482     109445 2010-04-01 2010           0
#> 5 u001 region_C -13.36846 -62.50482     109445 2010-05-01 2010           0
#> 6 u001 region_C -13.36846 -62.50482     109445 2010-06-01 2010           0
#>       temp cases   region_year region_month
#> 1 22.85905    23 region_C.2010   region_C.1
#> 2 25.75499    34 region_C.2010   region_C.2
#> 3 25.45323    29 region_C.2010   region_C.3
#> 4 27.82778    22 region_C.2010   region_C.4
#> 5 27.32364    31 region_C.2010   region_C.5
#> 6 26.93351    31 region_C.2010   region_C.6
```
