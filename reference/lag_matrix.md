# Lagged copies of a monthly panel variable

`lag_matrix()` returns a matrix whose column `j` holds `var` at month
`t - lags[j]` of the same unit. `add_lags()` appends those columns to
the data.

## Usage

``` r
lag_matrix(data, var, lags, id, time)

add_lags(data, var, lags, id, time, prefix = var)
```

## Arguments

- data:

  Data frame with one row per unit and month.

- var:

  Name of the column to lag.

- lags:

  Integer vector of lags in months (0 = current month).

- id:

  Name of the unit identifier column.

- time:

  Name of the month column: a `Date` (any day within the month) or an
  integer month counter.

- prefix:

  Prefix of the new column names (default `var`).

## Value

`lag_matrix()`: a `nrow(data) x length(lags)` numeric matrix.
`add_lags()`: `data` with columns `<prefix>_lag<k>` (or `_lead<k>`)
added.

## Details

Lags are found by matching (unit, month) keys rather than by shifting
rows, so the data need not be sorted and a missing month gives `NA`
instead of silently borrowing the value from a different month. A
negative lag is a lead (month `t + |lag|`), which is useful for
falsification checks.

Build lags on the full panel *before* dropping early months or
restricting the fit window; otherwise the retained rows lose their
exposure history.

## Examples

``` r
d <- data.frame(id = rep(1:2, each = 4),
                month = rep(seq(as.Date("2020-01-01"), by = "month",
                                length.out = 4), 2),
                x = 1:8)
lag_matrix(d, "x", lags = 1:2, id = "id", time = "month")
#>      x_lag1 x_lag2
#> [1,]     NA     NA
#> [2,]      1     NA
#> [3,]      2      1
#> [4,]      3      2
#> [5,]     NA     NA
#> [6,]      5     NA
#> [7,]      6      5
#> [8,]      7      6
```
