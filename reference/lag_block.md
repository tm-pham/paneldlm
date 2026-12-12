# Specify a distributed-lag term

Describes one lagged variable and the spline basis placed over its lag
index. The lagged values come either from a raw monthly column (`var`,
lagged internally with
[`lag_matrix()`](https://tm-pham.github.io/paneldlm/reference/lag_matrix.md))
or from lag columns already in the data (`cols`).

## Usage

``` r
lag_block(
  var = NULL,
  cols = NULL,
  lags = NULL,
  basis = c("ps", "ns"),
  k = 6,
  name = NULL
)
```

## Arguments

- var:

  Name of a raw monthly column to lag. Give either `var` or `cols`.

- cols:

  Names of pre-built lag columns, ordered as `lags`. Useful when the
  lags were built before the panel was filtered, or when a column is not
  a simple lag (for example a rolling mean over lags `1..l`).

- lags:

  Integer lag positions in months. Required with `var`; defaults to
  `seq_along(cols)` with `cols`.

- basis:

  `"ps"` (penalized P-spline, default) or `"ns"` (unpenalized natural
  spline).

- k:

  Basis dimension for `"ps"`, degrees of freedom for `"ns"`.

- name:

  Short label used in the model term names. Defaults to a cleaned
  version of `var` (or `"x"` with `cols`).

## Value

An object of class `paneldlm_block`.

## Details

The lag-response is \\\beta(l) = B(l, \cdot)\gamma\\. For the model, the
lag matrix \\X\\ (rows = unit-months, columns = lags) is projected onto
the basis, \\Z = X B\\, and \\Z\\ enters the regression as one matrix
term.

- `basis = "ps"`: P-spline of dimension `k` with a second-order
  difference penalty, estimated by fREML through
  `mgcv::bam(paraPen = )`.

- `basis = "ns"`: unpenalized natural cubic spline with `k` degrees of
  freedom (intercept included) and boundary knots at the ends of the lag
  range, so the lag-response is free at every lag, including the first.

## Examples

``` r
lag_block("days_above_25", lags = 1:24, k = 6)
#> <paneldlm lag block 'days_above_25'> var = 'days_above_25', lags 1-24, penalized P-spline basis, k = 6
lag_block(cols = paste0("temp_mean_lag", 1:24, "mo"), basis = "ns", k = 3,
          name = "temp")
#> <paneldlm lag block 'temp'> 24 pre-built columns, lags 1-24, natural spline basis, k = 3
```
