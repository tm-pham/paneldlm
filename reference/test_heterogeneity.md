# Test whether the cumulative exposure effect differs between groups

For a fit with `by`, tests \\H_0: \theta_1 = \dots = \theta_G\\, where
\\\theta_g = w^\top \gamma_g\\ is the cumulative log rate ratio of group
\\g\\ per unit of exposure and \\w\\ sums the basis over all lags.

## Usage

``` r
test_heterogeneity(fit, reference = 1, vcov = NULL)
```

## Arguments

- fit:

  A `paneldlm` fit with `by`.

- reference:

  Index or label of the reference group (default the first).

- vcov:

  Covariance type, see
  [`vcov.paneldlm()`](https://tm-pham.github.io/paneldlm/reference/vcov.paneldlm.md).

## Value

A one-row data frame (`reference_group`, `df`, `chi2_stat`, `p_value`,
`Q_stat`, `Q_df`, `Q_p_value`, `tau2_DL`, `I2`), with the per-group
cumulative log rate ratios and variances in attribute `"groups"`.

## Details

- Omnibus Wald test of the \\G - 1\\ contrasts against the reference
  group, using the joint covariance of all groups' coefficients. With a
  Conley covariance this includes the spatial covariance between groups,
  which matters when groups share borders or smoke plumes.

- Cochran's Q, the DerSimonian-Laird \\\tau^2\\ and \\I^2\\, treating
  each group's \\\theta_g\\ as an independent estimate with variance
  \\w^\top V\_{gg} w\\.

## Examples

``` r
d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
fit_by <- fit_dlm(d, outcome = "cases",
                  exposure = lag_block("exceed_days", lags = 1:12, k = 6),
                  id = "unit", time = "month",
                  fe = c("unit", "region_year", "region_month"),
                  offset = "population", by = "region")
test_heterogeneity(fit_by)
#>   reference_group df chi2_stat   p_value   Q_stat Q_df Q_p_value tau2_DL I2
#> 1        region_A  2  1.495191 0.4735037 1.495191    2 0.4735037       0  0
#>   vcov_type
#> 1     bayes
```
