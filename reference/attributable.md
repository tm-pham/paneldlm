# Attributable cases and fractions

Backward attributable cases and fractions by g-computation (Gasparrini
and Leone 2014). For each unit-month, the exposure history is replaced
by a counterfactual history, and \$\$AN_i = Y_i \left(1 -
e^{-(Z^{obs}\_i - Z^{cf}\_i)\gamma}\right)\$\$ is the number of its
observed cases attributable to the difference. With a log link,
everything except the exposure term cancels in the ratio of observed to
counterfactual means, so fixed effects and covariates are not needed.

## Usage

``` r
attributable(
  fit,
  data,
  by = NULL,
  counterfactual = 0,
  cf_type = c("cap", "set"),
  n_draws = 2000,
  seed = NULL,
  ci_level = 0.95,
  ci_level_inner = NULL,
  vcov = NULL,
  rows = NULL
)
```

## Arguments

- fit:

  A `paneldlm` fit.

- data:

  The panel the fit was based on. It must contain the columns needed to
  rebuild the exposure lags, the outcome, the unit id, and the `by`
  column of the fit.

- by:

  Names of columns to report by (for example `"year"` or
  `c("region", "year")`). `NULL` for one overall row.

- counterfactual:

  Counterfactual exposure level.

- cf_type:

  `"cap"`: exposures above `counterfactual` are lowered to it (default);
  `"set"`: every lag is set to `counterfactual`.

- n_draws:

  Number of Monte Carlo draws.

- seed:

  Random seed for the draws, or `NULL` (default) to use the current RNG
  state.

- ci_level:

  Confidence level.

- ci_level_inner:

  Optional second, narrower confidence level (for example 0.80) for
  plots with inner and outer intervals.

- vcov:

  Covariance type, see
  [`vcov.paneldlm()`](https://tm-pham.github.io/paneldlm/reference/vcov.paneldlm.md).

- rows:

  Optional logical or integer index selecting the rows of `data` to use.
  By default, the rows used in the fit, so that attributable cases and
  fractions refer to the same unit-months as the model (rows dropped
  from the fit for a missing covariate or lagged covariate are left out
  too). If `data` has as many rows as the data frame passed to
  [`fit_dlm()`](https://tm-pham.github.io/paneldlm/reference/fit_dlm.md),
  it is taken to be that data frame and the fitted rows are selected by
  position. Otherwise (for example a panel loaded before the sample
  restrictions applied for the fit) they are found by unit and month,
  with a warning if some of them are not in `data`.

## Value

A data frame with one row per reporting group: the `by` columns,
`n_obs`, `n_obs_dropped`, `cases_observed`, `cases_exposed`,
`cases_exposed_unit_ever`, `attributable_cases` (+ `_lower`, `_upper`),
`af_pct`, `afe_pct`, `afe_unit_ever_pct` (each + `_lower`, `_upper`),
and the settings. With `ci_level_inner`, matching `_lower_inner` and
`_upper_inner` columns are added.

## Details

Three fractions share the numerator \\\sum AN_i\\ of a reporting group
and differ in the denominator:

- `af_pct`:

  all observed cases in the group (population attributable fraction);

- `afe_pct`:

  cases in unit-months whose lag window was exposed, i.e. differs from
  the counterfactual at any lag (attributable fraction in the exposed);

- `afe_unit_ever_pct`:

  cases in units exposed in at least one month.

Fractions are in percent.

Confidence intervals come from `n_draws` draws of the exposure
coefficients from their multivariate normal distribution (all groups
jointly when the fit has `by`). Observed counts are treated as fixed, so
the interval reflects uncertainty in \\\gamma\\ only.

## References

Gasparrini A, Leone M (2014). Attributable risk from distributed lag
models. *BMC Medical Research Methodology* 14:55.
[doi:10.1186/1471-2288-14-55](https://doi.org/10.1186/1471-2288-14-55)

## Examples

``` r
d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
fit <- fit_dlm(d, outcome = "cases",
               exposure = lag_block("exceed_days", lags = 1:12, k = 6),
               id = "unit", time = "month",
               fe = c("unit", "region_year", "region_month"),
               offset = "population",
               conley = conley_control(cutoff = 200))
attributable(fit, d, n_draws = 200, seed = 1)
#>   n_obs n_obs_dropped cases_observed cases_exposed cases_exposed_unit_ever
#> 1  2160             0          52384         52384                   52384
#>   attributable_cases attributable_cases_lower attributable_cases_upper   af_pct
#> 1           1322.413                 442.3327                 2170.886 2.524459
#>   af_pct_lower af_pct_upper  afe_pct afe_pct_lower afe_pct_upper
#> 1    0.8444042     4.144178 2.524459     0.8444042      4.144178
#>   afe_unit_ever_pct afe_unit_ever_pct_lower afe_unit_ever_pct_upper
#> 1          2.524459               0.8444042                4.144178
#>   counterfactual cf_type n_draws ci_level vcov_type
#> 1              0     cap     200     0.95    conley
attributable(fit, d, by = "year", n_draws = 200, seed = 1)
#>   year n_obs n_obs_dropped cases_observed cases_exposed cases_exposed_unit_ever
#> 1 2011   720             0          17139         17139                   17139
#> 2 2012   720             0          17384         17384                   17384
#> 3 2013   720             0          17861         17861                   17861
#>   attributable_cases attributable_cases_lower attributable_cases_upper   af_pct
#> 1           431.2168                 52.64052                 775.2354 2.515998
#> 2           321.0012                127.37898                 510.0681 1.846532
#> 3           570.1945                262.76532                 882.8524 3.192400
#>   af_pct_lower af_pct_upper  afe_pct afe_pct_lower afe_pct_upper
#> 1    0.3071388     4.523224 2.515998     0.3071388      4.523224
#> 2    0.7327369     2.934124 1.846532     0.7327369      2.934124
#> 3    1.4711680     4.942906 3.192400     1.4711680      4.942906
#>   afe_unit_ever_pct afe_unit_ever_pct_lower afe_unit_ever_pct_upper
#> 1          2.515998               0.3071388                4.523224
#> 2          1.846532               0.7327369                2.934124
#> 3          3.192400               1.4711680                4.942906
#>   counterfactual cf_type n_draws ci_level vcov_type
#> 1              0     cap     200     0.95    conley
#> 2              0     cap     200     0.95    conley
#> 3              0     cap     200     0.95    conley
```
