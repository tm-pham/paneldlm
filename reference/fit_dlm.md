# Fit a distributed lag model to an area-level count panel

Fits \$\$\log E\[Y\_{it}\] = \sum_l \beta\_{g(i)}(l)\\ X\_{i,t-l} +
\text{lagged covariates} + \text{covariates} + \text{fixed effects} +
\log(\text{offset}\_{it})\$\$ with
[`mgcv::bam()`](https://rdrr.io/pkg/mgcv/man/bam.html). The exposure
lag-response \\\beta(l)\\ is carried by the basis of `exposure` (see
[`lag_block()`](https://tm-pham.github.io/paneldlm/reference/lag_block.md));
with a P-spline basis its smoothness is chosen by fREML. Fixed effects
enter as parametric factor terms (no shrinkage).

## Usage

``` r
fit_dlm(
  data,
  outcome,
  exposure,
  id,
  time,
  fe = id,
  covariates = character(),
  lagged_covariates = list(),
  offset = NULL,
  by = NULL,
  family = stats::poisson(),
  conley = NULL,
  scpc = NULL,
  weights = NULL,
  nthreads = 1,
  keep_model = TRUE,
  verbose = FALSE
)
```

## Arguments

- data:

  Data frame with one row per unit and month.

- outcome:

  Name of the count outcome column.

- exposure:

  A
  [`lag_block()`](https://tm-pham.github.io/paneldlm/reference/lag_block.md)
  for the exposure of interest.

- id:

  Name of the unit identifier column.

- time:

  Name of the month column (`Date` or integer month index).

- fe:

  Names of fixed-effect columns (coerced to factors). Build interactions
  such as region-by-year as columns beforehand.

- covariates:

  Names of other covariate columns, entered linearly (or as factors if
  they are factors/characters).

- lagged_covariates:

  A list of
  [`lag_block()`](https://tm-pham.github.io/paneldlm/reference/lag_block.md)s
  for lagged confounders (for example temperature and precipitation).

- offset:

  Name of the population (exposure-time) column;
  [`log()`](https://rdrr.io/r/base/Log.html) of it enters as an offset.
  `NULL` for none.

- by:

  Optional name of a grouping column for group-specific exposure
  lag-responses.

- family:

  A family object: [`poisson()`](https://rdrr.io/r/stats/family.html)
  (default), or for example
  [`mgcv::nb()`](https://rdrr.io/pkg/mgcv/man/negbin.html).

- conley:

  `NULL` (default) or a
  [`conley_control()`](https://tm-pham.github.io/paneldlm/reference/conley_control.md)
  for Conley spatial HAC standard errors on the exposure coefficients.

- scpc:

  `NULL` (default) or a
  [`scpc_control()`](https://tm-pham.github.io/paneldlm/reference/scpc_control.md)
  for SCPC / C-SCPC confidence intervals for the average exposure
  effect; see
  [`scpc_effect()`](https://tm-pham.github.io/paneldlm/reference/scpc_effect.md).

- weights:

  Optional name of a prior-weights column.

- nthreads:

  Passed to `bam()`.

- keep_model:

  Keep the (slimmed) `bam` object in the result. The methods of this
  package do not need it.

- verbose:

  Print progress.

## Value

An object of class `paneldlm`, with components:

- `coefficients`:

  Exposure and lagged-covariate basis coefficients.

- `vcov`:

  A list of covariance matrices for those coefficients: `bayes` (`Vp`),
  `bayes_unconditional` (`Vc`) and, when requested, `conley` (exposure
  coefficients only).

- `exposure`:

  The exposure block and a table `terms` mapping each group to its model
  term and coefficient names.

- `lagged_covariates`:

  The lagged covariate blocks and their terms.

- `spec`:

  Column names and settings used.

- `scpc`:

  SCPC / C-SCPC results when requested (log rate ratio per unit of
  exposure; use
  [`scpc_effect()`](https://tm-pham.github.io/paneldlm/reference/scpc_effect.md)).

- `fit_info`:

  Rows used, fitted means, deviance explained, smoothing parameters,
  fitting time.

- `model`:

  The slimmed `bam` fit, if `keep_model = TRUE`.

## Details

With `by`, the exposure gets a separate lag-response, with its own
penalty, for each level of the grouping column (for example biome or
natural region); see
[`test_heterogeneity()`](https://tm-pham.github.io/paneldlm/reference/test_heterogeneity.md).
A main effect for the group is not added: it is absorbed by unit fixed
effects when groups are nested in units. Add it to `covariates`
otherwise.

## Examples

``` r
d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
fit <- fit_dlm(d, outcome = "cases",
               exposure = lag_block("exceed_days", lags = 1:12, k = 6),
               id = "unit", time = "month",
               fe = c("unit", "region_year", "region_month"),
               offset = "population",
               conley = conley_control(cutoff = 200))
fit
#> <paneldlm fit>
#>   Outcome: cases | family: poisson | 2,160 rows used (of 2,880)
#>   Exposure: 'exceed_days', lags 1-12, ps basis (k = 6)
#>   Fixed effects: unit, region_year, region_month 
#>   Deviance explained: 95.8%
#>   Exposure SEs: Conley spatial HAC (cutoff 200 km) 
```
