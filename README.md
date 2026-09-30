# paneldlm

Penalized distributed lag models for monthly area-level count panels: the
modelling core of the wildfire PM2.5 and tuberculosis analysis in Brazil
([preprint](https://doi.org/10.64898/2026.07.01.26356762)), packaged so that
the same analysis can be run for other countries, exposures and outcomes.

Given a panel with one row per unit (e.g. municipality) and month, the package

- fits a distributed lag model of a monthly exposure (e.g. days above a
  PM2.5 threshold) with a penalized P-spline over the lag dimension,
  high-dimensional fixed effects, lagged confounders and a population
  offset, using `mgcv::bam()`;
- computes Conley spatial HAC standard errors for the lag coefficients;
- returns lag-responses, cumulative and average per-month effects;
- fits group-specific lag-responses (e.g. by biome) and tests their
  heterogeneity;
- computes attributable cases and fractions by g-computation, with Monte
  Carlo confidence intervals.

Data preparation (downloading surveillance data, extracting gridded
exposures, building the panel) is country-specific and lives outside the
package.

## Installation

```r
# install.packages("remotes")
remotes::install_local("path/to/paneldlm")
```

## Example

```r
library(paneldlm)
d <- simulate_panel()

fit <- fit_dlm(
  d, outcome = "cases",
  exposure = lag_block("exceed_days", lags = 1:12, k = 6),
  id = "unit", time = "month",
  fe = c("unit", "region_year", "region_month"),
  offset = "population",
  conley = conley_control(cutoff = 200)
)

lag_response(fit, scale = 14)       # lag-specific rate ratios
cumulative_effect(fit, scale = 14)  # cumulative over lags 1-12
attributable(fit, d, by = "year")   # attributable cases and fractions
```

See `vignette("paneldlm")` for a full walk-through.

## Main functions

| Function | Purpose |
|---|---|
| `lag_block()` | exposure or confounder lag specification and basis |
| `add_lags()`, `lag_matrix()` | lagged columns, matched on (unit, month) |
| `fit_dlm()` | fit the model; `by =` for group-specific effects |
| `conley_control()` | Conley spatial HAC settings |
| `lag_response()`, `cumulative_effect()` | effects with confidence intervals |
| `test_heterogeneity()` | omnibus Wald test, Cochran's Q, I² across groups |
| `attributable()` | attributable cases, AF, AF in the exposed |
| `plot_lag_response()` | ggplot of a lag-response |
| `simulate_dlm()`, `noise_control()` | simulate outcomes on the real data under a known effect: bias, SE calibration, CI coverage |
| `power_dlm()` | power and minimum detectable effect for a panel |
| `brazil_pm25_effect` | lag-response of the Brazil main model, as a reference effect |

## Relation to the Brazil analysis code

The functions reproduce the original implementation in
`tb-wildfire-pm25/code/functions/` (`fit_dlm()`, `vcov_conley_bam()`,
`extract_lag_response_bam()`, `attributable_paf_bam()`) to numerical
precision. `inst/validation/compare_brazil_original.R` refits a subset of the
Brazil panel with both and compares coefficients, Conley covariance,
lag-response and attributable fractions. `tests/testthat/test-brazil-reference.R`
checks the basis and lag-response against the saved main-model results.

Column names of `attributable()` map to the manuscript as follows:
`af_pct` = `paf`, `afe_pct` = `paf_exposed` (the reported AFE),
`afe_unit_ever_pct` = `paf_exposed_muni_ever`.

## Validation

`inst/simulations/validation_brazil.R` is a simulation study on the real
Brazil panel (fire-affected states, main-model specification). It keeps the
observed exposure, population and covariates, replaces the TB counts with
counts simulated under a known PM2.5 effect, and refits the model to each
simulated data set. Because the true effect is known, this measures type I
error, bias and coverage of the Bayesian and Conley intervals, and coverage of the
attributable-case intervals, with and without overdispersion and correlated
noise. Summary and figures: `inst/simulations/VALIDATION.md`.

## References

- Gasparrini A, Leone M (2014). Attributable risk from distributed lag
  models. *BMC Med Res Methodol* 14:55.
- Conley TG (1999). GMM estimation with cross sectional dependence.
  *J Econometrics* 92:1-45.
- Marra G, Wood SN (2012). Coverage properties of confidence intervals for
  generalized additive model components. *Scand J Stat* 39:53-74.
- Wood SN (2017). *Generalized Additive Models: An Introduction with R*,
  2nd ed.
