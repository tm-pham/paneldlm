
<!-- README.md is generated from README.Rmd. Please edit that file -->

# paneldlm <a href="https://tm-pham.github.io/paneldlm/"><picture><source media="(prefers-color-scheme: dark)" srcset="man/figures/logo.svg"><img src="man/figures/logo-light.svg" align="right" height="139" alt="paneldlm website" /></picture></a>

<!-- badges: start -->

[![R-CMD-check](https://github.com/tm-pham/paneldlm/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/tm-pham/paneldlm/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Penalized distributed lag models for monthly area-level count panels:
the modelling core of the wildfire PM<sub>2.5</sub> and tuberculosis
analysis in Brazil
([preprint](https://doi.org/10.64898/2026.07.01.26356762)), packaged so
that the same analysis can be run for other countries, exposures and
outcomes.

Given a panel with one row per unit (e.g. municipality) and month, the
package

- fits a distributed lag model of a monthly exposure (e.g. days above a
  PM<sub>2.5</sub> threshold) with a penalized P-spline over the lag
  dimension, high-dimensional fixed effects, lagged confounders and a
  population offset, using `mgcv::bam()`;
- computes Conley spatial HAC standard errors for the lag coefficients;
- returns lag-responses, cumulative and average per-month effects;
- fits group-specific lag-responses (e.g. by biome) and tests their
  heterogeneity;
- computes attributable cases and fractions by g-computation, with Monte
  Carlo confidence intervals.

Data preparation (downloading surveillance data, extracting gridded
exposures, building the panel) is country-specific and lives outside the
package.

## Installation

``` r
# install.packages("remotes")
remotes::install_github("tm-pham/paneldlm")
```

## Main functions

| Function                                | Purpose                                                                                    |
|-----------------------------------------|--------------------------------------------------------------------------------------------|
| `lag_block()`                           | exposure or confounder lag specification and basis                                         |
| `add_lags()`, `lag_matrix()`            | lagged columns, matched on (unit, month)                                                   |
| `fit_dlm()`                             | fit the model; `by =` for group-specific effects                                           |
| `conley_control()`                      | Conley spatial HAC settings                                                                |
| `lag_response()`, `cumulative_effect()` | effects with confidence intervals                                                          |
| `test_heterogeneity()`                  | omnibus Wald test, Cochran’s Q, I² across groups                                           |
| `attributable()`                        | attributable cases, AF, AF in the exposed                                                  |
| `plot_lag_response()`                   | ggplot of a lag-response                                                                   |
| `simulate_dlm()`, `noise_control()`     | simulate outcomes on the real data under a known effect: bias, SE calibration, CI coverage |
| `power_dlm()`                           | power and minimum detectable effect for a panel                                            |
| `brazil_pm25_effect`                    | lag-response of the Brazil main model, as a reference effect                               |

## Validation

The method was validated by a simulation study on the real Brazil panel
(fire-affected states, main-model specification). It keeps the observed
exposure, population and covariates, replaces the TB counts with counts
simulated under a known PM<sub>2.5</sub> effect, and refits the model to
each simulated data set. Because the true effect is known, this measures
type I error, bias and coverage of the Bayesian and Conley intervals,
and coverage of the attributable-case intervals, with and without
overdispersion and correlated noise. The results are reported in the
supplementary material of the paper; the simulation code needs the
Brazil panel, which is not distributed, and is kept outside this
package.

## Getting started

`vignette("paneldlm")` walks through a full analysis of a simulated
panel: fitting the model, lag-responses, cumulative effects,
attributable cases, group-specific effects and power by simulation. It
is also on the [package
website](https://tm-pham.github.io/paneldlm/articles/paneldlm.html).

## References

- Gasparrini A, Leone M (2014). Attributable risk from distributed lag
  models. *BMC Med Res Methodol* 14:55.
- Conley TG (1999). GMM estimation with cross sectional dependence. *J
  Econometrics* 92:1-45.
- Marra G, Wood SN (2012). Coverage properties of confidence intervals
  for generalized additive model components. *Scand J Stat* 39:53-74.
- Wood SN (2017). *Generalized Additive Models: An Introduction with R*,
  2nd ed.
