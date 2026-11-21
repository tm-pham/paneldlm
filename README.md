
<!-- README.md is generated from README.Rmd. Please edit that file -->

# paneldlm

<!-- badges: start -->
<!-- badges: end -->

Penalized distributed lag models for monthly area-level count panels:
the modelling core of the wildfire PM2.5 and tuberculosis analysis in
Brazil ([preprint](https://doi.org/10.64898/2026.07.01.26356762)),
packaged so that the same analysis can be run for other countries,
exposures and outcomes.

Given a panel with one row per unit (e.g. municipality) and month, the
package

- fits a distributed lag model of a monthly exposure (e.g. days above a
  PM2.5 threshold) with a penalized P-spline over the lag dimension,
  high-dimensional fixed effects, lagged confounders and a population
  offset, using `mgcv::bam()`;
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
remotes::install_local("path/to/paneldlm")
```

## Example

`simulate_panel()` returns a simulated panel with a known lag-response,
one row per unit and month:

``` r
library(paneldlm)
d <- simulate_panel()
head(d[, c("unit", "region", "month", "population", "exceed_days", "cases")])
#>   unit   region      month population exceed_days cases
#> 1 u001 region_A 2010-01-01      16856           0     7
#> 2 u001 region_A 2010-02-01      16856           0     5
#> 3 u001 region_A 2010-03-01      16856           0     5
#> 4 u001 region_A 2010-04-01      16856           0     8
#> 5 u001 region_A 2010-05-01      16856           1    11
#> 6 u001 region_A 2010-06-01      16856           3     3
```

Fit the distributed lag model of `exceed_days` over lags 1-12, with
Conley standard errors:

``` r
fit <- fit_dlm(
  d, outcome = "cases",
  exposure = lag_block("exceed_days", lags = 1:12, k = 6),
  id = "unit", time = "month",
  fe = c("unit", "region_year", "region_month"),
  offset = "population",
  conley = conley_control(cutoff = 200)
)
fit
#> <paneldlm fit>
#>   Outcome: cases | family: poisson | 32,400 rows used (of 36,000)
#>   Exposure: 'exceed_days', lags 1-12, ps basis (k = 6)
#>   Fixed effects: unit, region_year, region_month 
#>   Deviance explained: 93.8%
#>   Exposure SEs: Conley spatial HAC (cutoff 200 km)
```

Lag-specific rate ratios for 14 more exceedance days in a month:

``` r
lr <- lag_response(fit, scale = 14)
lr[, c("lag", "rr", "rr_lower", "rr_upper")]
#>    lag       rr  rr_lower rr_upper
#> 1    1 1.026705 1.0066485 1.047161
#> 2    2 1.040262 1.0259943 1.054728
#> 3    3 1.049876 1.0381343 1.061751
#> 4    4 1.053870 1.0418411 1.066037
#> 5    5 1.050651 1.0374410 1.064029
#> 6    6 1.040757 1.0264476 1.055266
#> 7    7 1.027842 1.0126004 1.043312
#> 8    8 1.015695 1.0007084 1.030906
#> 9    9 1.007679 0.9953470 1.020164
#> 10  10 1.004001 0.9955052 1.012569
#> 11  11 1.002914 0.9942163 1.011687
#> 12  12 1.002676 0.9885601 1.016993
plot_lag_response(lr)
```

<img src="man/figures/README-lag-response-1.png" width="100%" />

Cumulative effect over lags 1-12:

``` r
cumulative_effect(fit, scale = 14)[, c("rr", "rr_lower", "rr_upper",
                                        "avg_pct_change")]
#>         rr rr_lower rr_upper avg_pct_change
#> 1 1.372432 1.271859 1.480958       2.673313
```

Attributable cases and fractions by year. The first year (2010) has no
complete 12-month exposure history, so none of its rows enter the fit:

``` r
af <- attributable(fit, d, by = "year")
af[, c("year", "cases_observed", "attributable_cases", "af_pct", "afe_pct")]
#>    year cases_observed attributable_cases   af_pct  afe_pct
#> 1  2010              0              0.000       NA       NA
#> 2  2011          60219           1352.866 2.246577 2.246577
#> 3  2012          62135           2108.678 3.393704 3.393704
#> 4  2013          63095           2186.430 3.465299 3.465299
#> 5  2014          64592           2138.948 3.311474 3.311474
#> 6  2015          65929           2231.231 3.384293 3.384293
#> 7  2016          67391           2406.208 3.570518 3.570518
#> 8  2017          68298           1743.063 2.552143 2.552143
#> 9  2018          69494           2502.302 3.600745 3.600745
#> 10 2019          71003           2218.139 3.124008 3.124008
```

See `vignette("paneldlm")` for a full walk-through.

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

## Relation to the Brazil analysis code

The functions reproduce the original implementation in
`tb-wildfire-pm25/code/functions/` (`fit_dlm()`, `vcov_conley_bam()`,
`extract_lag_response_bam()`, `attributable_paf_bam()`) to numerical
precision; this was checked by refitting a subset of the Brazil panel
with both and comparing coefficients, Conley covariance, lag-response
and attributable fractions. `tests/testthat/test-brazil-reference.R`
checks the basis and lag-response against the saved main-model results.

Column names of `attributable()` map to the manuscript as follows:
`af_pct` = `paf`, `afe_pct` = `paf_exposed` (the reported AFE),
`afe_unit_ever_pct` = `paf_exposed_muni_ever`.

## Validation

The method was validated by a simulation study on the real Brazil panel
(fire-affected states, main-model specification). It keeps the observed
exposure, population and covariates, replaces the TB counts with counts
simulated under a known PM2.5 effect, and refits the model to each
simulated data set. Because the true effect is known, this measures type
I error, bias and coverage of the Bayesian and Conley intervals, and
coverage of the attributable-case intervals, with and without
overdispersion and correlated noise. The results are reported in the
supplementary material of the paper; the simulation code needs the
Brazil panel, which is not distributed, and is kept outside this
package.

## References

- Gasparrini A, Leone M (2014). Attributable risk from distributed lag
  models. *BMC Med Res Methodol* 14:55.
- Conley TG (1999). GMM estimation with cross sectional dependence. *J
  Econometrics* 92:1-45.
- Marra G, Wood SN (2012). Coverage properties of confidence intervals
  for generalized additive model components. *Scand J Stat* 39:53-74.
- Wood SN (2017). *Generalized Additive Models: An Introduction with R*,
  2nd ed.
