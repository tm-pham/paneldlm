# Getting started with paneldlm

`paneldlm` fits distributed lag models of a monthly exposure on
area-level counts, and turns the fit into lag-responses, cumulative
effects and attributable cases. This vignette walks through an analysis
on a simulated panel whose true lag-response is known.

``` r

library(paneldlm)
set.seed(1)
d <- simulate_panel(n_units = 200, n_months = 96, max_lag = 12)
head(d[, c("unit", "region", "month", "population", "exceed_days", "cases")])
#>   unit   region      month population exceed_days cases
#> 1 u001 region_A 2010-01-01      91344           0    42
#> 2 u001 region_A 2010-02-01      91344           0    30
#> 3 u001 region_A 2010-03-01      91344           0    32
#> 4 u001 region_A 2010-04-01      91344           0    23
#> 5 u001 region_A 2010-05-01      91344           0    28
#> 6 u001 region_A 2010-06-01      91344           4    24
```

Each row is a unit-month. `exceed_days` is the number of days in the
month above a pollution threshold; `cases` is the count outcome.

## The panel format

The package needs one row per unit and month, with:

| Role | Example column | Notes |
|----|----|----|
| unit id | `unit` | municipality code |
| month | `month` | `Date` (any day of the month) or an integer month index |
| outcome | `cases` | counts |
| population | `population` | enters as `offset(log(population))` |
| exposure | `exceed_days` | raw monthly values, or pre-built lag columns |
| fixed effects | `unit`, `region_year`, `region_month` | build interactions as columns |
| coordinates | `lat`, `lon` | only for Conley standard errors |

Lags are built by matching (unit, month), so a missing month gives `NA`
rather than silently shifting. If you restrict the fit to later years,
build the lag columns first with
[`add_lags()`](https://tm-pham.github.io/paneldlm/reference/lag_matrix.md)
so the early rows keep their history.

## Fitting

``` r

fit <- fit_dlm(
  d,
  outcome  = "cases",
  exposure = lag_block("exceed_days", lags = 1:12, k = 6),
  lagged_covariates = list(lag_block("temp", lags = 1:12, basis = "ns", k = 3)),
  id = "unit", time = "month",
  fe = c("unit", "region_year", "region_month"),
  offset = "population",
  conley = conley_control(cutoff = 200)
)
fit
#> <paneldlm fit>
#>   Outcome: cases | family: poisson | 16,800 rows used (of 19,200)
#>   Exposure: 'exceed_days', lags 1-12, ps basis (k = 6)
#>   Lagged covariates: temp 
#>   Fixed effects: unit, region_year, region_month 
#>   Deviance explained: 97.7%
#>   Exposure SEs: Conley spatial HAC (cutoff 200 km)
```

The exposure lag-response uses a P-spline with `k = 6` basis functions
whose smoothness is estimated (fREML); temperature enters as an
unpenalized natural-spline distributed lag. Unit and region-by-year and
region-by-month fixed effects are ordinary factor terms.

## Lag-response and cumulative effect

``` r

lr <- lag_response(fit, scale = 10)
head(lr[, c("lag", "rr", "rr_lower", "rr_upper")])
#>   lag       rr rr_lower rr_upper
#> 1   1 1.013342 1.004362 1.022401
#> 2   2 1.028666 1.024633 1.032716
#> 3   3 1.039127 1.035421 1.042847
#> 4   4 1.043161 1.038721 1.047620
#> 5   5 1.039324 1.034888 1.043778
#> 6   6 1.028524 1.025051 1.032009
plot_lag_response(lr)
```

![Rate ratio for 10 more exceedance days at each lag from 1 to 12
months, with a 95% confidence band; the rate ratio rises above 1 over
the first months and returns towards 1 at longer
lags.](paneldlm_files/figure-html/unnamed-chunk-4-1.png)

The effect of 10 more exceedance days in every month of the lag window:

``` r

cumulative_effect(fit, scale = 10)[, c("rr", "rr_lower", "rr_upper",
                                        "avg_pct_change")]
#>         rr rr_lower rr_upper avg_pct_change
#> 1 1.212858 1.194366 1.231636       1.621161
truth <- attr(d, "truth")
exp(10 * sum(truth$log_rr[truth$group == "region_A"]))  # true value
#> [1] 1.212653
```

## Attributable cases

Cases attributable to all exceedance days (counterfactual: zero days),
with 95% Monte Carlo intervals, overall and by year:

``` r

attributable(fit, d, n_draws = 500)[, c("cases_observed", "attributable_cases",
                                         "af_pct", "af_pct_lower",
                                         "af_pct_upper")]
#>   cases_observed attributable_cases   af_pct af_pct_lower af_pct_upper
#> 1         552988           17874.42 3.232334     2.986073     3.470932
by_year <- attributable(fit, d, by = "year", n_draws = 500)
by_year[, c("year", "attributable_cases", "afe_pct")]
#>   year attributable_cases  afe_pct
#> 1 2011           2900.564 3.878278
#> 2 2012           2519.255 3.331555
#> 3 2013           2232.776 2.905634
#> 4 2014           3003.061 3.789399
#> 5 2015           2672.358 3.288529
#> 6 2016           2618.523 3.178977
#> 7 2017           1927.879 2.326811
```

## Group-specific effects

With `by`, each group gets its own lag-response and penalty.
[`test_heterogeneity()`](https://tm-pham.github.io/paneldlm/reference/test_heterogeneity.md)
tests whether the cumulative effects differ, using the joint (Conley)
covariance across groups.

``` r

fit_g <- fit_dlm(
  d, outcome = "cases",
  exposure = lag_block("exceed_days", lags = 1:12, k = 6),
  id = "unit", time = "month",
  fe = c("unit", "region_year", "region_month"),
  offset = "population", by = "region",
  conley = conley_control(cutoff = 200)
)
cumulative_effect(fit_g, scale = 10)[, c("group", "rr", "rr_lower", "rr_upper")]
#>      group       rr rr_lower rr_upper
#> 1 region_A 1.230660 1.170785 1.293596
#> 2 region_B 1.225174 1.120967 1.339067
#> 3 region_C 1.172367 1.119284 1.227967
test_heterogeneity(fit_g)
#>   reference_group df chi2_stat   p_value   Q_stat Q_df Q_p_value      tau2_DL
#> 1        region_A  2  2.019405 0.3643273 2.149337    2  0.341411 6.506112e-07
#>         I2 vcov_type
#> 1 6.948039    conley
```

The simulated effect is the same in every region, so no heterogeneity is
expected here.

## Checking the method and the power by simulation

[`simulate_dlm()`](https://tm-pham.github.io/paneldlm/reference/simulate_dlm.md)
runs a *plasmode* simulation on the real panel: it keeps the exposure,
population, fixed effects and fitted baseline, plants a known
lag-response, draws new counts and refits the same model. Its summary
gives bias, standard-error calibration, confidence-interval coverage and
the rejection rate.
[`noise_control()`](https://tm-pham.github.io/paneldlm/reference/noise_control.md)
adds spatially and temporally correlated variation, the situation Conley
standard errors are designed for.

``` r

sim <- simulate_dlm(fit, d, n_sim = 20, theta = 10,
                    noise = noise_control(sd = 0.15, range_km = 200, rho = 0.5))
summary(sim)
#> <paneldlm simulation> 20 replicates (0 failed), 16,800 rows, effect scale 1, NB(theta = 10), noise sd 0.15 / 200 km / rho 0.5
#> 
#> Cumulative effect (log RR per unit exposure, all lags):
#>  se_type n_ok  truth mean_estimate     bias relative_bias empirical_sd mean_se
#>    bayes   20 0.0193        0.0199 0.000614        0.0318       0.0102 0.00202
#>   conley   20 0.0193        0.0199 0.000614        0.0318       0.0102 0.00757
#>  se_ratio coverage rejection_rate coverage_mc_se
#>     0.198     0.30           0.95         0.0487
#>     0.744     0.85           0.65         0.0487
#> 
#> Lag-specific 95% CI coverage: mean 0.867, range 0.750-0.950
```

With correlated noise, the model-based (Bayesian) standard errors are
too small and their intervals under-cover, while the Conley intervals
stay close to the nominal level. (Use a few hundred replicates in
practice.)

[`power_dlm()`](https://tm-pham.github.io/paneldlm/reference/power_dlm.md)
repeats this over a range of effect sizes. To ask whether a panel could
detect the effect estimated for Brazil, pass
`effect = brazil_pm25_effect` (per exceedance day, lags 1-24) to a fit
with 24 lags. The minimum detectable effect is returned as an attribute.

``` r

pw <- power_dlm(fit_24_lags, panel, effect = brazil_pm25_effect,
                scales = c(0, 0.5, 1, 2), n_sim = 100, per = 14, theta = 10)
attr(pw, "mde_rr")
```

The validation of the method on the Brazil panel, using
[`simulate_dlm()`](https://tm-pham.github.io/paneldlm/reference/simulate_dlm.md),
is reported in the supplementary material of the paper.
