# Plasmode simulation from a fitted model

Simulates new outcomes on the real panel of a fit and refits the same
model to each, to check bias, standard errors, confidence-interval
coverage and power under a known exposure effect.

## Usage

``` r
simulate_dlm(
  fit,
  data,
  n_sim = 200,
  effect = NULL,
  effect_scale = 1,
  theta = NULL,
  noise = NULL,
  attributable = FALSE,
  af_draws = 200,
  ci_level = 0.95,
  cores = 1,
  seed = NULL,
  verbose = FALSE
)

# S3 method for class 'paneldlm_sim'
summary(object, ...)
```

## Arguments

- fit:

  A `paneldlm` fit without `by`, fitted by paneldlm \>= 0.1.0 (it must
  store its fitted means).

- data:

  The data `fit` was fitted on.

- n_sim:

  Number of replicates.

- effect:

  True lag-response: log rate ratio per unit of exposure at each lag of
  the exposure block. Default: the lag-response estimated by `fit`. Use
  an effect estimated elsewhere (e.g.
  [brazil_pm25_effect](https://tm-pham.github.io/paneldlm/reference/brazil_pm25_effect.md))
  to ask what this panel could detect.

- effect_scale:

  Multiplier \\s\\ for `effect` (0 = no effect, for type I error).

- theta:

  Negative binomial size parameter for the simulated counts (variance
  \\\mu + \mu^2/\theta\\); `NULL` or `Inf` for Poisson.

- noise:

  `NULL` or a
  [`noise_control()`](https://tm-pham.github.io/paneldlm/reference/noise_control.md)
  for spatially and temporally correlated extra variation.

- attributable:

  Also estimate attributable cases in each replicate and record their
  coverage.

- af_draws:

  Monte Carlo draws for
  [`attributable()`](https://tm-pham.github.io/paneldlm/reference/attributable.md)
  per replicate.

- ci_level:

  Confidence level used for coverage.

- cores:

  Number of parallel worker processes (a socket cluster; the workers use
  the installed version of paneldlm).

- seed:

  Base seed; replicate `r` uses `seed + r`. If `NULL` (default), the
  base seed is drawn from the current RNG state, so calling
  [`set.seed()`](https://rdrr.io/r/base/Random.html) first makes the
  simulation reproducible.

- verbose:

  Print progress.

- object:

  A `paneldlm_sim`.

- ...:

  Unused.

## Value

An object of class `paneldlm_sim`: a list with `results` (one row per
replicate: estimate and standard errors of the cumulative effect, and
attributable cases when requested), `lag_estimates` and `lag_se`
(replicates x lags), the truth, and the settings. Use
[`summary()`](https://rdrr.io/r/base/summary.html) for bias,
standard-error calibration, coverage and power.

## Details

Each replicate keeps everything of the real data except the outcome: the
exposure histories, population, fixed-effect structure and covariates.
The baseline mean of each unit-month is the fitted mean of `fit` with
the fitted exposure effect removed, \\\mu^0_i = \hat\mu_i
e^{-\hat\eta^{exp}\_i}\\, so it carries the fitted fixed effects,
climate and trends. A known lag-response \\\beta(l)\\ is then planted,
\$\$\mu_i = \mu^0_i \exp\Big(s \sum_l \beta(l) X\_{i,t-l} +
\epsilon_i\Big),\$\$ with `effect_scale` \\s\\, optional
spatio-temporally correlated noise \\\epsilon\\
([`noise_control()`](https://tm-pham.github.io/paneldlm/reference/noise_control.md)),
and counts drawn as Poisson or, with `theta`, negative binomial. The
model of `fit` (same specification, including Conley settings) is
refitted to every replicate.

The true cumulative effect is \\s \sum_l \beta(l)\\ per unit of
exposure. With `attributable = TRUE`, the true attributable cases of a
replicate are \\\sum_i Y_i (1 - e^{-s \sum_l \beta(l) X\_{i,t-l}})\\
(counterfactual: no exposure), the quantity
[`attributable()`](https://tm-pham.github.io/paneldlm/reference/attributable.md)
estimates.

## See also

[`power_dlm()`](https://tm-pham.github.io/paneldlm/reference/power_dlm.md),
[`noise_control()`](https://tm-pham.github.io/paneldlm/reference/noise_control.md)

## Examples

``` r
d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
fit <- fit_dlm(d, outcome = "cases",
               exposure = lag_block("exceed_days", lags = 1:12, k = 6),
               id = "unit", time = "month",
               fe = c("unit", "region_year", "region_month"),
               offset = "population",
               conley = conley_control(cutoff = 200))
# Use a few hundred replicates in practice.
sim <- simulate_dlm(fit, d, n_sim = 3, seed = 1)
summary(sim)
#> <paneldlm simulation> 3 replicates (0 failed), 2,160 rows, effect scale 1, Poisson
#> 
#> Cumulative effect (log RR per unit exposure, all lags):
#>  se_type n_ok  truth mean_estimate     bias relative_bias empirical_sd mean_se
#>    bayes    3 0.0177        0.0181 0.000394        0.0223      0.00552 0.00770
#>   conley    3 0.0177        0.0181 0.000394        0.0223      0.00552 0.00657
#>  se_ratio coverage rejection_rate coverage_mc_se
#>      1.39        1          0.667          0.126
#>      1.19        1          1.000          0.126
#> 
#> Lag-specific 95% CI coverage: mean 1.000, range 1.000-1.000
```
