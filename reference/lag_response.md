# Lag-response and cumulative effects

`lag_response()` returns the lag-specific effect \\\beta(l) =
B(l,\cdot)\gamma\\ with delta-method confidence intervals.
`cumulative_effect()` returns the cumulative effect \\\sum_l \beta(l)\\
over all lags (or a subset), and the average per-lag effect, the
geometric mean \\RR^{1/n}\\ of the cumulative rate ratio over its \\n\\
lags.

## Usage

``` r
lag_response(fit, block = NULL, scale = 1, ci_level = 0.95, vcov = NULL)

cumulative_effect(
  fit,
  block = NULL,
  scale = 1,
  ci_level = 0.95,
  vcov = NULL,
  lags = NULL
)
```

## Arguments

- fit:

  A `paneldlm` fit.

- block:

  `NULL` for the exposure (all groups when fitted with `by`), or the
  name of a lagged covariate block.

- scale:

  Exposure increment the effects refer to.

- ci_level:

  Confidence level.

- vcov:

  Covariance type, see
  [`vcov.paneldlm()`](https://tm-pham.github.io/paneldlm/reference/vcov.paneldlm.md).
  Lagged covariates always use the Bayesian posterior.

- lags:

  For `cumulative_effect()`: the lags to sum over (default all).

## Value

A data frame with columns `group` (exposure group or `NA`), `lag`
(lag-response only), `beta`, `se`, `beta_lower`, `beta_upper`, `rr`,
`rr_lower`, `rr_upper`, `pct_change`, `pct_change_lower`,
`pct_change_upper`. `cumulative_effect()` adds `n_lags` and `avg_rr`,
`avg_rr_lower`, `avg_rr_upper`, `avg_pct_change`,
`avg_pct_change_lower`, `avg_pct_change_upper`.

## Details

Effects are scaled by `scale`: with an exposure in exceedance days,
`scale = 14` gives the effect of 14 more exceedance days.

## Examples

``` r
d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
fit <- fit_dlm(d, outcome = "cases",
               exposure = lag_block("exceed_days", lags = 1:12, k = 6),
               id = "unit", time = "month",
               fe = c("unit", "region_year", "region_month"),
               offset = "population",
               conley = conley_control(cutoff = 200))
# Rate ratios for 14 more exceedance days in a month
lag_response(fit, scale = 14)
#>    group lag         beta          se   beta_lower beta_upper        rr
#> 1   <NA>   1  0.047299888 0.010851352  0.026031630 0.06856815 1.0484364
#> 2   <NA>   2  0.042452150 0.009189210  0.024441629 0.06046267 1.0433661
#> 3   <NA>   3  0.037604442 0.007775057  0.022365611 0.05284327 1.0383204
#> 4   <NA>   4  0.032756777 0.006766244  0.019495182 0.04601837 1.0332992
#> 5   <NA>   5  0.027909172 0.006358782  0.015446188 0.04037216 1.0283023
#> 6   <NA>   6  0.023061662 0.006663993  0.010000477 0.03612285 1.0233296
#> 7   <NA>   7  0.018214320 0.007596533  0.003325388 0.03310325 1.0183812
#> 8   <NA>   8  0.013367219 0.008962743 -0.004199434 0.03093387 1.0134570
#> 9   <NA>   9  0.008520428 0.010596230 -0.012247801 0.02928866 1.0085568
#> 10  <NA>  10  0.003673940 0.012391771 -0.020613485 0.02796137 1.0036807
#> 11  <NA>  11 -0.001172299 0.014288413 -0.029177074 0.02683248 0.9988284
#> 12  <NA>  12 -0.006018346 0.016250797 -0.037869323 0.02583263 0.9939997
#>     rr_lower rr_upper pct_change pct_change_lower pct_change_upper
#> 1  1.0263734 1.070974  4.8436376        2.6373412         7.097361
#> 2  1.0247428 1.062328  4.3366130        2.4742774         6.232794
#> 3  1.0226176 1.054264  3.8320435        2.2617596         5.426440
#> 4  1.0196865 1.047094  3.3299187        1.9686454         4.709365
#> 5  1.0155661 1.041198  2.8302281        1.5566097         4.119819
#> 6  1.0100506 1.036783  2.3329638        1.0050648         3.678321
#> 7  1.0033309 1.033657  1.8381212        0.3330923         3.365726
#> 8  0.9958094 1.031417  1.3456960       -0.4190628         3.141730
#> 9  0.9878269 1.029722  0.8556830       -1.2173102         2.972179
#> 10 0.9795975 1.028356  0.3680698       -2.0402479         2.835595
#> 11 0.9712445 1.027196 -0.1171612       -2.8755533         2.719571
#> 12 0.9628388 1.026169 -0.6000272       -3.7161246         2.616919
cumulative_effect(fit, scale = 14)
#>   group n_lags      beta         se beta_lower beta_upper       rr rr_lower
#> 1  <NA>     12 0.2476694 0.08476552 0.08153199  0.4138067 1.281036 1.084948
#>   rr_upper pct_change pct_change_lower pct_change_upper   avg_rr avg_rr_lower
#> 1 1.512565   28.10363         8.494792         51.25648 1.020854     1.006817
#>   avg_rr_upper avg_pct_change avg_pct_change_lower avg_pct_change_upper
#> 1     1.035085       2.085357            0.6817466             3.508536
```
