# SCPC / C-SCPC settings

Pass the result to `fit_dlm(scpc = )` to add spatial-correlation-robust
confidence intervals for the average exposure effect over the lags by
the SCPC and C-SCPC methods of Mueller and Watson (2022, 2023). Unlike
Conley standard errors, these need no distance cutoff: the critical
value keeps the size of the test at most \\\alpha\\ for any exponential
spatial correlation \\\exp(-c\\d)\\ whose average pairwise correlation
across locations is at most `rho_max`. C-SCPC also conditions on the
spatial pattern of the exposure, which matters when the identifying
variation is concentrated in a few locations.

## Usage

``` r
scpc_control(
  rho_max = 0.03,
  q_max = 60,
  conditional = TRUE,
  ci_level = 0.95,
  lat = "lat",
  lon = "lon"
)
```

## Arguments

- rho_max:

  Largest average pairwise correlation to guard against; a vector gives
  one set of intervals per value.

- q_max:

  Largest number of principal components considered (capped at the
  number of locations minus one).

- conditional:

  Also compute C-SCPC.

- ci_level:

  Confidence level.

- lat, lon:

  Names of the latitude and longitude columns.

## Value

A list of class `paneldlm_scpc`.

## Details

The contrast is \\\theta = c^\top\gamma\\ with \\c = \bar B =
L^{-1}\sum_l B(l, \cdot)\\, the average log rate ratio per lag and unit
of exposure (one row per exposure group with `by`). Its influence per
location is \\\phi_m = \sum\_{i \in m} c^\top A \tilde z_i\\ s_i\\, with
\\A\\ the Conley bread, \\\tilde z_i\\ the exposure design row with the
other model terms partialled out and \\s_i\\ the GLM score factor (see
[`conley_control()`](https://tm-pham.github.io/paneldlm/reference/conley_control.md)),
so that \\\hat\theta - \theta \approx \sum_m \phi_m\\. SCPC uses the top
`q` principal components of the demeaned correlation matrix at the
largest allowed correlation; `q` is chosen to minimize the expected
interval length under independence. For C-SCPC the worst-case error
directions are scaled by the regressor, normalized within each location
*before* all model terms are partialled out (as in the reference
implementation of Mueller and Watson), and the critical value is the
larger of the SCPC and the conditional one.

The adaptation to a penalized Poisson model through influence values,
with the working weights in the conditional step, is an extension of the
published linear-regression method.

## References

Mueller UK, Watson MW (2022). Spatial correlation robust inference.
*Econometrica* 90(6):2901-2935.
[doi:10.3982/ECTA19465](https://doi.org/10.3982/ECTA19465)

Mueller UK, Watson MW (2023). Spatial correlation robust inference in
linear regression and panel models. *Journal of Business & Economic
Statistics* 41(4):1050-1064.
[doi:10.1080/07350015.2022.2127737](https://doi.org/10.1080/07350015.2022.2127737)

## Examples

``` r
scpc_control(rho_max = c(0.03, 0.01))
#> $rho_max
#> [1] 0.03 0.01
#> 
#> $q_max
#> [1] 60
#> 
#> $conditional
#> [1] TRUE
#> 
#> $ci_level
#> [1] 0.95
#> 
#> $lat
#> [1] "lat"
#> 
#> $lon
#> [1] "lon"
#> 
#> attr(,"class")
#> [1] "paneldlm_scpc"
```
