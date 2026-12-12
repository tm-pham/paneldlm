# Conley spatial HAC settings

Pass the result to `fit_dlm(conley = )` to compute Conley (1999) spatial
HAC standard errors for the exposure lag coefficients.

## Usage

``` r
conley_control(cutoff, lat = "lat", lon = "lon", chunk_size = 1000)
```

## Arguments

- cutoff:

  Distance cutoff in km.

- lat, lon:

  Names of the latitude and longitude columns (decimal degrees,
  typically the unit centroid).

- chunk_size:

  Locations per block when applying the kernel; lower it to reduce
  memory.

## Value

A list of class `paneldlm_conley`.

## Details

The estimator is a sandwich \\V = A M A\\ restricted to the exposure
coefficients \\\gamma\\:

- bread \\A\\: the exposure block of the inverse penalized Hessian
  \\H^{-1} = (X^\top W X + S\_\lambda)^{-1}\\, taken from the Bayesian
  posterior covariance `Vp` of the `bam()` fit divided by the scale
  parameter (1 for Poisson and negative binomial families, the estimated
  dispersion for quasi families). For a penalized fit it is well
  conditioned, whereas the unpenalized inverse Hessian is close to
  singular (Marra and Wood 2012).

- meat \\M = \sum\_{a,b} K(d\_{ab}) s_a s_b^\top\\: GLM scores \\s_i =
  \tilde z_i\\(y_i - \mu_i)\\\mu'(\eta_i) / V(\mu_i)\\ summed within
  each location first, with a uniform kernel \\K = 1\\d\_{ab} \le
  \mathrm{cutoff}\\\\ on haversine distance. For a Poisson log-link
  model the score is \\\tilde z_i (y_i - \mu_i)\\.

Here \\\tilde z_i\\ is the exposure design row after partialling out all
other model terms (fixed effects, covariates and lagged covariates) by
weighted least squares with the fit's working weights, using the fitted
smoothing parameters for penalized lagged covariates. With this, \\A M
A\\ is exactly the exposure block of the full sandwich \\H^{-1}
M\_{full} H^{-1}\\ of the penalized fit (Frisch-Waugh). Using the raw
exposure columns instead would include variation that the fixed effects
absorb, such as seasonal exposure patterns.

Summing scores within a location before applying the kernel lets every
month of a unit correlate with every month of each unit within the
cutoff, and reduces the cost from \\O(N^2)\\ to \\O(M^2)\\ for \\M\\
locations. Negative eigenvalues of the result are set to zero.

## References

Conley TG (1999). GMM estimation with cross sectional dependence.
*Journal of Econometrics* 92(1):1-45.

Marra G, Wood SN (2012). Coverage properties of confidence intervals for
generalized additive model components. *Scandinavian Journal of
Statistics* 39(1):53-74.

## Examples

``` r
# Count pairs of locations within 200 km as correlated; pass the result to
# fit_dlm(conley = ...).
conley_control(cutoff = 200)
#> $cutoff
#> [1] 200
#> 
#> $lat
#> [1] "lat"
#> 
#> $lon
#> [1] "lon"
#> 
#> $chunk_size
#> [1] 1000
#> 
#> attr(,"class")
#> [1] "paneldlm_conley"
```
