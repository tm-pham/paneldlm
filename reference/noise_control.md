# Correlated noise for [`simulate_dlm()`](https://tm-pham.github.io/paneldlm/reference/simulate_dlm.md)

Extra variation on the log scale shared by nearby units and consecutive
months: for each month a Gaussian random field over the unit locations
with exponential correlation \\e^{-d/\mathrm{range}}\\, evolving as an
AR(1) process over months with autocorrelation `rho`. It is centred so
that it does not change the mean rate. Residual dependence of this kind
is what Conley standard errors are meant to handle.

## Usage

``` r
noise_control(sd = 0.2, range_km = 100, rho = 0.5, lat = "lat", lon = "lon")
```

## Arguments

- sd:

  Standard deviation of the log-scale noise.

- range_km:

  Correlation range in km.

- rho:

  Month-to-month autocorrelation.

- lat, lon:

  Coordinate columns of the data.

## Value

A list of class `paneldlm_noise`.

## Examples

``` r
# Pass the result to simulate_dlm(noise = ...).
noise_control(sd = 0.15, range_km = 200, rho = 0.5)
#> $sd
#> [1] 0.15
#> 
#> $range_km
#> [1] 200
#> 
#> $rho
#> [1] 0.5
#> 
#> $lat
#> [1] "lat"
#> 
#> $lon
#> [1] "lon"
#> 
#> attr(,"class")
#> [1] "paneldlm_noise"
```
