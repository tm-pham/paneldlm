# Synthetic count panel from exposure, population and a national rate

Builds a unit-month panel for a country before its surveillance data are
available, for power screening
([`power_screen()`](https://tm-pham.github.io/paneldlm/reference/power_screen.md)).
Expected counts are \$\$\mu\_{it} = \frac{\text{rate}}{10^5 \cdot 12}\\
P\_{it}\\ e^{u_i}\$\$ with unit effects \\u_i \sim N(-\sigma^2/2,
\sigma^2)\\ (so the national rate is preserved on average) and counts
are drawn as negative binomial with size `theta` and optional correlated
noise. There is no exposure effect;
[`power_screen()`](https://tm-pham.github.io/paneldlm/reference/power_screen.md)
plants one.

## Usage

``` r
synthetic_panel(
  units,
  population,
  exposure,
  rate_per_100k,
  unit_sd = 0.5,
  theta = 6,
  noise = noise_control(0.1, 150, 0.5),
  seed = NULL
)
```

## Arguments

- units:

  Data frame with one row per unit: `id`, `admin1` (fixed-effect
  grouping, e.g. state), `lat`, `lon`.

- population:

  Data frame with `id` and `population`, and optionally `year`
  (otherwise constant over time).

- exposure:

  Data frame with `id`, `month` (Date, 1st of month) and `days` (monthly
  exposure, e.g. days above 25 µg/m³).

- rate_per_100k:

  National notification rate per 100,000 per year.

- unit_sd:

  SD of log unit-level rates.

- theta:

  Negative binomial size; `Inf` for Poisson.

- noise:

  `NULL` or a
  [`noise_control()`](https://tm-pham.github.io/paneldlm/reference/noise_control.md).

- seed:

  Random seed, or `NULL` (default) to use the current RNG state.

## Value

A data frame with `id`, `admin1`, `month`, `year`, `lat`, `lon`,
`population`, `days`, `admin1_year`, `admin1_month`, `cases`; the
expected counts are in attribute `"mu"`.

## Details

Default heterogeneity and overdispersion are calibrated on Brazilian TB
notifications, 2003-2023: the within-state SD of log municipal rates is
about 0.5, and the negative binomial size at municipality-month level
about 6.

## Examples

``` r
d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
units <- unique(data.frame(id = d$unit, admin1 = d$region,
                           lat = d$lat, lon = d$lon))
population <- unique(data.frame(id = d$unit, population = d$population))
exposure <- data.frame(id = d$unit, month = d$month, days = d$exceed_days)
p <- synthetic_panel(units, population, exposure, rate_per_100k = 50,
                     seed = 1)
head(p)
#>     id      month days   admin1      lat       lon year population
#> 1 u001 2010-01-01    0 region_A -8.45995 -63.71568 2010       8370
#> 2 u001 2010-02-01    0 region_A -8.45995 -63.71568 2010       8370
#> 3 u001 2010-03-01    0 region_A -8.45995 -63.71568 2010       8370
#> 4 u001 2010-04-01    0 region_A -8.45995 -63.71568 2010       8370
#> 5 u001 2010-05-01    2 region_A -8.45995 -63.71568 2010       8370
#> 6 u001 2010-06-01    0 region_A -8.45995 -63.71568 2010       8370
#>     admin1_year admin1_month cases
#> 1 region_A_2010  region_A_01     0
#> 2 region_A_2010  region_A_02     0
#> 3 region_A_2010  region_A_03     0
#> 4 region_A_2010  region_A_04     0
#> 5 region_A_2010  region_A_05     0
#> 6 region_A_2010  region_A_06     0
```
