# Package index

## Lag specification

- [`lag_block()`](https://tm-pham.github.io/paneldlm/reference/lag_block.md)
  : Specify a distributed-lag term
- [`lag_matrix()`](https://tm-pham.github.io/paneldlm/reference/lag_matrix.md)
  [`add_lags()`](https://tm-pham.github.io/paneldlm/reference/lag_matrix.md)
  : Lagged copies of a monthly panel variable

## Fitting

- [`fit_dlm()`](https://tm-pham.github.io/paneldlm/reference/fit_dlm.md)
  : Fit a distributed lag model to an area-level count panel
- [`conley_control()`](https://tm-pham.github.io/paneldlm/reference/conley_control.md)
  : Conley spatial HAC settings
- [`scpc_control()`](https://tm-pham.github.io/paneldlm/reference/scpc_control.md)
  : SCPC / C-SCPC settings
- [`vcov(`*`<paneldlm>`*`)`](https://tm-pham.github.io/paneldlm/reference/vcov.paneldlm.md)
  : Covariance of the lag coefficients

## Effects

- [`lag_response()`](https://tm-pham.github.io/paneldlm/reference/lag_response.md)
  [`cumulative_effect()`](https://tm-pham.github.io/paneldlm/reference/lag_response.md)
  : Lag-response and cumulative effects
- [`scpc_effect()`](https://tm-pham.github.io/paneldlm/reference/scpc_effect.md)
  : Average exposure effect with SCPC / C-SCPC intervals
- [`test_heterogeneity()`](https://tm-pham.github.io/paneldlm/reference/test_heterogeneity.md)
  : Test whether the cumulative exposure effect differs between groups
- [`plot_lag_response()`](https://tm-pham.github.io/paneldlm/reference/plot_lag_response.md)
  : Plot a lag-response curve

## Attributable cases

- [`attributable()`](https://tm-pham.github.io/paneldlm/reference/attributable.md)
  : Attributable cases and fractions

## Simulation and power

- [`simulate_dlm()`](https://tm-pham.github.io/paneldlm/reference/simulate_dlm.md)
  [`summary(`*`<paneldlm_sim>`*`)`](https://tm-pham.github.io/paneldlm/reference/simulate_dlm.md)
  : Plasmode simulation from a fitted model

- [`noise_control()`](https://tm-pham.github.io/paneldlm/reference/noise_control.md)
  :

  Correlated noise for
  [`simulate_dlm()`](https://tm-pham.github.io/paneldlm/reference/simulate_dlm.md)

- [`power_dlm()`](https://tm-pham.github.io/paneldlm/reference/power_dlm.md)
  : Power to detect an exposure effect in a panel

- [`power_screen()`](https://tm-pham.github.io/paneldlm/reference/power_screen.md)
  : Power screen for a country before collecting its surveillance data

## Example data

- [`simulate_panel()`](https://tm-pham.github.io/paneldlm/reference/simulate_panel.md)
  : Simulate a monthly area-level count panel

- [`synthetic_panel()`](https://tm-pham.github.io/paneldlm/reference/synthetic_panel.md)
  : Synthetic count panel from exposure, population and a national rate

- [`brazil_pm25_effect`](https://tm-pham.github.io/paneldlm/reference/brazil_pm25_effect.md)
  :

  Lag-response of wildfire PM_(2.5) exceedance days on TB notifications,
  Brazil
