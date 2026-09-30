# Lag-response of the Brazil main model (Pham et al., preprint
# doi:10.64898/2026.07.01.26356762): GFED fire PM2.5 > 25 ug/m3, lags 1-24,
# P-spline k = 6, Conley 300 km. The saved lag-response is per 14 exceedance
# days; brazil_pm25_effect is per single day.
ref <- readRDS("tests/testthat/fixtures/brazil_lag_response_stageB.rds")
stopifnot(attr(ref, "scale_per") == 14, nrow(ref) == 24)
brazil_pm25_effect <- ref$beta / 14
usethis::use_data(brazil_pm25_effect, overwrite = TRUE)
