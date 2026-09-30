# The saved Brazil main-model lag-response (PM2.5 > 25 ug/m3, lags 1-24,
# P-spline k = 6, Conley 300 km) stores its basis, coefficients and Conley
# covariance. The package must rebuild the same basis and, from the same
# coefficients and covariance, the same lag-response and cumulative effect.
ref <- readRDS(test_path("fixtures", "brazil_lag_response_stageB.rds"))

test_that("the P-spline lag basis matches the Brazil fit", {
  blk <- lag_block(cols = paste0("pm25_lag", 1:24), k = 6, name = "mat")
  expect_equal(unname(blk$B), unname(attr(ref, "lag_basis")), tolerance = 1e-12)
})

test_that("lag-response and cumulative effect match the Brazil results", {
  blk <- lag_block(cols = paste0("pm25_lag", 1:24), k = 6, name = "mat")
  gamma <- attr(ref, "gamma")
  V <- attr(ref, "V_gamma")
  dimnames(V) <- list(names(gamma), names(gamma))
  fake <- structure(list(
    coefficients = gamma,
    vcov = list(conley = V, bayes = V),
    exposure = list(block = blk, terms = data.frame(
      group = NA_character_, term = "dl_mat",
      coef_names = I(list(names(gamma))))),
    lagged_covariates = list(blocks = list(), terms = data.frame())
  ), class = "paneldlm")

  lr <- lag_response(fake, scale = 14)
  cols <- c("beta", "se", "rr", "rr_lower", "rr_upper", "pct_change")
  # The saved table is per 14 days; its beta/se columns are scaled likewise.
  expect_equal(lr[, cols], ref[, cols], tolerance = 1e-10, ignore_attr = TRUE)

  cum <- cumulative_effect(fake, scale = 14)
  ref_cum <- attr(ref, "cumulative")
  expect_equal(cum$rr, ref_cum$rr, tolerance = 1e-10)
  expect_equal(cum$rr_lower, ref_cum$rr_lower, tolerance = 1e-10)
  expect_equal(cum$rr_upper, ref_cum$rr_upper, tolerance = 1e-10)
})
