test_that("lag_block validates its inputs", {
  expect_error(lag_block(), "exactly one")
  expect_error(lag_block("x", cols = c("a", "b")), "exactly one")
  expect_error(lag_block("x"), "`lags` is required")
  expect_error(lag_block("x", lags = 1:5, k = 5), "smaller than the number")
  expect_error(lag_block(cols = c("a", "b", "c"), lags = 1:2), "one entry per")
  expect_error(lag_block("x", lags = c(2, 1, 3), k = 2), "strictly increasing")
  expect_error(lag_block("x", lags = 1:12, k = 3), "k >= 4")
})

test_that("bases have the requested dimensions", {
  ps <- lag_block("x", lags = 1:24, k = 6)
  expect_equal(dim(ps$B), c(24, 6))
  expect_equal(dim(ps$S), c(6, 6))
  ns <- lag_block("x", lags = 1:24, basis = "ns", k = 3)
  expect_equal(dim(ns$B), c(24, 3))
  expect_null(ns$S)
})

test_that("a natural-spline basis leaves the first lag free", {
  # Without an intercept every ns() column is zero at the first lag, which
  # forces beta(first lag) = 0.
  ns <- lag_block("x", lags = 1:12, basis = "ns", k = 3)
  expect_gt(max(abs(ns$B[1, ])), 0.1)
  # The basis spans constant and linear lag-responses.
  for (target in list(rep(1, 12), 1:12)) {
    resid <- stats::lm.fit(ns$B, target)$residuals
    expect_lt(max(abs(resid)), 1e-10)
  }
})

test_that("a P-spline basis reproduces any constant lag-response", {
  # Rows of a B-spline basis sum to one, so gamma = c * 1 gives beta(l) = c.
  ps <- lag_block("x", lags = 3:18, k = 7)
  expect_equal(rowSums(ps$B), rep(1, 16), tolerance = 1e-12)
})

test_that("names are cleaned for use in model terms", {
  expect_equal(lag_block("PM2.5 days", lags = 1:6, k = 4)$name, "pm2_5_days")
  expect_equal(paneldlm:::clean_label("Mata Atlântica + Pampa"),
               "mata_atlantica_pampa")
})
