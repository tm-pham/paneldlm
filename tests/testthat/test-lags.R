months <- seq(as.Date("2020-01-01"), by = "month", length.out = 5)
d <- data.frame(id = rep(c("a", "b"), each = 5), month = rep(months, 2),
                x = c(1:5, 11:15))

test_that("lag_matrix returns the value k months earlier within a unit", {
  m <- lag_matrix(d, "x", lags = c(0, 1, 2), id = "id", time = "month")
  expect_equal(colnames(m), c("x_lag0", "x_lag1", "x_lag2"))
  expect_equal(m[, 1], d$x)
  expect_equal(m[, 2], c(NA, 1:4, NA, 11:14))
  expect_equal(m[, 3], c(NA, NA, 1:3, NA, NA, 11:13))
})

test_that("negative lags are leads", {
  m <- lag_matrix(d, "x", lags = -1, id = "id", time = "month")
  expect_equal(colnames(m), "x_lead1")
  expect_equal(m[, 1], c(2:5, NA, 12:15, NA))
})

test_that("row order does not matter", {
  shuffled <- d[c(7, 2, 10, 1, 5, 3, 9, 4, 8, 6), ]
  m1 <- lag_matrix(d, "x", 1:2, "id", "month")
  m2 <- lag_matrix(shuffled, "x", 1:2, "id", "month")
  expect_equal(m2, m1[c(7, 2, 10, 1, 5, 3, 9, 4, 8, 6), ])
})

test_that("a missing month gives NA rather than the previous row", {
  gap <- d[-3, ] # unit a has no March
  m <- lag_matrix(gap, "x", 1, "id", "month")
  # April of unit a: its lag-1 month (March) is missing.
  expect_true(is.na(m[gap$id == "a" & gap$month == months[4], 1]))
  expect_equal(unname(m[gap$id == "a" & gap$month == months[5], 1]), 4)
})

test_that("integer month counters work and duplicates are rejected", {
  d2 <- transform(d, t = rep(1:5, 2))
  expect_equal(lag_matrix(d2, "x", 1, "id", "t"),
               lag_matrix(d, "x", 1, "id", "month"))
  expect_error(lag_matrix(rbind(d, d[1, ]), "x", 1, "id", "month"),
               "at most one row per month")
})

test_that("add_lags appends named columns", {
  out <- add_lags(d, "x", 1:2, "id", "month", prefix = "exp")
  expect_true(all(c("exp_lag1", "exp_lag2") %in% names(out)))
  expect_equal(out$exp_lag1, lag_matrix(d, "x", 1, "id", "month")[, 1])
})
