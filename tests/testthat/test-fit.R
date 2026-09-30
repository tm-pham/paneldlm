test_that("fit_dlm recovers the simulated cumulative effect", {
  d <- sim_small()
  fit <- fit_small()
  truth <- attr(d, "truth")
  true_cum <- sum(truth$log_rr[truth$group == truth$group[1]])
  cum <- cumulative_effect(fit)
  expect_true(cum$beta_lower < true_cum && true_cum < cum$beta_upper)
  expect_s3_class(fit, "paneldlm")
  expect_equal(names(coef(fit)), paste0("dl_exceed_days", 1:6))
  expect_equal(dim(vcov(fit)), c(6, 6))
  expect_equal(fit$fit_info$n_obs, sum(!is.na(
    rowSums(lag_matrix(d, "exceed_days", 1:12, "unit", "month")))))
})

test_that("lag_response has one row per lag and consistent intervals", {
  lr <- lag_response(fit_small(), scale = 10)
  expect_equal(nrow(lr), 12)
  expect_equal(lr$rr, exp(lr$beta))
  expect_true(all(lr$beta_lower <= lr$beta & lr$beta <= lr$beta_upper))
  expect_equal(attr(lr, "vcov_type"), "conley")
  expect_equal(attr(lag_response(fit_small(), vcov = "bayes"), "vcov_type"),
               "bayes")
})

test_that("cumulative effect equals the sum of the lag-specific effects", {
  fit <- fit_small()
  expect_equal(cumulative_effect(fit)$beta, sum(lag_response(fit)$beta))
  sub <- cumulative_effect(fit, lags = 1:6)
  expect_equal(sub$beta, sum(lag_response(fit)$beta[1:6]))
  expect_equal(sub$avg_rr, sub$rr^(1 / 6))
})

test_that("group-specific fits give one lag-response per group", {
  fit <- fit_small(by = "region")
  expect_equal(nrow(fit$exposure$terms), 3)
  lr <- lag_response(fit)
  expect_equal(nrow(lr), 36)
  expect_setequal(unique(lr$group), levels(sim_small()$region))
  expect_equal(dim(vcov(fit)), c(18, 18))
})

test_that("pre-built lag columns give the same fit as a raw variable", {
  d <- add_lags(sim_small(), "exceed_days", 1:12, "unit", "month", prefix = "x")
  fit_cols <- fit_dlm(
    d, outcome = "cases",
    exposure = lag_block(cols = paste0("x_lag", 1:12), k = 6,
                         name = "exceed_days"),
    id = "unit", time = "month", fe = c("unit", "region_year", "region_month"),
    offset = "population", conley = conley_control(cutoff = 150))
  expect_equal(coef(fit_cols), coef(fit_small()), tolerance = 1e-8)
  expect_equal(vcov(fit_cols), vcov(fit_small()), tolerance = 1e-8)
})

test_that("lagged covariates are fitted and reported", {
  d <- sim_small()
  fit <- fit_dlm(d, outcome = "cases",
                 exposure = lag_block("exceed_days", lags = 1:12, k = 6),
                 lagged_covariates = list(
                   lag_block("temp", lags = 1:12, basis = "ns", k = 3)),
                 id = "unit", time = "month", fe = c("unit", "region_month"),
                 offset = "population")
  expect_equal(nrow(lag_response(fit, block = "temp")), 12)
  expect_error(lag_response(fit, block = "rain"), "No lagged covariate")
  expect_error(vcov(fit, "conley"), "no 'conley' covariance")
})

test_that("negative binomial family works with Conley SEs", {
  d <- sim_small()
  fit <- fit_dlm(d, outcome = "cases",
                 exposure = lag_block("exceed_days", lags = 1:12, k = 6),
                 id = "unit", time = "month", fe = c("unit", "region_month"),
                 offset = "population", family = mgcv::nb(),
                 conley = conley_control(cutoff = 150))
  expect_true(all(is.finite(lag_response(fit)$se)))
})

test_that("input problems are reported", {
  d <- sim_small()
  blk <- lag_block("exceed_days", lags = 1:12, k = 6)
  expect_error(fit_dlm(d, "cases", "exceed_days", "unit", "month"),
               "must be a lag_block")
  expect_error(fit_dlm(d, "nope", blk, "unit", "month"), "not found")
  d$grp <- ifelse(d$region == "region_A", "a b", "a-b")
  expect_error(fit_dlm(d, "cases", blk, "unit", "month", by = "grp"),
               "not distinct after cleaning")
})
