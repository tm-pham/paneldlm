test_that("point estimate matches the plug-in formula", {
  d <- sim_small()
  fit <- fit_small()
  a <- attributable(fit, d, n_draws = 200)

  X <- lag_matrix(d, "exceed_days", 1:12, "unit", "month")
  eta <- as.vector(X %*% (fit$exposure$block$B %*% coef(fit)))
  ok <- !is.na(eta)
  an <- sum((1 - exp(-eta[ok])) * d$cases[ok])
  expect_equal(a$attributable_cases, an)
  expect_equal(a$af_pct, 100 * an / sum(d$cases[ok]))
  expect_equal(a$n_obs, sum(ok))
  # By default only the rows used in the fit are selected.
  expect_equal(a$n_obs_dropped, 0)
})

test_that("by default the rows match those used in the fit", {
  d <- sim_small()
  # Temperature lags reach further back than exposure lags, so the fit drops
  # months 13-24 although their exposure lags are complete.
  fit <- fit_dlm(d, outcome = "cases",
                 exposure = lag_block("exceed_days", lags = 1:12, k = 6),
                 lagged_covariates = list(lag_block("temp", lags = 1:24,
                                                    basis = "ns", k = 3)),
                 id = "unit", time = "month",
                 fe = c("unit", "region_year", "region_month"),
                 offset = "population")
  a <- attributable(fit, d, n_draws = 50)
  expect_equal(a$n_obs, fit$fit_info$n_obs)
  expect_equal(a$cases_observed, sum(d$cases[fit$fit_info$used_rows]))
  # Explicit rows still override the default.
  all_rows <- attributable(fit, d, n_draws = 50, rows = seq_len(nrow(d)))
  expect_gt(all_rows$n_obs, a$n_obs)
})

test_that("data missing some fitted unit-months give a warning", {
  d <- sim_small()
  fit <- fit_small()
  used <- fit$fit_info$used_rows[1]
  expect_warning(attributable(fit, d[-used, ], n_draws = 20),
                 "unit-months used in the fit")
})

test_that("a larger panel is restricted to the fitted units and complete rows", {
  # As when the fit used a cleaned panel (some units dropped) but the
  # attributable fractions are computed on the panel before cleaning.
  d <- sim_small()
  d$cov <- stats::rnorm(nrow(d))
  d$cov[c(500, 1500, 2500)] <- NA
  dropped <- c("u001", "u002")
  d_fit <- d[!d$unit %in% dropped, ]
  fit <- fit_dlm(d_fit, outcome = "cases",
                 exposure = lag_block("exceed_days", lags = 1:12, k = 6),
                 covariates = "cov", id = "unit", time = "month",
                 fe = c("unit", "region_year", "region_month"),
                 offset = "population")
  ref <- attributable(fit, d_fit, n_draws = 50, seed = 1)
  a <- attributable(fit, d, n_draws = 50, seed = 1)
  expect_equal(a$n_obs, fit$fit_info$n_obs)
  expect_equal(a$cases_observed, ref$cases_observed)
  expect_equal(a$attributable_cases, ref$attributable_cases)
  expect_equal(a$af_pct_lower, ref$af_pct_lower)
  # The rows the fit dropped for a missing covariate stay out even when the
  # covariate is not in the data.
  d$cov <- NULL
  a2 <- attributable(fit, d, n_draws = 50, seed = 1)
  expect_equal(a2$n_obs, fit$fit_info$n_obs)
  expect_equal(a2$attributable_cases, ref$attributable_cases)

  # Fits without recorded unit-months fall back to complete model inputs,
  # and need those inputs in the data.
  old_fit <- fit
  old_fit$fit_info$used_month <- NULL
  expect_error(suppressWarnings(attributable(old_fit, d, n_draws = 20)),
               "cov")
})

test_that("denominators nest: AF <= AFE (unit ever) <= AFE", {
  d <- sim_small()
  # Make exposure rarer so the three denominators differ.
  d$exceed_days[d$exceed_days < 4] <- 0
  fit <- fit_dlm(d, outcome = "cases",
                 exposure = lag_block("exceed_days", lags = 1:12, k = 6),
                 id = "unit", time = "month", fe = c("unit", "region_month"),
                 offset = "population")
  a <- attributable(fit, d, n_draws = 200)
  expect_true(a$cases_exposed <= a$cases_exposed_unit_ever)
  expect_true(a$cases_exposed_unit_ever <= a$cases_observed)
  expect_true(a$af_pct <= a$afe_unit_ever_pct && a$afe_unit_ever_pct <= a$afe_pct)
})

test_that("reporting groups add up to the overall total", {
  d <- sim_small()
  fit <- fit_small()
  overall <- attributable(fit, d, n_draws = 100)
  by_year <- attributable(fit, d, by = "year", n_draws = 100)
  expect_equal(sum(by_year$attributable_cases), overall$attributable_cases)
  expect_equal(sum(by_year$cases_observed), overall$cases_observed)
  # Only years in the fit: the first year has no complete exposure history.
  expect_equal(by_year$year, sort(unique(d$year[fit$fit_info$used_rows])))
  two_way <- attributable(fit, d, by = c("region", "year"), n_draws = 50)
  expect_equal(sum(two_way$attributable_cases), overall$attributable_cases)
})

test_that("counterfactual equal to the observed exposure attributes nothing", {
  d <- sim_small()
  a <- attributable(fit_small(), d, counterfactual = 1e6, n_draws = 50)
  expect_equal(a$attributable_cases, 0)
  expect_equal(a$cases_exposed, 0)
  expect_true(is.na(a$afe_pct))
})

test_that("draws are reproducible with a seed and intervals are ordered", {
  d <- sim_small()
  a1 <- attributable(fit_small(), d, n_draws = 300, seed = 1, ci_level_inner = 0.8)
  a2 <- attributable(fit_small(), d, n_draws = 300, seed = 1, ci_level_inner = 0.8)
  expect_equal(a1, a2)
  expect_true(a1$afe_pct_lower < a1$afe_pct_lower_inner)
  expect_true(a1$afe_pct_upper_inner < a1$afe_pct_upper)
})

test_that("group-specific fits use each row's own coefficients", {
  d <- sim_small()
  fit <- fit_small(by = "region")
  a <- attributable(fit, d, by = "region", n_draws = 100)
  X <- lag_matrix(d, "exceed_days", 1:12, "unit", "month")
  terms <- fit$exposure$terms
  for (j in seq_len(nrow(terms))) {
    rows <- d$region == terms$group[j]
    g <- coef(fit)[terms$coef_names[[j]]]
    eta <- as.vector(X[rows, ] %*% (fit$exposure$block$B %*% g))
    ok <- !is.na(eta)
    expect_equal(a$attributable_cases[a$region == terms$group[j]],
                 sum((1 - exp(-eta[ok])) * d$cases[rows][ok]))
  }
})
