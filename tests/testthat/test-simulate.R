test_that("simulate_dlm returns replicates and the planted truth", {
  d <- sim_small()
  fit <- fit_small()
  s <- simulate_dlm(fit, d, n_sim = 3, seed = 2)
  expect_s3_class(s, "paneldlm_sim")
  expect_equal(nrow(s$results), 3)
  expect_equal(dim(s$lag_estimates), c(3, 12))
  beta_hat <- as.vector(fit$exposure$block$B %*% coef(fit))
  expect_equal(s$truth$lag, beta_hat)
  expect_equal(s$truth$cumulative, sum(beta_hat))
  expect_true(all(!is.na(s$results$se_conley)))

  s0 <- simulate_dlm(fit, d, n_sim = 2, effect_scale = 0)
  expect_equal(s0$truth$cumulative, 0)
  sm <- summary(s0)
  expect_equal(sm$cumulative$se_type, c("bayes", "conley"))
  expect_true(is.na(sm$cumulative$relative_bias[1]))
})

test_that("replicates are reproducible and differ between seeds", {
  d <- sim_small()
  a <- simulate_dlm(fit_small(), d, n_sim = 2, seed = 5)
  b <- simulate_dlm(fit_small(), d, n_sim = 2, seed = 5)
  c <- simulate_dlm(fit_small(), d, n_sim = 2, seed = 6)
  expect_equal(a$results$estimate, b$results$estimate)
  expect_false(isTRUE(all.equal(a$results$estimate, c$results$estimate)))
})

test_that("without a seed, set.seed() makes simulations reproducible", {
  d <- sim_small()
  set.seed(11)
  a <- simulate_dlm(fit_small(), d, n_sim = 2)
  set.seed(11)
  b <- simulate_dlm(fit_small(), d, n_sim = 2)
  expect_equal(a$results$estimate, b$results$estimate)

  set.seed(3)
  p1 <- simulate_panel(n_units = 20, n_months = 24)
  set.seed(3)
  p2 <- simulate_panel(n_units = 20, n_months = 24)
  expect_equal(p1, p2)
})

test_that("a supplied effect is planted and checked", {
  d <- sim_small()
  eff <- rep(0.002, 12)
  s <- simulate_dlm(fit_small(), d, n_sim = 2, effect = eff, effect_scale = 2,
                    attributable = TRUE, af_draws = 50)
  expect_equal(s$truth$cumulative, 2 * 0.024)
  expect_true(all(c("an_true", "an_estimate") %in% names(s$results)))
  expect_error(simulate_dlm(fit_small(), d, effect = rep(0, 5)),
               "one value per lag")
  expect_error(simulate_dlm(fit_small(by = "region"), d), "does not yet support")
})

test_that("correlated noise has multiplicative mean one", {
  d <- sim_small()
  used <- fit_small()$fit_info$used_rows
  f <- paneldlm:::noise_sampler(noise_control(sd = 0.3, range_km = 100, rho = 0.6),
                                d$lat[used], d$lon[used],
                                paneldlm:::month_index(d$month[used]))
  e <- replicate(20, f())
  expect_equal(mean(exp(e)), 1, tolerance = 0.02)
  expect_equal(stats::sd(e[, 1]), 0.3, tolerance = 0.1)
})

test_that("power_dlm reports power by effect scale", {
  d <- sim_small()
  # Unsorted input is run in increasing order.
  p <- power_dlm(fit_small(), d, scales = c(1, 0), n_sim = 2, per = 10)
  expect_equal(p$effect_scale, c(0, 1))
  expect_true(all(c("power_bayes", "power_conley", "true_cum_rr") %in% names(p)))
  expect_equal(p$true_cum_rr[1], 1)
  expect_true(all(c("mde_scale", "mde_status") %in% names(attributes(p))))
})

test_that("the minimum detectable effect is interpolated or flagged", {
  mde <- paneldlm:::mde_from_power
  # Between scales 0.5 (power 0.6) and 1 (power 1): 0.5 + 0.5 * 0.2 / 0.4.
  r <- mde(c(0, 0.5, 1, 2), c(0.05, 0.6, 1, 1), 0.8)
  expect_equal(r$scale, 0.75)
  expect_equal(r$status, "interpolated")
  # The smallest scale run already has enough power: only an upper bound.
  r <- mde(c(1, 2), c(0.95, 1), 0.8)
  expect_equal(r$scale, 1)
  expect_equal(r$status, "upper_bound")
  # Never reached.
  r <- mde(c(0, 1), c(0.05, 0.5), 0.8)
  expect_true(is.na(r$scale))
  expect_equal(r$status, "not_reached")
  expect_error(mde(c(1, 0), c(0.9, 0.05), 0.8))
})

test_that("coverage Monte Carlo SE uses the requested confidence level", {
  d <- sim_small()
  s <- summary(simulate_dlm(fit_small(), d, n_sim = 2, ci_level = 0.9))
  n_ok <- s$cumulative$n_ok[1]
  expect_equal(s$cumulative$coverage_mc_se[1], sqrt(0.9 * 0.1 / n_ok))
})

test_that("the Brazil reference effect is the published cumulative RR", {
  expect_length(brazil_pm25_effect, 24)
  expect_equal(exp(14 * sum(brazil_pm25_effect)), 1.986, tolerance = 1e-3)
})
