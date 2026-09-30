screen_inputs <- function() {
  d <- sim_small()
  units <- unique(data.frame(id = d$unit, admin1 = d$region, lat = d$lat, lon = d$lon))
  pop <- unique(data.frame(id = d$unit, population = d$population))
  expo <- data.frame(id = d$unit, month = d$month, days = d$exceed_days)
  list(units = units, pop = pop, expo = expo)
}

test_that("synthetic_panel reproduces the national rate and has the FE columns", {
  x <- screen_inputs()
  p <- synthetic_panel(x$units, x$pop, x$expo, rate_per_100k = 50, unit_sd = 0.3,
                       theta = Inf, noise = NULL, seed = 3)
  expect_true(all(c("id", "admin1_year", "admin1_month", "cases", "days") %in% names(p)))
  expect_equal(nrow(p), nrow(x$expo))
  rate <- 1e5 * 12 * sum(attr(p, "mu")) / sum(p$population)
  expect_equal(rate, 50, tolerance = 0.15)
  expect_equal(sum(p$cases), sum(attr(p, "mu")), tolerance = 0.05)
})

test_that("population can vary by year", {
  x <- screen_inputs()
  pop_y <- merge(x$pop, data.frame(year = 2010:2015))
  pop_y$population <- pop_y$population * (1 + 0.1 * (pop_y$year - 2010))
  p <- synthetic_panel(x$units, pop_y, x$expo, 50, noise = NULL)
  expect_equal(nrow(p), nrow(x$expo))
  expect_gt(mean(p$population[p$year == 2015]), mean(p$population[p$year == 2010]))
})

test_that("power_screen returns power by scale and the exposure summary", {
  x <- screen_inputs()
  ps <- power_screen(x$units, x$pop, x$expo, rate_per_100k = 60, lags = 1:12,
                     effect = rep(0.004, 12), scales = c(0, 1), n_sim = 2,
                     noise = NULL, conley_km = 150)
  expect_equal(ps$power$effect_scale, c(0, 1))
  expect_true(ps$exposure$pct_unit_months_exposed > 0)
  expect_error(power_screen(x$units, x$pop, x$expo, 60, lags = 1:12), "one value per lag")
})

test_that("a country without exposure returns no power table", {
  x <- screen_inputs()
  x$expo$days <- 0
  ps <- power_screen(x$units, x$pop, x$expo, 60, lags = 1:12,
                     effect = rep(0.004, 12), n_sim = 2, noise = NULL)
  expect_null(ps$power)
  expect_equal(ps$exposure$pct_unit_months_exposed, 0)
})
