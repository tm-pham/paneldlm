# Reference computation: refit the exposure-only model directly with bam() and
# form the sandwich from observation-level scores, without the per-location
# aggregation and chunking used in the package.
brute_force_conley <- function(fit, d, cutoff) {
  used <- fit$fit_info$used_rows
  Z <- lag_matrix(d, "exceed_days", 1:12, "unit", "month")[used, ] %*%
    fit$exposure$block$B
  full <- mgcv::bam(
    cases ~ 0 + dl + unit + region_year + region_month + offset(log(population)),
    data = transform(d[used, ], dl = I(Z)), family = poisson(),
    method = "fREML", paraPen = list(dl = list(fit$exposure$block$S)))
  s <- Z * (d$cases[used] - fitted(full)) # Poisson log-link score
  lat <- d$lat[used]
  lon <- d$lon[used]
  meat <- matrix(0, ncol(s), ncol(s))
  for (i in seq_along(used)) {
    near <- paneldlm:::haversine_km(lat[i], lon[i], lat, lon)[1, ] <= cutoff
    meat <- meat + tcrossprod(s[i, ], colSums(s[near, , drop = FALSE]))
  }
  bread <- vcov(full)[1:6, 1:6]
  V <- bread %*% meat %*% bread
  V <- (V + t(V)) / 2
  # A uniform kernel does not guarantee a PSD meat; clamp as the package does.
  e <- eigen(V, symmetric = TRUE)
  e$vectors %*% diag(pmax(e$values, 0)) %*% t(e$vectors)
}

test_that("Conley sandwich matches a brute-force observation-level sum", {
  d <- sim_small()
  fit <- fit_small()
  expect_equal(unname(vcov(fit)), unname(brute_force_conley(fit, d, 150)),
               tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("a tiny cutoff reduces to clustering by location", {
  d <- sim_small()
  fit <- fit_dlm(d, outcome = "cases",
                 exposure = lag_block("exceed_days", lags = 1:12, k = 6),
                 id = "unit", time = "month",
                 fe = c("unit", "region_year", "region_month"),
                 offset = "population", conley = conley_control(cutoff = 1e-6))
  expect_equal(unname(vcov(fit)), unname(brute_force_conley(fit, d, 1e-6)),
               tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(attr(vcov(fit), "n_locations"), length(unique(d$unit)))
})
