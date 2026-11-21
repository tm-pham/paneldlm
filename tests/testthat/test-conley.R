# Reference computation, independent of the package code: refit the model
# directly with bam() and form the exposure block of the full sandwich
# H^-1 M H^-1 from observation-level influence functions
# psi_i = Vp[gamma, ] x_i (y_i - mu_i) over *all* model columns (Poisson
# log link), without the partialling out, per-location aggregation and
# chunking used in the package.
brute_force_conley <- function(d, used, exposure, cutoff, temp_block = NULL) {
  dd <- d[used, ]
  dd$dl <- I(lag_matrix(d, "exceed_days", exposure$lags, "unit", "month")[used, ] %*%
               exposure$B)
  pen <- list()
  if (exposure$basis == "ps") pen$dl <- list(exposure$S)
  rhs <- "0 + dl + temp + unit + region_year + region_month"
  if (!is.null(temp_block)) {
    dd$lt <- I(lag_matrix(d, "temp", temp_block$lags, "unit", "month")[used, ] %*%
                 temp_block$B)
    if (temp_block$basis == "ps") pen$lt <- list(temp_block$S)
    rhs <- paste(rhs, "+ lt")
  }
  for (f in c("unit", "region_year", "region_month")) dd[[f]] <- factor(dd[[f]])
  full <- mgcv::bam(stats::as.formula(paste("cases ~", rhs,
                                            "+ offset(log(population))")),
                    data = dd, family = poisson(), method = "fREML",
                    paraPen = if (length(pen) > 0) pen else NULL)
  X <- predict(full, type = "lpmatrix")
  g <- grep("^dl", colnames(X))
  psi <- (X * (dd$cases - fitted(full))) %*% vcov(full)[, g]
  meat <- matrix(0, ncol(psi), ncol(psi))
  for (i in seq_len(nrow(dd))) {
    near <- paneldlm:::haversine_km(dd$lat[i], dd$lon[i], dd$lat, dd$lon)[1, ] <=
      cutoff
    meat <- meat + tcrossprod(psi[i, ], colSums(psi[near, , drop = FALSE]))
  }
  V <- (meat + t(meat)) / 2
  # A uniform kernel does not guarantee a PSD meat; clamp as the package does.
  e <- eigen(V, symmetric = TRUE)
  e$vectors %*% diag(pmax(e$values, 0)) %*% t(e$vectors)
}

# Covariances here are ~1e-7, below testthat's tolerance, where expect_equal()
# would switch to an absolute comparison; compare on a relative scale instead.
expect_same_vcov <- function(object, expected, tolerance = 1e-6) {
  s <- max(abs(expected))
  expect_equal(unname(as.matrix(object)) / s, unname(as.matrix(expected)) / s,
               tolerance = tolerance, ignore_attr = TRUE)
}

fit_conley <- function(d, exposure, cutoff, temp_block = NULL,
                       family = poisson()) {
  fit_dlm(d, outcome = "cases", exposure = exposure, family = family,
          lagged_covariates = if (is.null(temp_block)) list() else
            list(lag_block("temp", lags = temp_block$lags,
                           basis = temp_block$basis, k = temp_block$k,
                           name = "lt")),
          covariates = "temp", id = "unit", time = "month",
          fe = c("unit", "region_year", "region_month"),
          offset = "population", conley = conley_control(cutoff = cutoff))
}

test_that("Conley SEs equal the exposure block of the full sandwich", {
  d <- sim_small()
  exposure <- lag_block("exceed_days", lags = 1:12, k = 6)
  temp_block <- lag_block("temp", lags = 1:12, k = 5)  # penalized confounder
  fit <- fit_conley(d, exposure, 150, temp_block)
  ref <- brute_force_conley(d, fit$fit_info$used_rows, exposure, 150, temp_block)
  expect_same_vcov(vcov(fit), ref, tolerance = 1e-6)
})

test_that("a tiny cutoff reduces to clustering by location", {
  d <- sim_small()
  exposure <- lag_block("exceed_days", lags = 1:12, k = 6)
  fit <- fit_conley(d, exposure, 1e-6)
  ref <- brute_force_conley(d, fit$fit_info$used_rows, exposure, 1e-6)
  expect_same_vcov(vcov(fit), ref, tolerance = 1e-6)
  expect_equal(attr(vcov(fit), "n_locations"), length(unique(d$unit)))
})

# Unpenalized fit at a tiny cutoff: Conley = clustering by unit, so the
# result must equal sandwich::vcovCL() on the equivalent glm.
expect_matches_vcovcl <- function(d, family) {
  exposure <- lag_block("exceed_days", lags = 1:12, basis = "ns", k = 4)
  fit <- fit_conley(d, exposure, 1e-6, family = family)
  used <- fit$fit_info$used_rows
  dd <- d[used, ]
  dd$Z <- I(lag_matrix(d, "exceed_days", 1:12, "unit", "month")[used, ] %*%
              exposure$B)
  g <- glm(cases ~ 0 + Z + temp + factor(unit) + factor(region_year) +
             factor(region_month) + offset(log(population)),
           data = dd, family = family)
  V_cl <- sandwich::vcovCL(g, cluster = ~unit, type = "HC0",
                           cadjust = FALSE)[1:4, 1:4]
  expect_same_vcov(vcov(fit), V_cl, tolerance = 1e-5)
}

test_that("unpenalized fit with a tiny cutoff matches sandwich::vcovCL", {
  skip_if_not_installed("sandwich")
  expect_matches_vcovcl(sim_small(), poisson())
})

test_that("Conley SEs do not scale with the dispersion of quasi families", {
  # Vp includes the estimated dispersion; the bread must not.
  skip_if_not_installed("sandwich")
  d <- sim_small()
  set.seed(2)
  d$cases <- stats::rnbinom(nrow(d), mu = pmax(d$cases, 0.1), size = 3)
  expect_matches_vcovcl(d, quasipoisson())
})
