scpc_fit_small <- local({
  cache <- list()
  function(by = NULL) {
    key <- by %||% "none"
    if (is.null(cache[[key]])) {
      cache[[key]] <<- fit_dlm(
        sim_small(), outcome = "cases",
        exposure = lag_block("exceed_days", lags = 1:12, k = 6),
        id = "unit", time = "month",
        fe = c("unit", "region_year", "region_month"),
        offset = "population", by = by,
        conley = conley_control(cutoff = 150),
        scpc = scpc_control(rho_max = 0.03, q_max = 10)
      )
    }
    cache[[key]]
  }
})

test_that("SCPC and C-SCPC match the reference implementation", {
  # Values from the TB wildfire analysis code (01_functions/scpc.R, whose
  # C-SCPC step was checked against scpcR, the R port of the Mueller-Watson
  # reference code) on the same panel and model.
  res <- scpc_fit_small()$scpc
  expect_equal(res$method, c("SCPC", "C-SCPC"))
  expect_equal(res$q, c(9L, 9L))
  expect_equal(res$estimate[1], 0.00153977912929, tolerance = 1e-8)
  expect_equal(res$se, rep(0.000271904531285724, 2), tolerance = 1e-6)
  expect_equal(res$cv, c(2.5395005682149, 2.62430001058196), tolerance = 1e-6)
  expect_equal(res$p, c(0.000676386600213019, 0.00090965464803483),
               tolerance = 1e-5)
})

test_that("the SCPC estimate is the average effect over the lags", {
  fit <- scpc_fit_small()
  ce <- cumulative_effect(fit, scale = 14)
  se <- scpc_effect(fit, scale = 14)
  expect_equal(se$avg_pct_change, rep(ce$avg_pct_change, 2))
  expect_true(all(se$avg_pct_change_lower < se$avg_pct_change &
                    se$avg_pct_change < se$avg_pct_change_upper))
  # C-SCPC never has a smaller critical value than SCPC.
  expect_gte(se$cv[se$method == "C-SCPC"], se$cv[se$method == "SCPC"])
})

test_that("a fit with `by` gives one SCPC row per group and method", {
  fit <- scpc_fit_small(by = "region")
  expect_equal(nrow(fit$scpc), 2 * nrow(fit$exposure$terms))
  expect_setequal(fit$scpc$group, fit$exposure$terms$group)
})

test_that("C-SCPC directions are normalized within locations", {
  # Each location's block of a column has weighted norm |R[l, j]| before the
  # model terms are partialled out (the order matters, see scpc_cond_V()).
  set.seed(3)
  n_loc <- 6
  loc_idx <- rep(seq_len(n_loc), each = 5)
  xb <- stats::rnorm(length(loc_idx)) * rep(c(1, 10, 100, 1, 1, 0.1), each = 5)
  w <- stats::runif(length(loc_idx), 0.5, 2)
  R <- matrix(stats::rnorm(n_loc * 3), n_loc, 3)
  V <- paneldlm:::scpc_cond_V(xb, w, loc_idx, R)
  nrm <- sqrt(rowsum(w * V^2, loc_idx))
  expect_equal(unname(nrm), abs(R), tolerance = 1e-12)
})

test_that("residualizing on all model terms uses the inverse penalized Hessian", {
  # M V = V - X Vp X'W V / scale on the full design of a direct bam() fit.
  d <- sim_small()
  blk <- lag_block("exceed_days", lags = 1:12, k = 6)
  tb <- lag_block("temp", lags = 1:6, basis = "ns", k = 3)
  d$dl <- I(lag_matrix(d, "exceed_days", 1:12, "unit", "month") %*% blk$B)
  d$lt <- I(lag_matrix(d, "temp", 1:6, "unit", "month") %*% tb$B)
  for (f in c("unit", "region_year", "region_month")) d[[f]] <- factor(d[[f]])
  m <- mgcv::bam(cases ~ 0 + dl + lt + temp + unit + region_year +
                   region_month + offset(log(population)),
                 data = d, family = poisson(), method = "fREML",
                 paraPen = list(dl = list(blk$S)))
  set.seed(4)
  V <- matrix(stats::rnorm(length(m$y) * 3), ncol = 3)
  X_raw <- matrix(as.numeric(unclass(m$model$dl)), nrow = length(m$y))
  got <- paneldlm:::residualize_all(
    m, V, X_raw, list(paneldlm:::block_penalty(m, "dl", blk)),
    fe = c("unit", "region_year", "region_month"), covariates = "temp",
    lc_terms = "lt", lc_blocks = list(tb))
  X <- stats::predict(m, type = "lpmatrix")
  w <- as.numeric(m$weights)
  ref <- V - X %*% (stats::vcov(m) / m$sig2) %*% crossprod(X, w * V)
  expect_equal(unname(got), unname(ref), tolerance = 1e-6)
})

test_that("scpc_control() validates and scpc_effect() needs SCPC results", {
  expect_error(scpc_control(rho_max = 1.5))
  expect_error(scpc_control(rho_max = numeric(0)), "rho_max")
  expect_error(scpc_control(rho_max = NA_real_), "rho_max")
  expect_error(scpc_control(q_max = integer(0)))
  expect_error(scpc_effect(fit_small()), "no SCPC results")
  expect_error(fit_dlm(sim_small(), outcome = "cases",
                       exposure = lag_block("exceed_days", lags = 1:12, k = 6),
                       id = "unit", time = "month", scpc = list()),
               "scpc_control")
})
