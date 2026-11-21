#' Plasmode simulation from a fitted model
#'
#' Simulates new outcomes on the real panel of a fit and refits the same
#' model to each, to check bias, standard errors, confidence-interval coverage
#' and power under a known exposure effect.
#'
#' Each replicate keeps everything of the real data except the outcome: the
#' exposure histories, population, fixed-effect structure and covariates. The
#' baseline mean of each unit-month is the fitted mean of `fit` with the
#' fitted exposure effect removed, \eqn{\mu^0_i = \hat\mu_i
#' e^{-\hat\eta^{exp}_i}}, so it carries the fitted fixed effects, climate and
#' trends. A known lag-response \eqn{\beta(l)} is then planted,
#' \deqn{\mu_i = \mu^0_i \exp\Big(s \sum_l \beta(l) X_{i,t-l} + \epsilon_i\Big),}
#' with `effect_scale` \eqn{s}, optional spatio-temporally correlated noise
#' \eqn{\epsilon} ([noise_control()]), and counts drawn as Poisson or, with
#' `theta`, negative binomial. The model of `fit` (same specification,
#' including Conley settings) is refitted to every replicate.
#'
#' The true cumulative effect is \eqn{s \sum_l \beta(l)} per unit of
#' exposure. With `attributable = TRUE`, the true attributable cases of a
#' replicate are \eqn{\sum_i Y_i (1 - e^{-s \sum_l \beta(l) X_{i,t-l}})}
#' (counterfactual: no exposure), the quantity [attributable()] estimates.
#'
#' @param fit A `paneldlm` fit without `by`, fitted by paneldlm >= 0.1.0 (it
#'   must store its fitted means).
#' @param data The data `fit` was fitted on.
#' @param n_sim Number of replicates.
#' @param effect True lag-response: log rate ratio per unit of exposure at
#'   each lag of the exposure block. Default: the lag-response estimated by
#'   `fit`. Use an effect estimated elsewhere (e.g.
#'   [brazil_pm25_effect]) to ask what this panel could detect.
#' @param effect_scale Multiplier \eqn{s} for `effect` (0 = no effect, for
#'   type I error).
#' @param theta Negative binomial size parameter for the simulated counts
#'   (variance \eqn{\mu + \mu^2/\theta}); `NULL` or `Inf` for Poisson.
#' @param noise `NULL` or a [noise_control()] for spatially and temporally
#'   correlated extra variation.
#' @param attributable Also estimate attributable cases in each replicate and
#'   record their coverage.
#' @param af_draws Monte Carlo draws for [attributable()] per replicate.
#' @param ci_level Confidence level used for coverage.
#' @param cores Number of parallel worker processes (a socket cluster; the
#'   workers use the installed version of paneldlm).
#' @param seed Base seed; replicate `r` uses `seed + r`. If `NULL` (default),
#'   the base seed is drawn from the current RNG state, so calling
#'   [set.seed()] first makes the simulation reproducible.
#' @param verbose Print progress.
#'
#' @return An object of class `paneldlm_sim`: a list with `results` (one row
#'   per replicate: estimate and standard errors of the cumulative effect,
#'   and attributable cases when requested), `lag_estimates` and `lag_se`
#'   (replicates x lags), the truth, and the settings. Use `summary()` for
#'   bias, standard-error calibration, coverage and power.
#' @seealso [power_dlm()], [noise_control()]
#' @examples
#' d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
#' fit <- fit_dlm(d, outcome = "cases",
#'                exposure = lag_block("exceed_days", lags = 1:12, k = 6),
#'                id = "unit", time = "month",
#'                fe = c("unit", "region_year", "region_month"),
#'                offset = "population",
#'                conley = conley_control(cutoff = 200))
#' # Use a few hundred replicates in practice.
#' sim <- simulate_dlm(fit, d, n_sim = 3, seed = 1)
#' summary(sim)
#' @export
simulate_dlm <- function(fit, data, n_sim = 200, effect = NULL,
                         effect_scale = 1, theta = NULL, noise = NULL,
                         attributable = FALSE, af_draws = 200,
                         ci_level = 0.95, cores = 1, seed = NULL,
                         verbose = FALSE) {
  # Evaluate arguments now: the replicate function is sent to parallel
  # workers, where unevaluated promises cannot be resolved.
  if (is.null(seed)) seed <- draw_seed()
  force(seed); force(theta); force(effect_scale); force(attributable)
  force(af_draws); force(ci_level); force(noise)
  if (!is.null(fit$spec$by)) {
    stop("simulate_dlm() does not yet support fits with `by`.", call. = FALSE)
  }
  if (is.null(fit$fit_info$fitted) || is.null(fit$spec$family)) {
    stop("This fit does not store its fitted means; refit it with the ",
         "current paneldlm.", call. = FALSE)
  }
  if (!is.null(noise) && !inherits(noise, "paneldlm_noise")) {
    stop("`noise` must be NULL or a noise_control().", call. = FALSE)
  }
  data <- as.data.frame(data)
  rownames(data) <- NULL
  blk <- fit$exposure$block
  spec <- fit$spec
  rows <- fit$fit_info$used_rows
  if (length(fit$fit_info$fitted) != length(rows)) {
    stop("Fitted means and used rows of `fit` do not match.", call. = FALSE)
  }

  X <- block_lag_matrix(blk, data, spec$id, spec$time)[rows, , drop = FALSE]
  gamma_hat <- fit$coefficients[fit$exposure$terms$coef_names[[1]]]
  beta_hat <- as.vector(blk$B %*% gamma_hat)
  mu0 <- fit$fit_info$fitted * exp(-as.vector(X %*% beta_hat))

  if (is.null(effect)) effect <- beta_hat
  if (length(effect) != length(blk$lags)) {
    stop("`effect` needs one value per lag (", length(blk$lags), ").",
         call. = FALSE)
  }
  true_eta <- effect_scale * as.vector(X %*% effect)
  true_eta_attr <- effect_scale * as.vector(pmax(X, 0) %*% effect)
  truth <- list(lag = effect_scale * effect,
                cumulative = effect_scale * sum(effect))

  noise_fun <- if (is.null(noise)) function() 0 else
    noise_sampler(noise, data[[noise$lat]][rows], data[[noise$lon]][rows],
                  month_index(data[[spec$time]][rows]))
  draw <- if (is.null(theta) || is.infinite(theta)) {
    function(mu) stats::rpois(length(mu), mu)
  } else {
    function(mu) stats::rnbinom(length(mu), size = theta, mu = mu)
  }
  z <- z_value(ci_level)

  one_rep <- function(r) {
    set.seed(seed + r)
    y <- draw(mu0 * exp(true_eta + noise_fun()))
    d <- data
    d[[spec$outcome]] <- NA_real_
    d[[spec$outcome]][rows] <- y
    out <- tryCatch({
      f <- refit_dlm(fit, d)
      cum_b <- cumulative_effect(f, vcov = "bayes")
      res <- data.frame(rep = r, estimate = cum_b$beta, se_bayes = cum_b$se,
                        se_conley = NA_real_, error = NA_character_)
      lr_type <- "bayes"
      if (!is.null(f$vcov$conley)) {
        res$se_conley <- cumulative_effect(f, vcov = "conley")$se
        lr_type <- "conley"
      }
      lr <- lag_response(f, vcov = lr_type)
      if (attributable) {
        # Rows outside the fit have no outcome and are skipped.
        a <- attributable(f, d, n_draws = af_draws, seed = seed + r,
                          ci_level = ci_level)
        res$an_true <- sum(y * (1 - exp(-true_eta_attr)))
        res$an_estimate <- a$attributable_cases
        res$an_lower <- a$attributable_cases_lower
        res$an_upper <- a$attributable_cases_upper
      }
      list(res = res, lag = lr$beta, lag_se = lr$se)
    }, error = function(e) {
      list(res = data.frame(rep = r, estimate = NA_real_, se_bayes = NA_real_,
                            se_conley = NA_real_, error = conditionMessage(e)),
           lag = rep(NA_real_, length(effect)),
           lag_se = rep(NA_real_, length(effect)))
    })
    if (verbose && r %% 10 == 0) message("  replicate ", r, " / ", n_sim)
    out
  }

  # Socket workers rather than forking: forked processes crash in LAPACK with
  # some BLAS builds (e.g. Apple Accelerate). Workers load the installed
  # paneldlm.
  reps <- if (cores > 1) {
    cl <- parallel::makePSOCKcluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(paneldlm)))
    parallel::parLapplyLB(cl, seq_len(n_sim), one_rep)
  } else {
    lapply(seq_len(n_sim), one_rep)
  }
  results <- do.call(rbind, lapply(reps, function(x) {
    r <- x$res
    if (attributable && is.null(r$an_true)) {
      r$an_true <- r$an_estimate <- r$an_lower <- r$an_upper <- NA_real_
    }
    r
  }))
  structure(list(
    results = results,
    lag_estimates = do.call(rbind, lapply(reps, `[[`, "lag")),
    lag_se = do.call(rbind, lapply(reps, `[[`, "lag_se")),
    truth = truth,
    settings = list(n_sim = n_sim, effect_scale = effect_scale, theta = theta,
                    noise = noise, ci_level = ci_level, z = z,
                    lags = blk$lags, n_obs = length(rows),
                    conley = !is.null(spec$conley))
  ), class = "paneldlm_sim")
}

#' Correlated noise for [simulate_dlm()]
#'
#' Extra variation on the log scale shared by nearby units and consecutive
#' months: for each month a Gaussian random field over the unit locations
#' with exponential correlation \eqn{e^{-d/\mathrm{range}}}, evolving as an
#' AR(1) process over months with autocorrelation `rho`. It is centred so
#' that it does not change the mean rate. Residual dependence of this kind is
#' what Conley standard errors are meant to handle.
#'
#' @param sd Standard deviation of the log-scale noise.
#' @param range_km Correlation range in km.
#' @param rho Month-to-month autocorrelation.
#' @param lat,lon Coordinate columns of the data.
#' @return A list of class `paneldlm_noise`.
#' @examples
#' # Pass the result to simulate_dlm(noise = ...).
#' noise_control(sd = 0.15, range_km = 200, rho = 0.5)
#' @export
noise_control <- function(sd = 0.2, range_km = 100, rho = 0.5,
                          lat = "lat", lon = "lon") {
  stopifnot(sd >= 0, range_km > 0, rho >= 0, rho < 1)
  structure(list(sd = sd, range_km = range_km, rho = rho, lat = lat, lon = lon),
            class = "paneldlm_noise")
}

# Returns a function drawing one noise vector for the given rows.
noise_sampler <- function(noise, lat, lon, month) {
  if (anyNA(lat) || anyNA(lon)) stop("Noise needs coordinates for all rows.")
  loc <- paste(lat, lon)
  first <- !duplicated(loc)
  loc_idx <- match(loc, loc[first])
  K <- exp(-haversine_km(lat[first], lon[first], lat[first], lon[first]) /
             noise$range_km)
  L <- t(chol(K + diag(1e-8, nrow(K))))
  months <- sort(unique(month))
  m_idx <- match(month, months)
  cell <- cbind(loc_idx, m_idx)
  sd <- noise$sd
  rho <- noise$rho
  function() {
    f <- L %*% matrix(stats::rnorm(nrow(L) * length(months)), nrow(L))
    if (rho > 0 && length(months) > 1) {
      for (t in 2:length(months)) {
        f[, t] <- rho * f[, t - 1] + sqrt(1 - rho^2) * f[, t]
      }
    }
    sd * f[cell] - sd^2 / 2
  }
}

# Refit the model of `fit` to new data with the same specification.
refit_dlm <- function(fit, data) {
  s <- fit$spec
  fit_dlm(data, outcome = s$outcome, exposure = fit$exposure$block,
          id = s$id, time = s$time, fe = s$fe, covariates = s$covariates,
          lagged_covariates = s$lagged_covariates, offset = s$offset,
          by = s$by, family = s$family, conley = s$conley,
          weights = s$weights, nthreads = s$nthreads %||% 1,
          keep_model = FALSE)
}

#' @rdname simulate_dlm
#' @param object A `paneldlm_sim`.
#' @param ... Unused.
#' @export
summary.paneldlm_sim <- function(object, ...) {
  r <- object$results
  ok <- !is.na(r$estimate)
  z <- object$settings$z
  ci_level <- object$settings$ci_level
  truth <- object$truth$cumulative
  types <- c("bayes", if (object$settings$conley) "conley")
  cum <- do.call(rbind, lapply(types, function(type) {
    se <- r[[paste0("se_", type)]][ok]
    est <- r$estimate[ok]
    data.frame(
      se_type = type,
      n_ok = sum(ok),
      truth = truth,
      mean_estimate = mean(est),
      bias = mean(est) - truth,
      relative_bias = if (truth != 0) (mean(est) - truth) / abs(truth) else NA_real_,
      empirical_sd = stats::sd(est),
      mean_se = mean(se),
      se_ratio = mean(se) / stats::sd(est),
      coverage = mean(abs(est - truth) <= z * se),
      rejection_rate = mean(abs(est) > z * se),
      coverage_mc_se = sqrt(ci_level * (1 - ci_level) / sum(ok))
    )
  }))
  lag_cov <- colMeans(abs(sweep(object$lag_estimates[ok, , drop = FALSE], 2,
                                object$truth$lag)) <=
                        z * object$lag_se[ok, , drop = FALSE])
  lags <- data.frame(lag = object$settings$lags, truth = object$truth$lag,
                     mean_estimate = colMeans(object$lag_estimates[ok, , drop = FALSE]),
                     coverage = lag_cov)
  af <- NULL
  if ("an_true" %in% names(r)) {
    a <- r[ok & !is.na(r$an_estimate), ]
    af <- data.frame(mean_true = mean(a$an_true), mean_estimate = mean(a$an_estimate),
                     bias = mean(a$an_estimate - a$an_true),
                     coverage = mean(a$an_lower <= a$an_true & a$an_true <= a$an_upper))
  }
  structure(list(cumulative = cum, lags = lags, attributable = af,
                 n_failed = sum(!ok), errors = unique(stats::na.omit(r$error)),
                 settings = object$settings),
            class = "summary.paneldlm_sim")
}

#' @export
print.summary.paneldlm_sim <- function(x, digits = 3, ...) {
  s <- x$settings
  cat(sprintf("<paneldlm simulation> %d replicates (%d failed), %s rows, effect scale %g, %s%s\n",
              s$n_sim, x$n_failed, format(s$n_obs, big.mark = ","), s$effect_scale,
              if (is.null(s$theta) || is.infinite(s$theta)) "Poisson" else
                sprintf("NB(theta = %g)", s$theta),
              if (is.null(s$noise)) "" else sprintf(
                ", noise sd %g / %g km / rho %g", s$noise$sd, s$noise$range_km,
                s$noise$rho)))
  cat("\nCumulative effect (log RR per unit exposure, all lags):\n")
  print(x$cumulative, digits = digits, row.names = FALSE)
  cat(sprintf("\nLag-specific %d%% CI coverage: mean %.3f, range %.3f-%.3f\n",
              round(100 * s$ci_level), mean(x$lags$coverage),
              min(x$lags$coverage), max(x$lags$coverage)))
  if (!is.null(x$attributable)) {
    cat("\nAttributable cases:\n")
    print(x$attributable, digits = digits, row.names = FALSE)
  }
  if (length(x$errors)) cat("\nErrors:", paste(x$errors, collapse = "; "), "\n")
  invisible(x)
}

#' @export
print.paneldlm_sim <- function(x, ...) print(summary(x), ...)

#' Power to detect an exposure effect in a panel
#'
#' Runs [simulate_dlm()] for a range of effect sizes and reports, for each,
#' the share of replicates in which the cumulative effect is significant
#' (two-sided, at `1 - ci_level`) and the coverage. The minimum detectable
#' effect is the smallest effect scale with power `target`, interpolated
#' linearly between the neighbouring scales run (they are sorted first).
#' If the smallest scale run already reaches `target`, the true minimum
#' detectable effect may be smaller and the value is only an upper bound;
#' include `0` or smaller scales to bracket it. Attribute `"mde_status"`
#' says which case applies.
#'
#' Typical use: fit the model of interest to a candidate country's panel
#' (the estimate itself does not matter), then ask whether it could detect
#' the effect found elsewhere, e.g. `effect = brazil_pm25_effect`.
#'
#' @inheritParams simulate_dlm
#' @param scales Effect scales to simulate (1 = `effect` as given).
#' @param per Exposure increment for reporting rate ratios (e.g. 14 days).
#' @param target Power level defining the minimum detectable effect.
#' @param seed Base seed passed to [simulate_dlm()]. All scales use the same
#'   seed (common random numbers), which makes the power curve smoother. If
#'   `NULL` (default), it is drawn once from the current RNG state.
#' @param ... Passed to [simulate_dlm()] (`theta`, `noise`, `cores`, ...).
#'
#' @return A data frame with one row per scale: `effect_scale`,
#'   `true_cum_rr` (cumulative rate ratio per `per` units), and power and
#'   coverage for the Bayesian and (if the fit has them) Conley standard
#'   errors. The minimum detectable scale and rate ratio are in attributes
#'   `"mde_scale"` and `"mde_rr"`, and `"mde_status"` is `"interpolated"`,
#'   `"upper_bound"` (the smallest scale run already reached `target`) or
#'   `"not_reached"` (no scale reached it; `mde_scale` is `NA`).
#' @examples
#' d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
#' fit <- fit_dlm(d, outcome = "cases",
#'                exposure = lag_block("exceed_days", lags = 1:12, k = 6),
#'                id = "unit", time = "month",
#'                fe = c("unit", "region_year", "region_month"),
#'                offset = "population",
#'                conley = conley_control(cutoff = 200))
#' # Use a hundred or more replicates per scale in practice.
#' pw <- power_dlm(fit, d, scales = c(0, 1, 2), n_sim = 3, per = 14, seed = 1)
#' pw
#' attr(pw, "mde_rr")
#' @export
power_dlm <- function(fit, data, effect = NULL, scales = c(0, 0.5, 1, 1.5, 2),
                      n_sim = 100, per = 1, target = 0.8, seed = NULL, ...) {
  scales <- sort(unique(scales))
  if (is.null(seed)) seed <- draw_seed()
  rows <- lapply(scales, function(s) {
    sm <- summary(simulate_dlm(fit, data, n_sim = n_sim, effect = effect,
                               effect_scale = s, seed = seed, ...))
    cum <- sm$cumulative
    out <- data.frame(effect_scale = s, true_cum_rr = exp(per * cum$truth[1]),
                      n_ok = cum$n_ok[1])
    for (i in seq_len(nrow(cum))) {
      out[[paste0("power_", cum$se_type[i])]] <- cum$rejection_rate[i]
      out[[paste0("coverage_", cum$se_type[i])]] <- cum$coverage[i]
    }
    out
  })
  out <- do.call(rbind, rows)
  pw <- out[[if ("power_conley" %in% names(out)) "power_conley" else "power_bayes"]]
  mde_res <- mde_from_power(out$effect_scale, pw, target)
  mde <- mde_res$scale
  beta <- if (is.null(effect)) {
    as.vector(fit$exposure$block$B %*%
                fit$coefficients[fit$exposure$terms$coef_names[[1]]])
  } else effect
  attr(out, "mde_scale") <- mde
  attr(out, "mde_rr") <- if (is.na(mde)) NA_real_ else exp(per * mde * sum(beta))
  attr(out, "mde_status") <- mde_res$status
  attr(out, "target") <- target
  out
}

# Smallest effect scale with power >= target, from power at sorted scales:
# linear interpolation between the last scale below target and the first at
# or above it. If the smallest scale run already reaches target, that scale
# is only an upper bound. Scale 0 (no effect) never counts as detectable.
mde_from_power <- function(scales, power, target) {
  stopifnot(length(scales) == length(power), !is.unsorted(scales))
  above <- which(power >= target & scales > 0)
  if (length(above) == 0) return(list(scale = NA_real_, status = "not_reached"))
  i <- above[1]
  if (i == 1 || power[i - 1] >= target) {
    return(list(scale = scales[i], status = "upper_bound"))
  }
  frac <- (target - power[i - 1]) / (power[i] - power[i - 1])
  list(scale = scales[i - 1] + frac * (scales[i] - scales[i - 1]),
       status = "interpolated")
}
