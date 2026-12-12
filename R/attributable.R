#' Attributable cases and fractions
#'
#' Backward attributable cases and fractions by g-computation (Gasparrini and
#' Leone 2014). For each unit-month, the exposure history is replaced by a
#' counterfactual history, and
#' \deqn{AN_i = Y_i \left(1 - e^{-(Z^{obs}_i - Z^{cf}_i)\gamma}\right)}
#' is the number of its observed cases attributable to the difference. With
#' a log link, everything except the exposure term cancels in the ratio of
#' observed to counterfactual means, so fixed effects and covariates are not
#' needed.
#'
#' Three fractions share the numerator \eqn{\sum AN_i} of a reporting group
#' and differ in the denominator:
#' \describe{
#'   \item{`af_pct`}{all observed cases in the group (population
#'     attributable fraction);}
#'   \item{`afe_pct`}{cases in unit-months whose lag window was exposed, i.e.
#'     differs from the counterfactual at any lag (attributable fraction in
#'     the exposed);}
#'   \item{`afe_unit_ever_pct`}{cases in units exposed in at least one
#'     month.}
#' }
#' Fractions are in percent.
#'
#' Confidence intervals come from `n_draws` draws of the exposure
#' coefficients from their multivariate normal distribution (all groups
#' jointly when the fit has `by`). Observed counts are treated as fixed, so
#' the interval reflects uncertainty in \eqn{\gamma} only.
#'
#' @param fit A `paneldlm` fit.
#' @param data The panel the fit was based on. It must contain the columns
#'   needed to rebuild the exposure lags, the outcome, the unit id, and the
#'   `by` column of the fit.
#' @param by Names of columns to report by (for example `"year"` or
#'   `c("region", "year")`). `NULL` for one overall row.
#' @param counterfactual Counterfactual exposure level.
#' @param cf_type `"cap"`: exposures above `counterfactual` are lowered to it
#'   (default); `"set"`: every lag is set to `counterfactual`.
#' @param n_draws Number of Monte Carlo draws.
#' @param seed Random seed for the draws, or `NULL` (default) to use the
#'   current RNG state.
#' @param ci_level Confidence level.
#' @param ci_level_inner Optional second, narrower confidence level (for
#'   example 0.80) for plots with inner and outer intervals.
#' @param vcov Covariance type, see [vcov.paneldlm()].
#' @param rows Optional logical or integer index selecting the rows of `data`
#'   to use. By default, the rows used in the fit, so that attributable cases
#'   and fractions refer to the same unit-months as the model (rows dropped
#'   from the fit for a missing covariate or lagged covariate are left out
#'   too). If `data` has as many rows as the data frame passed to
#'   [fit_dlm()], it is taken to be that data frame and the fitted rows are
#'   selected by position. Otherwise (for example a panel loaded before the
#'   sample restrictions applied for the fit) they are found by unit and
#'   month, with a warning if some of them are not in `data`.
#'
#' @return A data frame with one row per reporting group: the `by` columns,
#'   `n_obs`, `n_obs_dropped`, `cases_observed`, `cases_exposed`,
#'   `cases_exposed_unit_ever`, `attributable_cases` (+ `_lower`, `_upper`),
#'   `af_pct`, `afe_pct`, `afe_unit_ever_pct` (each + `_lower`, `_upper`),
#'   and the settings. With `ci_level_inner`, matching `_lower_inner` and
#'   `_upper_inner` columns are added.
#'
#' @references
#' Gasparrini A, Leone M (2014). Attributable risk from distributed lag
#' models. *BMC Medical Research Methodology* 14:55.
#' \doi{10.1186/1471-2288-14-55}
#' @examples
#' d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
#' fit <- fit_dlm(d, outcome = "cases",
#'                exposure = lag_block("exceed_days", lags = 1:12, k = 6),
#'                id = "unit", time = "month",
#'                fe = c("unit", "region_year", "region_month"),
#'                offset = "population",
#'                conley = conley_control(cutoff = 200))
#' attributable(fit, d, n_draws = 200, seed = 1)
#' attributable(fit, d, by = "year", n_draws = 200, seed = 1)
#' @export
attributable <- function(fit, data, by = NULL, counterfactual = 0,
                         cf_type = c("cap", "set"), n_draws = 2000,
                         seed = NULL, ci_level = 0.95, ci_level_inner = NULL,
                         vcov = NULL, rows = NULL) {
  cf_type <- match.arg(cf_type)
  spec <- fit$spec
  blk <- fit$exposure$block
  terms <- fit$exposure$terms
  data <- as.data.frame(data)
  check_columns(data, c(spec$outcome, spec$id, spec$time, spec$by, by))
  if (is.null(rows)) {
    rows <- if (nrow(data) == fit$fit_info$n_rows_data)
      fit$fit_info$used_rows else fit_like_rows(fit, data)
  }

  # Exposure histories, observed and counterfactual. Lags are built on the
  # full data before `rows` is applied, so selected rows keep their history.
  X_obs <- block_lag_matrix(blk, data, spec$id, spec$time)
  if (!is.null(rows)) {
    X_obs <- X_obs[rows, , drop = FALSE]
    data <- data[rows, , drop = FALSE]
  }
  X_cf <- if (cf_type == "cap") pmin(X_obs, counterfactual) else
    X_obs * 0 + counterfactual
  dZ <- (X_obs - X_cf) %*% blk$B
  exposed <- rowSums(X_obs != X_cf, na.rm = TRUE) > 0
  unit_ever <- stats::ave(as.integer(exposed), as.character(data[[spec$id]]),
                   FUN = max) == 1L

  # Exposure term of each row.
  term_idx <- if (is.null(spec$by)) rep(1L, nrow(data)) else
    match(as.character(data[[spec$by]]), terms$group)
  if (!is.null(spec$by) && anyNA(term_idx)) {
    stop("`data` has values of '", spec$by, "' that were not in the fit.",
         call. = FALSE)
  }

  y <- data[[spec$outcome]]
  valid <- !is.na(y) & stats::complete.cases(dZ)

  # Reporting groups.
  if (is.null(by)) {
    grp_key <- rep("overall", nrow(data))
    grp_tab <- data.frame(group = "overall")
  } else {
    grp_df <- data[, by, drop = FALSE]
    grp_key <- do.call(paste, c(lapply(grp_df, as.character), sep = "\r"))
    first <- !duplicated(grp_key)
    grp_tab <- grp_df[first, , drop = FALSE]
    ord <- do.call(order, unname(as.list(grp_tab)))
    grp_tab <- grp_tab[ord, , drop = FALSE]
  }
  keys_sorted <- if (is.null(by)) "overall" else
    do.call(paste, c(lapply(grp_tab, as.character), sep = "\r"))
  g <- match(grp_key, keys_sorted)
  n_groups <- length(keys_sorted)

  sum_by <- function(x, gi) {
    out <- numeric(n_groups)
    s <- rowsum(x, gi, reorder = TRUE)
    out[as.integer(rownames(s))] <- s[, 1]
    out
  }
  gv <- g[valid]
  yv <- y[valid]
  cases_obs <- sum_by(yv, gv)
  cases_exp <- sum_by(yv * exposed[valid], gv)
  cases_ever <- sum_by(yv * unit_ever[valid], gv)
  n_obs <- tabulate(gv, n_groups)
  n_drop <- tabulate(g, n_groups) - n_obs

  # Coefficients: one block of k per exposure term, stacked.
  type <- resolve_vcov_type(fit, vcov)
  all_nm <- unlist(terms$coef_names)
  gamma_hat <- fit$coefficients[all_nm]
  V <- fit$vcov[[type]][all_nm, all_nm, drop = FALSE]
  k <- blk$k
  dZv <- dZ[valid, , drop = FALSE]
  tv <- term_idx[valid]

  # Linear predictor contrast for a set of coefficient vectors (columns).
  delta_eta <- function(gmat) {
    out <- matrix(0, nrow(dZv), ncol(gmat))
    for (j in seq_len(nrow(terms))) {
      r <- which(tv == j)
      if (length(r) == 0) next
      cols <- (j - 1) * k + seq_len(k)
      out[r, ] <- dZv[r, , drop = FALSE] %*% gmat[cols, , drop = FALSE]
    }
    out
  }
  an_point <- sum_by(as.vector((1 - exp(-delta_eta(matrix(gamma_hat)))) * yv), gv)

  if (!is.null(seed)) set.seed(seed)
  draws <- t(MASS::mvrnorm(n_draws, mu = gamma_hat, Sigma = V))
  if (length(gamma_hat) == 1) draws <- matrix(draws, nrow = 1)
  an_draws <- matrix(NA_real_, n_groups, n_draws)
  chunk <- max(1L, floor(2e7 / max(1L, nrow(dZv))))
  for (s in seq(1, n_draws, by = chunk)) {
    idx <- s:min(s + chunk - 1, n_draws)
    an_i <- (1 - exp(-delta_eta(draws[, idx, drop = FALSE]))) * yv
    sm <- rowsum(an_i, gv, reorder = TRUE)
    an_draws[as.integer(rownames(sm)), idx] <- sm
  }
  an_draws[is.na(an_draws)] <- 0

  # num: vector or n_groups x n_draws matrix; den: one value per group.
  pct <- function(num, den) {
    out <- 100 * num / den
    out[rep_len(!(den > 0), length(out))] <- NA_real_
    out
  }
  q <- function(mat, p) apply(mat, 1, function(x) {
    if (all(is.na(x))) NA_real_ else stats::quantile(x, p, na.rm = TRUE, names = FALSE)
  })
  a <- (1 - ci_level) / 2

  out <- grp_tab
  rownames(out) <- NULL
  if (is.null(by)) out$group <- NULL
  out$n_obs <- n_obs
  out$n_obs_dropped <- n_drop
  out$cases_observed <- cases_obs
  out$cases_exposed <- cases_exp
  out$cases_exposed_unit_ever <- cases_ever
  out$attributable_cases <- an_point
  out$attributable_cases_lower <- q(an_draws, a)
  out$attributable_cases_upper <- q(an_draws, 1 - a)
  dens <- list(af_pct = cases_obs, afe_pct = cases_exp,
               afe_unit_ever_pct = cases_ever)
  for (nm in names(dens)) {
    d <- dens[[nm]]
    frac_draws <- pct(an_draws, d)
    out[[nm]] <- pct(an_point, d)
    out[[paste0(nm, "_lower")]] <- q(frac_draws, a)
    out[[paste0(nm, "_upper")]] <- q(frac_draws, 1 - a)
  }
  if (!is.null(ci_level_inner)) {
    ai <- (1 - ci_level_inner) / 2
    out$attributable_cases_lower_inner <- q(an_draws, ai)
    out$attributable_cases_upper_inner <- q(an_draws, 1 - ai)
    for (nm in names(dens)) {
      frac_draws <- pct(an_draws, dens[[nm]])
      out[[paste0(nm, "_lower_inner")]] <- q(frac_draws, ai)
      out[[paste0(nm, "_upper_inner")]] <- q(frac_draws, 1 - ai)
    }
    out$ci_level_inner <- ci_level_inner
  }
  out$counterfactual <- counterfactual
  out$cf_type <- cf_type
  out$n_draws <- n_draws
  out$ci_level <- ci_level
  out$vcov_type <- type
  attr(out, "attributable_draws") <- an_draws
  out
}

# Rows of `data` that the fit used, found by (unit, month). Fits made before
# these keys were recorded fall back to units in the fit with complete model
# inputs; exposure lags are checked later.
fit_like_rows <- function(fit, data) {
  spec <- fit$spec
  info <- fit$fit_info
  if (!is.null(info$used_month)) {
    key <- function(u, m) paste(u, m, sep = "_")
    u <- match(as.character(data[[spec$id]]), info$units)
    rows <- which(key(u, month_index(data[[spec$time]])) %in%
                    key(info$used_unit, info$used_month))
    if (length(rows) < info$n_obs) {
      warning("`data` contains ", length(rows), " of the ", info$n_obs,
              " unit-months used in the fit.", call. = FALSE)
    }
    return(rows)
  }
  warning("This fit does not record which unit-months it used. Using the ",
          "rows of units in the fit with complete model inputs and exposure ",
          "lags; refit, or pass `rows` to select them.", call. = FALSE)
  inputs <- c(spec$outcome, spec$offset, spec$fe, spec$covariates,
              spec$weights, spec$by)
  check_columns(data, inputs,
                "Model inputs needed to find the rows used in the fit")
  ok <- stats::complete.cases(data[, inputs, drop = FALSE])
  for (blk in spec$lagged_covariates) {
    ok <- ok & stats::complete.cases(block_lag_matrix(blk, data, spec$id,
                                                      spec$time))
  }
  if (!is.null(info$units)) {
    ok <- ok & as.character(data[[spec$id]]) %in% info$units
  }
  which(ok)
}
