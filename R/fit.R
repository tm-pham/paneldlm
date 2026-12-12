#' Fit a distributed lag model to an area-level count panel
#'
#' Fits
#' \deqn{\log E[Y_{it}] = \sum_l \beta_{g(i)}(l)\, X_{i,t-l} + \text{lagged
#'   covariates} + \text{covariates} + \text{fixed effects} +
#'   \log(\text{offset}_{it})}
#' with `mgcv::bam()`. The exposure lag-response \eqn{\beta(l)} is carried by
#' the basis of `exposure` (see [lag_block()]); with a P-spline basis its
#' smoothness is chosen by fREML. Fixed effects enter as parametric factor
#' terms (no shrinkage).
#'
#' With `by`, the exposure gets a separate lag-response, with its own
#' penalty, for each level of the grouping column (for example biome or
#' natural region); see [test_heterogeneity()]. A main effect for the group is
#' not added: it is absorbed by unit fixed effects when groups are nested in
#' units. Add it to `covariates` otherwise.
#'
#' @param data Data frame with one row per unit and month.
#' @param outcome Name of the count outcome column.
#' @param exposure A [lag_block()] for the exposure of interest.
#' @param id Name of the unit identifier column.
#' @param time Name of the month column (`Date` or integer month index).
#' @param fe Names of fixed-effect columns (coerced to factors). Build
#'   interactions such as region-by-year as columns beforehand.
#' @param covariates Names of other covariate columns, entered linearly (or
#'   as factors if they are factors/characters).
#' @param lagged_covariates A list of [lag_block()]s for lagged confounders
#'   (for example temperature and precipitation).
#' @param offset Name of the population (exposure-time) column; `log()` of it
#'   enters as an offset. `NULL` for none.
#' @param by Optional name of a grouping column for group-specific exposure
#'   lag-responses.
#' @param family A family object: `poisson()` (default), or for example
#'   `mgcv::nb()`.
#' @param conley `NULL` (default) or a [conley_control()] for Conley spatial
#'   HAC standard errors on the exposure coefficients.
#' @param scpc `NULL` (default) or a [scpc_control()] for SCPC / C-SCPC
#'   confidence intervals for the average exposure effect; see
#'   [scpc_effect()].
#' @param weights Optional name of a prior-weights column.
#' @param nthreads Passed to `bam()`.
#' @param keep_model Keep the (slimmed) `bam` object in the result. The
#'   methods of this package do not need it.
#' @param verbose Print progress.
#'
#' @return An object of class `paneldlm`, with components:
#'   \describe{
#'     \item{`coefficients`}{Exposure and lagged-covariate basis coefficients.}
#'     \item{`vcov`}{A list of covariance matrices for those coefficients:
#'       `bayes` (`Vp`), `bayes_unconditional` (`Vc`) and, when requested,
#'       `conley` (exposure coefficients only).}
#'     \item{`exposure`}{The exposure block and a table `terms` mapping each
#'       group to its model term and coefficient names.}
#'     \item{`lagged_covariates`}{The lagged covariate blocks and their terms.}
#'     \item{`spec`}{Column names and settings used.}
#'     \item{`scpc`}{SCPC / C-SCPC results when requested (log rate ratio
#'       per unit of exposure; use [scpc_effect()]).}
#'     \item{`fit_info`}{Rows used, fitted means, deviance explained,
#'       smoothing parameters, fitting time.}
#'     \item{`model`}{The slimmed `bam` fit, if `keep_model = TRUE`.}
#'   }
#' @examples
#' d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
#' fit <- fit_dlm(d, outcome = "cases",
#'                exposure = lag_block("exceed_days", lags = 1:12, k = 6),
#'                id = "unit", time = "month",
#'                fe = c("unit", "region_year", "region_month"),
#'                offset = "population",
#'                conley = conley_control(cutoff = 200))
#' fit
#' @export
fit_dlm <- function(data, outcome, exposure, id, time,
                    fe = id, covariates = character(),
                    lagged_covariates = list(), offset = NULL, by = NULL,
                    family = stats::poisson(), conley = NULL, scpc = NULL,
                    weights = NULL,
                    nthreads = 1, keep_model = TRUE,
                    verbose = FALSE) {
  call <- match.call()
  if (!inherits(exposure, "paneldlm_block")) {
    stop("`exposure` must be a lag_block().", call. = FALSE)
  }
  if (inherits(lagged_covariates, "paneldlm_block")) {
    lagged_covariates <- list(lagged_covariates)
  }
  ok <- vapply(lagged_covariates, inherits, logical(1), "paneldlm_block")
  if (!all(ok)) stop("`lagged_covariates` must be a list of lag_block()s.",
                     call. = FALSE)
  if (!is.null(conley) && !inherits(conley, "paneldlm_conley")) {
    stop("`conley` must be NULL or a conley_control().", call. = FALSE)
  }
  if (!is.null(scpc) && !inherits(scpc, "paneldlm_scpc")) {
    stop("`scpc` must be NULL or a scpc_control().", call. = FALSE)
  }

  data <- as.data.frame(data)
  rownames(data) <- NULL
  check_columns(data, c(outcome, id, time, fe, covariates, offset, by, weights,
                        if (!is.null(conley)) c(conley$lat, conley$lon),
                        if (!is.null(scpc)) c(scpc$lat, scpc$lon)))
  for (f in fe) data[[f]] <- droplevels(as.factor(data[[f]]))

  # --- Exposure block(s) ---------------------------------------------------
  X_exp <- block_lag_matrix(exposure, data, id, time)
  Z_exp <- X_exp %*% exposure$B
  exp_terms <- exposure_terms(exposure, data, by)
  para_pen <- list()
  for (j in seq_len(nrow(exp_terms))) {
    term <- exp_terms$term[j]
    ind <- if (is.null(by)) 1 else
      as.numeric(as.character(data[[by]]) == exp_terms$group[j])
    data[[term]] <- I(Z_exp * ind)
    if (exposure$basis == "ps") para_pen[[term]] <- list(exposure$S)
  }

  # --- Lagged covariate blocks ----------------------------------------------
  lc_names <- unname(vapply(lagged_covariates, `[[`, character(1), "name"))
  if (anyDuplicated(lc_names)) {
    stop("Lagged covariate blocks need distinct names.", call. = FALSE)
  }
  lc_terms <- data.frame(block = lc_names, term = sprintf("lc_%s", lc_names),
                         stringsAsFactors = FALSE)
  lc_terms$coef_names <- lapply(seq_along(lagged_covariates), function(j) {
    paste0(lc_terms$term[j], seq_len(lagged_covariates[[j]]$k))
  })
  for (j in seq_along(lagged_covariates)) {
    blk <- lagged_covariates[[j]]
    data[[lc_terms$term[j]]] <- I(block_lag_matrix(blk, data, id, time) %*% blk$B)
    if (blk$basis == "ps") para_pen[[lc_terms$term[j]]] <- list(blk$S)
  }

  all_coef_names <- c(unlist(exp_terms$coef_names), unlist(lc_terms$coef_names))
  clash <- intersect(all_coef_names, names(data))
  if (anyDuplicated(all_coef_names) || length(clash) > 0) {
    stop("Lag term names collide (", paste(unique(c(
      all_coef_names[duplicated(all_coef_names)], clash)), collapse = ", "),
      "). Rename the blocks or groups.", call. = FALSE)
  }

  # --- Formula and fit -------------------------------------------------------
  bt <- function(x) if (length(x) > 0) paste0("`", x, "`") else character()
  rhs <- c(bt(exp_terms$term), bt(lc_terms$term), bt(covariates), bt(fe))
  if (!is.null(offset)) rhs <- c(rhs, sprintf("offset(log(%s))", bt(offset)))
  # With unit fixed effects the first factor absorbs the intercept.
  fml <- stats::as.formula(paste(bt(outcome), "~",
                                 if (length(fe) > 0) "0 +" else "",
                                 paste(rhs, collapse = " + ")))

  if (verbose) {
    message(sprintf("Fitting bam(): %d rows, %d exposure term(s), %d lagged covariate(s)",
                    nrow(data), nrow(exp_terms), nrow(lc_terms)))
  }
  # No discrete = TRUE: bam() ignores it when the model has no s() smooths,
  # and paraPen terms are not smooths.
  bam_args <- list(
    formula = fml, data = data, family = family, method = "fREML",
    nthreads = nthreads, drop.unused.levels = TRUE
  )
  if (length(para_pen) > 0) bam_args$paraPen <- para_pen
  if (!is.null(weights)) bam_args$weights <- data[[weights]]

  t0 <- Sys.time()
  model <- do.call(mgcv::bam, bam_args)
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  cf <- stats::coef(model)
  missing_coefs <- setdiff(all_coef_names, names(cf))
  if (length(missing_coefs) > 0) {
    stop("Lag coefficients missing from the fit: ",
         paste(utils::head(missing_coefs), collapse = ", "), call. = FALSE)
  }
  used_rows <- as.integer(rownames(model$model))

  vc <- list(
    bayes = stats::vcov(model)[all_coef_names, all_coef_names, drop = FALSE],
    bayes_unconditional = stats::vcov(model, unconditional = TRUE)[
      all_coef_names, all_coef_names, drop = FALSE]
  )

  exp_coefs <- unlist(exp_terms$coef_names)
  scpc_res <- NULL
  if (!is.null(conley) || !is.null(scpc)) {
    X_raw <- do.call(cbind, lapply(exp_terms$term, function(tm) {
      matrix(as.numeric(unclass(model$model[[tm]])), nrow = length(model$y))
    }))
    X_blk <- partial_out_exposure(model, X_raw, fe = fe,
                                  covariates = covariates,
                                  lc_terms = lc_terms$term,
                                  lc_blocks = lagged_covariates)
  }
  if (!is.null(conley)) {
    if (verbose) message("Computing Conley spatial HAC covariance")
    vc$conley <- conley_vcov(
      model, exp_coefs, X_blk,
      lat = data[[conley$lat]][used_rows],
      lon = data[[conley$lon]][used_rows],
      control = conley
    )
  }
  if (!is.null(scpc)) {
    if (verbose) message("Computing SCPC / C-SCPC intervals")
    exp_pen <- lapply(exp_terms$term, block_penalty, model = model,
                      block = exposure)
    scpc_res <- scpc_fit(
      model, X_blk, exp_terms, exposure,
      lat = data[[scpc$lat]][used_rows], lon = data[[scpc$lon]][used_rows],
      control = scpc,
      residualize = function(V) {
        residualize_all(model, V, X_raw, exp_pen, fe = fe,
                        covariates = covariates, lc_terms = lc_terms$term,
                        lc_blocks = lagged_covariates)
      }
    )
  }

  used_ids <- as.character(data[[id]][used_rows])
  fit_info <- list(
    n_obs = length(model$y),
    n_rows_data = nrow(data),
    used_rows = used_rows,
    # Units and months of the rows used, so attributable() can find them in
    # other data: unit as index into `units`, month as month_index().
    units = unique(used_ids),
    used_unit = match(used_ids, unique(used_ids)),
    used_month = month_index(data[[time]][used_rows]),
    deviance_explained = summary_dev_expl(model),
    smoothing_parameters = model$sp,
    edf_exposure = exposure_edf(model, exp_terms),
    family = family$family,
    # Fitted means of the rows used, for plasmode simulation (simulate_dlm()).
    fitted = as.numeric(model$fitted.values),
    theta = if (is.function(model$family$getTheta))
      model$family$getTheta(TRUE) else NULL,
    fit_minutes = elapsed,
    fit_date = Sys.time(),
    mgcv_version = as.character(utils::packageVersion("mgcv"))
  )

  structure(
    list(
      coefficients = cf[all_coef_names],
      vcov = vc,
      scpc = scpc_res,
      exposure = list(block = exposure, terms = exp_terms),
      lagged_covariates = list(blocks = stats::setNames(lagged_covariates,
                                                        lc_names),
                               terms = lc_terms),
      spec = list(outcome = outcome, id = id, time = time, fe = fe,
                  covariates = covariates, offset = offset, by = by,
                  weights = weights, conley = conley, scpc = scpc,
                  family = family,
                  nthreads = nthreads, lagged_covariates = lagged_covariates,
                  formula = fml),
      fit_info = fit_info,
      model = if (keep_model) slim_bam(model) else NULL,
      call = call
    ),
    class = "paneldlm"
  )
}

# One row per exposure term: group label, term name, coefficient names.
exposure_terms <- function(exposure, data, by) {
  base <- paste0("dl_", exposure$name)
  if (is.null(by)) {
    groups <- NA_character_
    terms <- base
  } else {
    g <- data[[by]]
    if (anyNA(g)) stop("The `by` column must not contain NA.", call. = FALSE)
    groups <- if (is.factor(g)) levels(droplevels(g)) else sort(unique(as.character(g)))
    if (length(groups) < 2) stop("`by` needs at least two groups.", call. = FALSE)
    labs <- clean_label(groups)
    if (anyDuplicated(labs) || any(!nzchar(labs))) {
      stop("Group labels of `by` are not distinct after cleaning: ",
           paste(groups, collapse = ", "), call. = FALSE)
    }
    terms <- paste0(base, "_", labs)
  }
  out <- data.frame(group = groups, term = terms, stringsAsFactors = FALSE)
  out$coef_names <- lapply(terms, function(tm) paste0(tm, seq_len(exposure$k)))
  out
}

summary_dev_expl <- function(model) {
  null_dev <- model$null.deviance
  if (is.null(null_dev) || null_dev == 0) return(NA_real_)
  (null_dev - model$deviance) / null_dev
}

# Effective degrees of freedom of each exposure term.
exposure_edf <- function(model, exp_terms) {
  if (is.null(model$edf)) return(NULL)
  vapply(exp_terms$coef_names, function(nm) sum(model$edf[nm]), numeric(1))
}

# Drop the bulky slots of a bam fit (model frame, residuals, design
# factorizations) and detach environments that capture the fit-time data.
# predict() and update() no longer work on the result.
slim_bam <- function(model) {
  drop <- c("model", "y", "residuals", "fitted.values", "linear.predictors",
            "weights", "prior.weights", "offset", "wt", "qrx", "R", "G", "z",
            "w", "working.weights", "Sl", "dinfo", "hat", "var.summary")
  for (f in drop) if (!is.null(model[[f]])) model[[f]] <- NULL
  empty <- new.env(parent = emptyenv())
  for (slot in c("formula", "pred.formula", "terms", "pterms")) {
    if (!is.null(model[[slot]])) {
      try(environment(model[[slot]]) <- empty, silent = TRUE)
    }
  }
  model
}

#' @export
print.paneldlm <- function(x, ...) {
  blk <- x$exposure$block
  cat("<paneldlm fit>\n")
  cat(sprintf("  Outcome: %s | family: %s | %s rows used (of %s)\n",
              x$spec$outcome, x$fit_info$family,
              format(x$fit_info$n_obs, big.mark = ","),
              format(x$fit_info$n_rows_data, big.mark = ",")))
  cat(sprintf("  Exposure: '%s', lags %d-%d, %s basis (k = %d)%s\n",
              blk$name, min(blk$lags), max(blk$lags), blk$basis, blk$k,
              if (!is.null(x$spec$by))
                sprintf(", by '%s' (%d groups)", x$spec$by,
                        nrow(x$exposure$terms)) else ""))
  if (nrow(x$lagged_covariates$terms) > 0) {
    cat("  Lagged covariates:",
        paste(x$lagged_covariates$terms$block, collapse = ", "), "\n")
  }
  if (length(x$spec$covariates) > 0) {
    cat("  Covariates:", paste(x$spec$covariates, collapse = ", "), "\n")
  }
  cat("  Fixed effects:", paste(x$spec$fe, collapse = ", "), "\n")
  cat(sprintf("  Deviance explained: %.1f%%\n",
              100 * x$fit_info$deviance_explained))
  cat("  Exposure SEs:", if (!is.null(x$vcov$conley))
    sprintf("Conley spatial HAC (cutoff %g km)", attr(x$vcov$conley, "cutoff_km"))
    else "Bayesian posterior (Vp)", "\n")
  if (!is.null(x$scpc)) {
    cat("  SCPC / C-SCPC intervals: rho_max",
        paste(unique(x$scpc$rho_max), collapse = ", "), "(see scpc_effect())\n")
  }
  invisible(x)
}

#' @export
coef.paneldlm <- function(object, ...) object$coefficients

#' Covariance of the lag coefficients
#'
#' @param object A `paneldlm` fit.
#' @param type `"conley"` (default when available), `"bayes"` (`Vp`) or
#'   `"bayes_unconditional"` (`Vc`).
#' @param ... Unused.
#' @return A covariance matrix. For `"conley"` it covers the exposure
#'   coefficients only.
#' @examples
#' d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
#' fit <- fit_dlm(d, outcome = "cases",
#'                exposure = lag_block("exceed_days", lags = 1:12, k = 6),
#'                id = "unit", time = "month",
#'                fe = c("unit", "region_year", "region_month"),
#'                offset = "population",
#'                conley = conley_control(cutoff = 200))
#' dim(vcov(fit))                  # Conley, exposure coefficients only
#' dim(vcov(fit, type = "bayes"))  # all model coefficients
#' @export
vcov.paneldlm <- function(object, type = NULL, ...) {
  object$vcov[[resolve_vcov_type(object, type)]]
}

resolve_vcov_type <- function(fit, type) {
  if (is.null(type)) type <- if (!is.null(fit$vcov$conley)) "conley" else "bayes"
  type <- match.arg(type, c("conley", "bayes", "bayes_unconditional"))
  if (is.null(fit$vcov[[type]])) {
    stop("This fit has no '", type, "' covariance; refit with ",
         "conley = conley_control(...).", call. = FALSE)
  }
  type
}
