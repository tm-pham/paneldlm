#' Lag-response and cumulative effects
#'
#' `lag_response()` returns the lag-specific effect \eqn{\beta(l) =
#' B(l,\cdot)\gamma} with delta-method confidence intervals.
#' `cumulative_effect()` returns the cumulative effect \eqn{\sum_l \beta(l)}
#' over all lags (or a subset), and the average per-lag effect, the geometric
#' mean \eqn{RR^{1/n}} of the cumulative rate ratio over its \eqn{n} lags.
#'
#' Effects are scaled by `scale`: with an exposure in exceedance days,
#' `scale = 14` gives the effect of 14 more exceedance days.
#'
#' @param fit A `paneldlm` fit.
#' @param block `NULL` for the exposure (all groups when fitted with `by`), or
#'   the name of a lagged covariate block.
#' @param scale Exposure increment the effects refer to.
#' @param ci_level Confidence level.
#' @param vcov Covariance type, see [vcov.paneldlm()]. Lagged covariates always
#'   use the Bayesian posterior.
#' @param lags For `cumulative_effect()`: the lags to sum over (default all).
#'
#' @return A data frame with columns `group` (exposure group or `NA`), `lag`
#'   (lag-response only), `beta`, `se`, `beta_lower`, `beta_upper`, `rr`,
#'   `rr_lower`, `rr_upper`, `pct_change`, `pct_change_lower`,
#'   `pct_change_upper`. `cumulative_effect()` adds `n_lags` and
#'   `avg_rr`, `avg_rr_lower`, `avg_rr_upper`, `avg_pct_change`,
#'   `avg_pct_change_lower`, `avg_pct_change_upper`.
#' @examples
#' d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
#' fit <- fit_dlm(d, outcome = "cases",
#'                exposure = lag_block("exceed_days", lags = 1:12, k = 6),
#'                id = "unit", time = "month",
#'                fe = c("unit", "region_year", "region_month"),
#'                offset = "population",
#'                conley = conley_control(cutoff = 200))
#' # Rate ratios for 14 more exceedance days in a month
#' lag_response(fit, scale = 14)
#' cumulative_effect(fit, scale = 14)
#' @export
lag_response <- function(fit, block = NULL, scale = 1, ci_level = 0.95,
                         vcov = NULL) {
  parts <- block_parts(fit, block, vcov)
  z <- z_value(ci_level)
  out <- lapply(seq_along(parts$coef_names), function(j) {
    nm <- parts$coef_names[[j]]
    g <- fit$coefficients[nm]
    V <- parts$V[nm, nm, drop = FALSE]
    Bs <- parts$B * scale
    beta <- as.vector(Bs %*% g)
    se <- sqrt(pmax(rowSums((Bs %*% V) * Bs), 0))
    effect_table(data.frame(group = parts$groups[j], lag = parts$lags),
                 beta, se, z)
  })
  out <- do.call(rbind, out)
  attr(out, "scale") <- scale
  attr(out, "ci_level") <- ci_level
  attr(out, "vcov_type") <- parts$vcov_type
  out
}

#' @rdname lag_response
#' @export
cumulative_effect <- function(fit, block = NULL, scale = 1, ci_level = 0.95,
                              vcov = NULL, lags = NULL) {
  parts <- block_parts(fit, block, vcov)
  sel <- if (is.null(lags)) rep(TRUE, length(parts$lags)) else parts$lags %in% lags
  if (!any(sel)) stop("None of `lags` is in the lag range of the block.",
                      call. = FALSE)
  w <- colSums(parts$B[sel, , drop = FALSE]) * scale
  n <- sum(sel)
  z <- z_value(ci_level)
  out <- lapply(seq_along(parts$coef_names), function(j) {
    nm <- parts$coef_names[[j]]
    beta <- sum(w * fit$coefficients[nm])
    se <- sqrt(max(as.numeric(t(w) %*% parts$V[nm, nm, drop = FALSE] %*% w), 0))
    tab <- effect_table(data.frame(group = parts$groups[j], n_lags = n),
                        beta, se, z)
    tab$avg_rr <- tab$rr^(1 / n)
    tab$avg_rr_lower <- tab$rr_lower^(1 / n)
    tab$avg_rr_upper <- tab$rr_upper^(1 / n)
    tab$avg_pct_change <- (tab$avg_rr - 1) * 100
    tab$avg_pct_change_lower <- (tab$avg_rr_lower - 1) * 100
    tab$avg_pct_change_upper <- (tab$avg_rr_upper - 1) * 100
    tab
  })
  out <- do.call(rbind, out)
  attr(out, "scale") <- scale
  attr(out, "ci_level") <- ci_level
  attr(out, "vcov_type") <- parts$vcov_type
  out
}

effect_table <- function(key, beta, se, z) {
  lo <- beta - z * se
  hi <- beta + z * se
  cbind(key, data.frame(
    beta = beta, se = se, beta_lower = lo, beta_upper = hi,
    rr = exp(beta), rr_lower = exp(lo), rr_upper = exp(hi),
    pct_change = (exp(beta) - 1) * 100,
    pct_change_lower = (exp(lo) - 1) * 100,
    pct_change_upper = (exp(hi) - 1) * 100
  ))
}

# Basis, lags, coefficient names per group and covariance for a block.
block_parts <- function(fit, block, vcov) {
  if (is.null(block)) {
    type <- resolve_vcov_type(fit, vcov)
    blk <- fit$exposure$block
    return(list(B = blk$B, lags = blk$lags, groups = fit$exposure$terms$group,
                coef_names = fit$exposure$terms$coef_names,
                V = fit$vcov[[type]], vcov_type = type))
  }
  lc <- fit$lagged_covariates
  j <- match(block, lc$terms$block)
  if (is.na(j)) {
    stop("No lagged covariate block named '", block, "'. Available: ",
         paste(lc$terms$block, collapse = ", "), call. = FALSE)
  }
  type <- if (identical(vcov, "bayes_unconditional")) vcov else "bayes"
  blk <- lc$blocks[[j]]
  list(B = blk$B, lags = blk$lags, groups = NA_character_,
       coef_names = lc$terms$coef_names[j], V = fit$vcov[[type]],
       vcov_type = type)
}


#' Test whether the cumulative exposure effect differs between groups
#'
#' For a fit with `by`, tests \eqn{H_0: \theta_1 = \dots = \theta_G}, where
#' \eqn{\theta_g = w^\top \gamma_g} is the cumulative log rate ratio of group
#' \eqn{g} per unit of exposure and \eqn{w} sums the basis over all lags.
#'
#' * Omnibus Wald test of the \eqn{G - 1} contrasts against the reference
#'   group, using the joint covariance of all groups' coefficients. With a
#'   Conley covariance this includes the spatial covariance between groups,
#'   which matters when groups share borders or smoke plumes.
#' * Cochran's Q, the DerSimonian-Laird \eqn{\tau^2} and \eqn{I^2}, treating
#'   each group's \eqn{\theta_g} as an independent estimate with variance
#'   \eqn{w^\top V_{gg} w}.
#'
#' @param fit A `paneldlm` fit with `by`.
#' @param reference Index or label of the reference group (default the first).
#' @param vcov Covariance type, see [vcov.paneldlm()].
#'
#' @return A one-row data frame (`reference_group`, `df`, `chi2_stat`,
#'   `p_value`, `Q_stat`, `Q_df`, `Q_p_value`, `tau2_DL`, `I2`), with the
#'   per-group cumulative log rate ratios and variances in attribute
#'   `"groups"`.
#' @examples
#' d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
#' fit_by <- fit_dlm(d, outcome = "cases",
#'                   exposure = lag_block("exceed_days", lags = 1:12, k = 6),
#'                   id = "unit", time = "month",
#'                   fe = c("unit", "region_year", "region_month"),
#'                   offset = "population", by = "region")
#' test_heterogeneity(fit_by)
#' @export
test_heterogeneity <- function(fit, reference = 1, vcov = NULL) {
  terms <- fit$exposure$terms
  G <- nrow(terms)
  if (G < 2 || all(is.na(terms$group))) {
    stop("The fit has a single exposure term; refit with `by`.", call. = FALSE)
  }
  ref <- if (is.character(reference)) match(reference, terms$group) else reference
  if (is.na(ref) || ref < 1 || ref > G) stop("Unknown reference group.",
                                             call. = FALSE)
  type <- resolve_vcov_type(fit, vcov)
  V <- fit$vcov[[type]]
  w <- colSums(fit$exposure$block$B)
  all_nm <- unlist(terms$coef_names)
  V <- V[all_nm, all_nm, drop = FALSE]
  gam_all <- fit$coefficients[all_nm]

  # L maps the stacked coefficients to the per-group cumulative log-RRs.
  L <- matrix(0, G, length(all_nm), dimnames = list(terms$group, all_nm))
  for (g in seq_len(G)) L[g, terms$coef_names[[g]]] <- w
  theta <- as.vector(L %*% gam_all)
  V_theta <- L %*% V %*% t(L)

  C <- diag(G)[-ref, , drop = FALSE]
  C[, ref] <- -1
  d <- C %*% theta
  chi2 <- as.numeric(t(d) %*% solve(C %*% V_theta %*% t(C), d))
  df <- G - 1

  v <- diag(V_theta)
  wt <- 1 / v
  theta_bar <- sum(wt * theta) / sum(wt)
  Q <- sum(wt * (theta - theta_bar)^2)
  tau2 <- max(0, (Q - df) / (sum(wt) - sum(wt^2) / sum(wt)))
  I2 <- if (Q > 0) max(0, 100 * (Q - df) / Q) else 0

  out <- data.frame(
    reference_group = terms$group[ref], df = df, chi2_stat = chi2,
    p_value = stats::pchisq(chi2, df, lower.tail = FALSE),
    Q_stat = Q, Q_df = df, Q_p_value = stats::pchisq(Q, df, lower.tail = FALSE),
    tau2_DL = tau2, I2 = I2, vcov_type = type,
    stringsAsFactors = FALSE
  )
  attr(out, "groups") <- data.frame(group = terms$group, cum_log_rr = theta,
                                    var = v, stringsAsFactors = FALSE)
  out
}
