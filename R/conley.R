#' Conley spatial HAC settings
#'
#' Pass the result to `fit_dlm(conley = )` to compute Conley (1999) spatial
#' HAC standard errors for the exposure lag coefficients.
#'
#' The estimator is a sandwich \eqn{V = A M A} restricted to the exposure
#' coefficients \eqn{\gamma}:
#' * bread \eqn{A}: the exposure block of the inverse penalized Hessian
#'   \eqn{H^{-1} = (X^\top W X + S_\lambda)^{-1}}, taken from the Bayesian
#'   posterior covariance `Vp` of the `bam()` fit divided by the scale
#'   parameter (1 for Poisson and negative binomial families, the estimated
#'   dispersion for quasi families). For a penalized fit it is well
#'   conditioned, whereas the unpenalized inverse Hessian is close to
#'   singular (Marra and Wood 2012).
#' * meat \eqn{M = \sum_{a,b} K(d_{ab}) s_a s_b^\top}: GLM scores
#'   \eqn{s_i = \tilde z_i\,(y_i - \mu_i)\,\mu'(\eta_i) / V(\mu_i)} summed
#'   within each location first, with a uniform kernel \eqn{K = 1\{d_{ab} \le
#'   \mathrm{cutoff}\}} on haversine distance. For a Poisson log-link model the
#'   score is \eqn{\tilde z_i (y_i - \mu_i)}.
#'
#' Here \eqn{\tilde z_i} is the exposure design row after partialling out all
#' other model terms (fixed effects, covariates and lagged covariates) by
#' weighted least squares with the fit's working weights, using the fitted
#' smoothing parameters for penalized lagged covariates. With this, \eqn{A M A}
#' is exactly the exposure block of the full sandwich \eqn{H^{-1} M_{full}
#' H^{-1}} of the penalized fit (Frisch-Waugh). Using the raw exposure columns
#' instead would include variation that the fixed effects absorb, such as
#' seasonal exposure patterns.
#'
#' Summing scores within a location before applying the kernel lets every
#' month of a unit correlate with every month of each unit within the cutoff,
#' and reduces the cost from \eqn{O(N^2)} to \eqn{O(M^2)} for \eqn{M} locations.
#' Negative eigenvalues of the result are set to zero.
#'
#' @param cutoff Distance cutoff in km.
#' @param lat,lon Names of the latitude and longitude columns (decimal
#'   degrees, typically the unit centroid).
#' @param chunk_size Locations per block when applying the kernel; lower it
#'   to reduce memory.
#'
#' @references
#' Conley TG (1999). GMM estimation with cross sectional dependence.
#' *Journal of Econometrics* 92(1):1-45.
#'
#' Marra G, Wood SN (2012). Coverage properties of confidence intervals for
#' generalized additive model components. *Scandinavian Journal of
#' Statistics* 39(1):53-74.
#'
#' @return A list of class `paneldlm_conley`.
#' @examples
#' # Count pairs of locations within 200 km as correlated; pass the result to
#' # fit_dlm(conley = ...).
#' conley_control(cutoff = 200)
#' @export
conley_control <- function(cutoff, lat = "lat", lon = "lon", chunk_size = 1000) {
  stopifnot(is.numeric(cutoff), length(cutoff) == 1, cutoff > 0)
  structure(
    list(cutoff = cutoff, lat = lat, lon = lon, chunk_size = chunk_size),
    class = "paneldlm_conley"
  )
}

# Exposure design columns with all other model terms partialled out, so that
# the scores below give the exposure block of the full sandwich.
#   model   : the bam fit (before slimming; needs the model frame and weights)
#   X_blk   : n_used x p exposure design columns (model-frame rows)
#   fe      : names of the fixed-effect factors in the model frame
#   covariates : names of other covariates in the model frame
#   lc_terms, lc_blocks : lagged-covariate terms (model-frame matrix columns)
#     and their lag blocks; "ps" blocks are penalized with the fitted sp.
# Fixed effects are removed by weighted alternating projections, which also
# handles collinear (aliased) fixed effects; the remaining terms by penalized
# weighted least squares on the demeaned columns. The penalty acts only on
# the non-fixed-effect coefficients, so this is the exact penalized
# projection (Frisch-Waugh).
partial_out_exposure <- function(model, X_blk, fe, covariates, lc_terms,
                                 lc_blocks, tol = 1e-10, max_iter = 10000) {
  nf <- nonfe_design(model, fe, covariates, lc_terms, lc_blocks)
  all_cols <- weighted_demean(cbind(X_blk, nf$C), nf$groups, nf$w, tol, max_iter)
  Zf <- all_cols[, seq_len(ncol(X_blk)), drop = FALSE]
  if (is.null(nf$C)) return(Zf)

  Cf <- all_cols[, -seq_len(ncol(X_blk)), drop = FALSE]
  penalized_residuals(Zf, Cf, block_diag(nf$pen), nf$w)
}

# Columns V (model-frame rows) residualized on ALL model terms, exposure
# included, by the fit's weighted penalized projection
#   M V = V - X (X'WX + S)^- X'W V   (fixed effects absorbed exactly).
# Used by C-SCPC. `exp_pen` holds one penalty matrix (sp * S, or zeros for an
# unpenalized basis) per exposure term, in the column order of X_blk.
residualize_all <- function(model, V, X_blk, exp_pen, fe, covariates, lc_terms,
                            lc_blocks, tol = 1e-10, max_iter = 10000) {
  nf <- nonfe_design(model, fe, covariates, lc_terms, lc_blocks)
  q <- ncol(V)
  all_cols <- weighted_demean(cbind(V, X_blk, nf$C), nf$groups, nf$w, tol,
                              max_iter)
  penalized_residuals(all_cols[, seq_len(q), drop = FALSE],
                      all_cols[, -seq_len(q), drop = FALSE],
                      block_diag(c(exp_pen, nf$pen)), nf$w)
}

# Non-fixed-effect columns other than the exposure (covariates, lagged
# covariates) with their penalties (fitted sp * S for "ps" blocks, zero
# otherwise), the fixed-effect groups and the working weights.
nonfe_design <- function(model, fe, covariates, lc_terms, lc_blocks) {
  mf <- model$model
  n <- nrow(mf)
  C <- NULL
  pen <- list()
  if (length(covariates) > 0) {
    mm <- stats::model.matrix(stats::reformulate(sprintf("`%s`", covariates)),
                              data = mf)
    C <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
    pen[[1]] <- matrix(0, ncol(C), ncol(C))
  }
  for (j in seq_along(lc_terms)) {
    Cj <- unclass(mf[[lc_terms[j]]])
    Cj <- matrix(as.numeric(Cj), nrow = n)
    C <- cbind(C, Cj)
    pen[[length(pen) + 1]] <- block_penalty(model, lc_terms[j], lc_blocks[[j]])
  }
  # Fixed effects; without any, the intercept is the only one.
  groups <- if (length(fe) > 0) {
    lapply(fe, function(f) as.integer(droplevels(as.factor(mf[[f]]))))
  } else {
    list(rep(1L, n))
  }
  list(C = C, pen = pen, groups = groups, w = as.numeric(model$weights))
}

# Fitted penalty of a lag-block term: sp * S for a P-spline, zero for ns.
block_penalty <- function(model, term, block) {
  if (block$basis == "ps") model$sp[[term]] * block$S else
    matrix(0, block$k, block$k)
}

# Weighted penalized least-squares residuals of Y (FE-demeaned) on the
# FE-demeaned columns X with penalty P.
penalized_residuals <- function(Y, X, P, w) {
  A <- crossprod(X, w * X) + P
  Y - X %*% (pseudo_inverse(A) %*% crossprod(X, w * Y))
}

# Weighted residuals of the columns of X after projecting onto the dummy
# columns of all factors in `groups` (integer codes), by alternating
# projections: repeatedly subtract weighted group means.
weighted_demean <- function(X, groups, w, tol, max_iter) {
  wsum <- lapply(groups, function(g) as.numeric(rowsum(w, g, reorder = TRUE)))
  scale <- max(abs(X), 1)
  for (it in seq_len(max_iter)) {
    change <- 0
    for (j in seq_along(groups)) {
      m <- rowsum(w * X, groups[[j]], reorder = TRUE) / pmax(wsum[[j]], 1e-300)
      step <- m[groups[[j]], , drop = FALSE]
      X <- X - step
      change <- max(change, abs(step))
    }
    # One factor is an exact projection after one pass.
    if (length(groups) == 1 || change <= tol * scale) return(X)
  }
  warning("Partialling out the fixed effects for Conley SEs did not converge ",
          "in ", max_iter, " iterations.", call. = FALSE)
  X
}

block_diag <- function(mats) {
  p <- vapply(mats, nrow, integer(1))
  out <- matrix(0, sum(p), sum(p))
  end <- cumsum(p)
  for (j in seq_along(mats)) {
    idx <- (end[j] - p[j] + 1):end[j]
    out[idx, idx] <- mats[[j]]
  }
  out
}

# Moore-Penrose inverse of a symmetric PSD matrix; drops directions that are
# numerically zero (covariates collinear with the fixed effects).
pseudo_inverse <- function(A, rel_tol = 1e-10) {
  e <- eigen((A + t(A)) / 2, symmetric = TRUE)
  keep <- e$values > max(e$values, 0) * rel_tol
  if (!any(keep)) return(matrix(0, nrow(A), ncol(A)))
  V <- e$vectors[, keep, drop = FALSE]
  V %*% (t(V) / e$values[keep])
}

# Conley sandwich for the coefficients `coef_names` of a fitted bam/gam.
#   X_blk : n_used x p exposure design columns of those coefficients
#           (model-frame rows), with the other model terms partialled out
#           (partial_out_exposure())
#   lat, lon : coordinates of the same rows
conley_vcov <- function(model, coef_names, X_blk, lat, lon, control) {
  stopifnot(ncol(X_blk) == length(coef_names), nrow(X_blk) == length(model$y))
  if (anyNA(lat) || anyNA(lon)) {
    stop("Conley SEs need non-missing latitude/longitude for every row used ",
         "in the fit.", call. = FALSE)
  }

  # Vp = scale * H^-1. The scores carry no scale, so the bread must be H^-1;
  # using Vp itself would inflate the variance by scale^2 for quasi families.
  scale <- model$sig2 %||% 1
  bread <- stats::vcov(model)[coef_names, coef_names, drop = FALSE] / scale

  scores <- X_blk * glm_score_factor(model)

  # Sum scores within each location.
  loc <- paste(lat, lon, sep = "_")
  S_loc <- rowsum(scores, loc, reorder = FALSE)
  first <- !duplicated(loc)
  loc_lat <- lat[first]
  loc_lon <- lon[first]
  M <- nrow(S_loc)

  meat <- matrix(0, ncol(S_loc), ncol(S_loc))
  starts <- seq(1, M, by = control$chunk_size)
  for (s in starts) {
    rows <- s:min(s + control$chunk_size - 1, M)
    K <- haversine_km(loc_lat[rows], loc_lon[rows], loc_lat, loc_lon) <=
      control$cutoff
    meat <- meat + crossprod(S_loc[rows, , drop = FALSE],
                             (K * 1) %*% S_loc)
  }

  V <- bread %*% meat %*% bread
  V <- (V + t(V)) / 2
  eig <- eigen(V, symmetric = TRUE)
  n_neg <- sum(eig$values < 0)
  if (n_neg > 0) {
    vals <- pmax(eig$values, 0)
    V <- eig$vectors %*% diag(vals, nrow = length(vals)) %*% t(eig$vectors)
    V <- (V + t(V)) / 2
  }
  dimnames(V) <- list(coef_names, coef_names)
  attr(V, "cutoff_km") <- control$cutoff
  attr(V, "n_locations") <- M
  attr(V, "n_negative_eigen_clamped") <- n_neg
  V
}

# Per-row factor f_i such that the score is x_i * f_i:
#   f_i = w_i (y_i - mu_i) mu.eta(eta_i) / V(mu_i)
# which is (y_i - mu_i) for a Poisson log-link fit with unit weights.
glm_score_factor <- function(model) {
  fam <- model$family
  y <- model$y
  mu <- model$fitted.values
  eta <- model$linear.predictors
  w <- model$prior.weights %||% rep(1, length(y))
  if (!is.function(fam$variance) || !is.function(fam$mu.eta)) {
    stop("Conley SEs need a family with variance() and mu.eta() functions.",
         call. = FALSE)
  }
  w * (y - mu) * fam$mu.eta(eta) / fam$variance(mu)
}
