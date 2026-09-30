#' Conley spatial HAC settings
#'
#' Pass the result to `fit_dlm(conley = )` to compute Conley (1999) spatial
#' HAC standard errors for the exposure lag coefficients.
#'
#' The estimator is a sandwich \eqn{V = A M A} restricted to the exposure
#' coefficients \eqn{\gamma}:
#' * bread \eqn{A}: the exposure block of the Bayesian posterior covariance
#'   of the `bam()` fit (`Vp`, or `Vc` with `unconditional = TRUE`). For a
#'   penalized fit the posterior covariance is well conditioned, whereas the
#'   frequentist inverse Hessian is close to singular (Marra and Wood 2012).
#' * meat \eqn{M = \sum_{a,b} K(d_{ab}) s_a s_b^\top}: GLM scores
#'   \eqn{s_i = x_i\,(y_i - \mu_i)\,\mu'(\eta_i) / V(\mu_i)} summed within
#'   each location first, with a uniform kernel \eqn{K = 1\{d_{ab} \le
#'   \mathrm{cutoff}\}} on haversine distance. For a Poisson log-link model the
#'   score is \eqn{x_i (y_i - \mu_i)}.
#'
#' Summing scores within a location before applying the kernel lets every
#' month of a unit correlate with every month of each unit within the cutoff,
#' and reduces the cost from \eqn{O(N^2)} to \eqn{O(M^2)} for \eqn{M} locations.
#' Negative eigenvalues of the result are set to zero.
#'
#' @param cutoff Distance cutoff in km.
#' @param lat,lon Names of the latitude and longitude columns (decimal
#'   degrees, typically the unit centroid).
#' @param unconditional Use the smoothing-parameter-corrected posterior `Vc`
#'   as the bread instead of `Vp`.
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
#' @export
conley_control <- function(cutoff, lat = "lat", lon = "lon",
                           unconditional = FALSE, chunk_size = 1000) {
  stopifnot(is.numeric(cutoff), length(cutoff) == 1, cutoff > 0)
  structure(
    list(cutoff = cutoff, lat = lat, lon = lon,
         unconditional = unconditional, chunk_size = chunk_size),
    class = "paneldlm_conley"
  )
}

# Conley sandwich for the coefficients `coef_names` of a fitted bam/gam.
#   X_blk : n_used x p design columns of those coefficients (model-frame rows)
#   lat, lon : coordinates of the same rows
conley_vcov <- function(model, coef_names, X_blk, lat, lon, control) {
  stopifnot(ncol(X_blk) == length(coef_names), nrow(X_blk) == length(model$y))
  if (anyNA(lat) || anyNA(lon)) {
    stop("Conley SEs need non-missing latitude/longitude for every row used ",
         "in the fit.", call. = FALSE)
  }

  bread <- stats::vcov(model, unconditional = control$unconditional)
  bread <- bread[coef_names, coef_names, drop = FALSE]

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
