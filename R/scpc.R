#' SCPC / C-SCPC settings
#'
#' Pass the result to `fit_dlm(scpc = )` to add spatial-correlation-robust
#' confidence intervals for the average exposure effect over the lags by the
#' SCPC and C-SCPC methods of Mueller and Watson (2022, 2023). Unlike Conley
#' standard errors, these need no distance cutoff: the critical value keeps
#' the size of the test at most \eqn{\alpha} for any exponential spatial
#' correlation \eqn{\exp(-c\,d)} whose average pairwise correlation across
#' locations is at most `rho_max`. C-SCPC also conditions on the spatial
#' pattern of the exposure, which matters when the identifying variation is
#' concentrated in a few locations.
#'
#' The contrast is \eqn{\theta = c^\top\gamma} with
#' \eqn{c = \bar B = L^{-1}\sum_l B(l, \cdot)}, the average log rate ratio
#' per lag and unit of exposure (one row per exposure group with `by`). Its
#' influence per location is
#' \eqn{\phi_m = \sum_{i \in m} c^\top A \tilde z_i\, s_i}, with \eqn{A} the
#' Conley bread, \eqn{\tilde z_i} the exposure design row with the other
#' model terms partialled out and \eqn{s_i} the GLM score factor (see
#' [conley_control()]), so that \eqn{\hat\theta - \theta \approx \sum_m
#' \phi_m}. SCPC uses the top `q` principal components of the demeaned
#' correlation matrix at the largest allowed correlation; `q` is chosen to
#' minimize the expected interval length under independence. For C-SCPC the
#' worst-case error directions are scaled by the regressor, normalized
#' within each location *before* all model terms are partialled out
#' (as in the reference implementation of Mueller and Watson), and the
#' critical value is the larger of the SCPC and the conditional one.
#'
#' The adaptation to a penalized Poisson model through influence values,
#' with the working weights in the conditional step, is an extension of the
#' published linear-regression method.
#'
#' @param rho_max Largest average pairwise correlation to guard against; a
#'   vector gives one set of intervals per value.
#' @param q_max Largest number of principal components considered (capped at
#'   the number of locations minus one).
#' @param conditional Also compute C-SCPC.
#' @param ci_level Confidence level.
#' @param lat,lon Names of the latitude and longitude columns.
#'
#' @references
#' Mueller UK, Watson MW (2022). Spatial correlation robust inference.
#' *Econometrica* 90(6):2901-2935. \doi{10.3982/ECTA19465}
#'
#' Mueller UK, Watson MW (2023). Spatial correlation robust inference in
#' linear regression and panel models. *Journal of Business & Economic
#' Statistics* 41(4):1050-1064. \doi{10.1080/07350015.2022.2127737}
#'
#' @return A list of class `paneldlm_scpc`.
#' @examples
#' scpc_control(rho_max = c(0.03, 0.01))
#' @export
scpc_control <- function(rho_max = 0.03, q_max = 60, conditional = TRUE,
                         ci_level = 0.95, lat = "lat", lon = "lon") {
  if (!is.numeric(rho_max) || length(rho_max) == 0 || anyNA(rho_max) ||
      any(rho_max <= 0 | rho_max >= 1)) {
    stop("`rho_max` must be one or more numbers strictly between 0 and 1.",
         call. = FALSE)
  }
  stopifnot(length(q_max) == 1, is.finite(q_max), q_max >= 1,
            length(ci_level) == 1, is.finite(ci_level),
            ci_level > 0, ci_level < 1)
  structure(
    list(rho_max = rho_max, q_max = as.integer(q_max),
         conditional = isTRUE(conditional), ci_level = ci_level,
         lat = lat, lon = lon),
    class = "paneldlm_scpc"
  )
}

#' Average exposure effect with SCPC / C-SCPC intervals
#'
#' @param fit A `paneldlm` fit with `scpc = scpc_control(...)`.
#' @param scale Exposure increment the effects refer to.
#' @return A data frame with one row per group, method and `rho_max`: `q`,
#'   critical value `cv`, `se` and the estimate and interval as log rate
#'   ratio (`beta`, `beta_lower`, `beta_upper`) and as average percent
#'   change per lag (`avg_pct_change`, `_lower`, `_upper`), and the p-value.
#' @examples
#' d <- simulate_panel(n_units = 40, n_months = 48, seed = 1)
#' fit <- fit_dlm(d, outcome = "cases",
#'                exposure = lag_block("exceed_days", lags = 1:12, k = 6),
#'                id = "unit", time = "month",
#'                fe = c("unit", "region_year", "region_month"),
#'                offset = "population",
#'                scpc = scpc_control(rho_max = 0.03, q_max = 10))
#' scpc_effect(fit, scale = 14)
#' @export
scpc_effect <- function(fit, scale = 1) {
  tab <- fit$scpc
  if (is.null(tab)) {
    stop("This fit has no SCPC results; refit with scpc = scpc_control(...).",
         call. = FALSE)
  }
  out <- tab[, c("group", "method", "rho_max", "q", "cv", "p")]
  out$scale <- scale
  out$se <- scale * tab$se
  out$beta <- scale * tab$estimate
  out$beta_lower <- scale * tab$lower
  out$beta_upper <- scale * tab$upper
  pct <- function(b) (exp(b) - 1) * 100
  out$avg_pct_change <- pct(out$beta)
  out$avg_pct_change_lower <- pct(out$beta_lower)
  out$avg_pct_change_upper <- pct(out$beta_upper)
  out
}

# SCPC / C-SCPC for the average effect of each exposure group.
#   Z        : exposure design columns, other terms partialled out
#   residualize : function(V) returning V with all model terms partialled out
scpc_fit <- function(model, Z, exp_terms, block, lat, lon, control,
                     residualize) {
  if (anyNA(lat) || anyNA(lon)) {
    stop("SCPC needs non-missing latitude/longitude for every row used ",
         "in the fit.", call. = FALSE)
  }
  coef_names <- unlist(exp_terms$coef_names)
  A <- stats::vcov(model)[coef_names, coef_names, drop = FALSE] /
    (model$sig2 %||% 1)
  gamma <- stats::coef(model)[coef_names]
  r <- glm_score_factor(model)
  w <- as.numeric(model$weights)

  loc <- paste(lat, lon, sep = "_")
  ukey <- unique(loc)
  loc_idx <- match(loc, ukey)
  first <- match(ukey, loc)
  if (length(ukey) < 3) stop("SCPC needs at least three locations.", call. = FALSE)

  k <- block$k
  c_avg <- colSums(block$B) / nrow(block$B)
  out <- list()
  for (rho in control$rho_max) {
    setup <- scpc_setup(lat[first], lon[first], rho_max = rho,
                        q_max = min(control$q_max, length(ukey) - 1L),
                        alpha = 1 - control$ci_level)
    for (j in seq_len(nrow(exp_terms))) {
      cvec <- numeric(length(coef_names))
      cvec[(j - 1) * k + seq_len(k)] <- c_avg
      theta <- sum(cvec * gamma)
      xb <- drop(Z %*% (A %*% cvec))
      phi <- as.numeric(rowsum(xb * r, loc_idx, reorder = TRUE))
      W_cond <- NULL
      if (control$conditional) {
        V_res <- residualize(scpc_cond_V(xb, w, loc_idx, setup$R))
        W_cond <- scpc_cond_W(xb, w, loc_idx, V_res, setup$n)
      }
      res <- scpc_inference(phi, theta, setup, W_cond)
      res$group <- exp_terms$group[j]
      out[[length(out) + 1]] <- res
    }
  }
  out <- do.call(rbind, out)
  out <- out[, c("group", "method", "rho_max", "q", "estimate", "se", "cv",
                 "lower", "upper", "p")]
  rownames(out) <- NULL
  attr(out, "n_locations") <- length(ukey)
  attr(out, "ci_level") <- control$ci_level
  out
}

# P(sum_k lambda_k chi2_1 > 0) by Imhof's (1961) formula.
scpc_imhof_gt0 <- function(lambda) {
  lambda <- lambda / max(abs(lambda))
  lambda <- lambda[abs(lambda) > 1e-12]
  if (all(lambda > 0)) return(1)
  if (all(lambda < 0)) return(0)
  f <- function(u) {
    lu <- outer(lambda, u)
    th <- 0.5 * colSums(atan(lu))
    rho <- exp(0.25 * colSums(log1p(lu^2)))
    sin(th) / (u * rho)
  }
  v <- stats::integrate(f, 0, Inf, subdivisions = 2000L, rel.tol = 1e-9,
                        stop.on.error = FALSE)$value
  min(max(0.5 + v / pi, 0), 1)
}

# Rejection probability of h_1^2 > cv^2 q^-1 sum_{j <= q} h_{j+1}^2 with
# h ~ N(0, Omega) restricted to its first q + 1 coordinates.
scpc_reject_prob <- function(Omega, cv, q) {
  idx <- seq_len(q + 1)
  Om <- Omega[idx, idx, drop = FALSE]
  # Pivoted Cholesky warns on rank-deficient Omega; the rank is used below.
  U <- suppressWarnings(chol((Om + t(Om)) / 2, pivot = TRUE))
  piv <- attr(U, "pivot")
  rk <- attr(U, "rank")
  U <- U[seq_len(rk), order(piv), drop = FALSE]
  Dm <- diag(c(1, rep(-cv^2 / q, q)), q + 1)
  lam <- eigen(U %*% Dm %*% t(U), symmetric = TRUE, only.values = TRUE)$values
  scpc_imhof_gt0(lam)
}

# Smallest critical value with max_c P(reject) <= alpha.
scpc_cv <- function(Omega_list, q, alpha) {
  f <- function(cv) {
    max(vapply(Omega_list, scpc_reject_prob, numeric(1), cv = cv, q = q)) - alpha
  }
  hi <- 4
  while (f(hi) > 0 && hi < 1e4) hi <- hi * 2
  stats::uniroot(f, c(1e-3, hi), tol = 1e-6)$root
}

# p-value of |tau|: largest rejection probability over c at cv = |tau|.
scpc_pvalue <- function(Omega_list, tau, q) {
  max(vapply(Omega_list, scpc_reject_prob, numeric(1), cv = abs(tau), q = q))
}

# W' Sigma(c) W for every c in the grid, plus the independence limit.
scpc_omega_list <- function(W, setup) {
  out <- lapply(setup$c_grid, function(cc) crossprod(W, exp(-cc * setup$D) %*% W))
  c(out, list(crossprod(W)))
}

# Location-only part: distances, the c grid (c_min at average correlation
# rho_max, up to average correlation rho_floor in steps of grid_fac, as in
# the Mueller-Watson reference code), eigenvectors and the choice of q.
scpc_setup <- function(lat, lon, rho_max, q_max = 60, grid_fac = 1.2,
                       rho_floor = 1e-5, alpha = 0.05) {
  n <- length(lat)
  D <- haversine_km(lat, lon, lat, lon)
  rhobar <- function(cc) (sum(exp(-cc * D)) - n) / (n * (n - 1))
  c_of <- function(rb) {
    exp(stats::uniroot(function(lc) rhobar(exp(lc)) - rb,
                       c(log(1e-7), log(100)), tol = 1e-8)$root)
  }
  c_min <- c_of(rho_max)
  c_max <- c_of(rho_floor)
  c_grid <- c_min * grid_fac^(0:max(1, ceiling(log(c_max / c_min) / log(grid_fac))))

  K <- exp(-c_min * D)
  K <- K - rowMeans(K)
  K <- t(t(K) - colMeans(K))
  ev <- eigen((K + t(K)) / 2, symmetric = TRUE)
  R <- ev$vectors[, seq_len(q_max), drop = FALSE] * sqrt(n)

  setup <- list(n = n, D = D, rho_max = rho_max, c_min = c_min,
                c_grid = c_grid, alpha = alpha)
  Om <- scpc_omega_list(cbind(1, R), setup)

  # q minimizes the expected interval length under independence,
  # cv(q) * E sqrt(chi2_q / q).
  e_sd <- function(q) sqrt(2 / q) * exp(lgamma((q + 1) / 2) - lgamma(q / 2))
  qs <- seq_len(q_max)
  cvs <- vapply(qs, function(q) scpc_cv(Om, q, alpha), numeric(1))
  q <- qs[which.min(cvs * e_sd(qs))]
  setup$q <- q
  setup$R <- R[, seq_len(q), drop = FALSE]
  setup$cv_scpc <- cvs[q]
  setup$Omega_scpc <- Om
  setup
}

# C-SCPC worst-case error directions (GLM working-weight version of the
# reference set_Wx_cluster): the regressor x*_i = sqrt(w_i) xb_i normalized
# to unit length WITHIN each location, times R[l, j], returned on the
# unweighted scale. The normalization must come before the caller partials
# the model terms out: residualizing mixes rows across locations, so
# normalizing afterwards lets the directions scale with |x| and inflates the
# critical value.
scpc_cond_V <- function(xb, w, loc_idx, R) {
  nrm <- sqrt(as.numeric(rowsum(w * xb^2, loc_idx, reorder = TRUE)))
  s <- ifelse(nrm[loc_idx] > 0, xb / nrm[loc_idx], 0)
  s * R[loc_idx, , drop = FALSE]
}

# Per-location influence of the residualized directions V_res, with the
# regressor norm as first column.
scpc_cond_W <- function(xb, w, loc_idx, V_res, n) {
  nrm <- sqrt(as.numeric(rowsum(w * xb^2, loc_idx, reorder = TRUE)))
  stopifnot(length(nrm) == n)
  cbind(nrm, rowsum(w * xb * V_res, loc_idx, reorder = TRUE))
}

# SCPC (and C-SCPC with W_cond) for theta from per-location influences phi.
scpc_inference <- function(phi, theta, setup, W_cond = NULL) {
  q <- setup$q
  se <- sqrt(mean(drop(crossprod(setup$R, phi))^2))
  tau <- theta / se
  p_scpc <- scpc_pvalue(setup$Omega_scpc, tau, q)
  res <- data.frame(method = "SCPC", rho_max = setup$rho_max, q = q,
                    estimate = theta, se = se, cv = setup$cv_scpc,
                    lower = theta - setup$cv_scpc * se,
                    upper = theta + setup$cv_scpc * se, p = p_scpc)
  if (!is.null(W_cond)) {
    Om_v <- scpc_omega_list(W_cond, setup)
    cv_c <- max(setup$cv_scpc, scpc_cv(Om_v, q, setup$alpha))
    res <- rbind(res, data.frame(
      method = "C-SCPC", rho_max = setup$rho_max, q = q, estimate = theta,
      se = se, cv = cv_c, lower = theta - cv_c * se, upper = theta + cv_c * se,
      p = max(p_scpc, scpc_pvalue(Om_v, tau, q))))
  }
  res
}
