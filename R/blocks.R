#' Specify a distributed-lag term
#'
#' Describes one lagged variable and the spline basis placed over its lag
#' index. The lagged values come either from a raw monthly column (`var`,
#' lagged internally with [lag_matrix()]) or from lag columns already in the
#' data (`cols`).
#'
#' The lag-response is \eqn{\beta(l) = B(l, \cdot)\gamma}. For the model, the
#' lag matrix \eqn{X} (rows = unit-months, columns = lags) is projected onto
#' the basis, \eqn{Z = X B}, and \eqn{Z} enters the regression as one matrix
#' term.
#'
#' * `basis = "ps"`: P-spline of dimension `k` with a second-order difference
#'   penalty, estimated by fREML through `mgcv::bam(paraPen = )`.
#' * `basis = "ns"`: unpenalized natural cubic spline with `k` degrees of
#'   freedom (intercept included) and boundary knots at the ends of the lag
#'   range, so the lag-response is free at every lag, including the first.
#'
#' @param var Name of a raw monthly column to lag. Give either `var` or `cols`.
#' @param cols Names of pre-built lag columns, ordered as `lags`. Useful when
#'   the lags were built before the panel was filtered, or when a column is
#'   not a simple lag (for example a rolling mean over lags `1..l`).
#' @param lags Integer lag positions in months. Required with `var`; defaults
#'   to `seq_along(cols)` with `cols`.
#' @param basis `"ps"` (penalized P-spline, default) or `"ns"` (unpenalized
#'   natural spline).
#' @param k Basis dimension for `"ps"`, degrees of freedom for `"ns"`.
#' @param name Short label used in the model term names. Defaults to a
#'   cleaned version of `var` (or `"x"` with `cols`).
#'
#' @return An object of class `paneldlm_block`.
#' @export
#' @examples
#' lag_block("days_above_25", lags = 1:24, k = 6)
#' lag_block(cols = paste0("temp_mean_lag", 1:24, "mo"), basis = "ns", k = 3,
#'           name = "temp")
lag_block <- function(var = NULL, cols = NULL, lags = NULL,
                      basis = c("ps", "ns"), k = 6, name = NULL) {
  basis <- match.arg(basis)
  if (is.null(var) == is.null(cols)) {
    stop("Give exactly one of `var` or `cols`.", call. = FALSE)
  }
  if (!is.null(var)) {
    stopifnot(is.character(var), length(var) == 1)
    if (is.null(lags)) stop("`lags` is required with `var`.", call. = FALSE)
  } else {
    stopifnot(is.character(cols), length(cols) >= 2)
    lags <- lags %||% seq_along(cols)
    if (length(lags) != length(cols)) {
      stop("`lags` must have one entry per column in `cols`.", call. = FALSE)
    }
  }
  lags <- as.integer(lags)
  if (anyDuplicated(lags) || is.unsorted(lags)) {
    stop("`lags` must be strictly increasing.", call. = FALSE)
  }
  if (basis == "ps" && k < 4) {
    stop("A P-spline basis needs k >= 4 (cubic B-splines with a ",
         "second-order penalty).", call. = FALSE)
  }
  if (k >= length(lags)) {
    stop("k (", k, ") must be smaller than the number of lags (",
         length(lags), ").", call. = FALSE)
  }
  name <- clean_label(name %||% var %||% "x")

  basis_obj <- build_lag_basis(lags, basis, k)
  structure(
    list(var = var, cols = cols, lags = lags, basis = basis, k = k,
         name = name, B = basis_obj$B, S = basis_obj$S),
    class = "paneldlm_block"
  )
}

#' @export
print.paneldlm_block <- function(x, ...) {
  src <- if (!is.null(x$var)) sprintf("var = '%s'", x$var) else
    sprintf("%d pre-built columns", length(x$cols))
  cat(sprintf("<paneldlm lag block '%s'> %s, lags %d-%d, %s basis, k = %d\n",
              x$name, src, min(x$lags), max(x$lags),
              if (x$basis == "ps") "penalized P-spline" else "natural spline",
              x$k))
  invisible(x)
}

# Basis over the lag positions. For "ps", absorb.cons = FALSE keeps B at full
# rank k so its dimension matches the penalty matrix S that paraPen expects.
build_lag_basis <- function(lags, basis, k) {
  if (basis == "ps") {
    sc <- mgcv::smoothCon(
      mgcv::s(lags, bs = "ps", k = k),
      data = data.frame(lags = lags),
      absorb.cons = FALSE
    )[[1]]
    B <- sc$X
    S <- sc$S[[1]]
    stopifnot(ncol(B) == k, identical(dim(S), c(as.integer(k), as.integer(k))))
  } else {
    # intercept = TRUE: without it every column is zero at the first lag,
    # which would force the lag-response to zero there.
    B <- splines::ns(lags, df = k, intercept = TRUE,
                     Boundary.knots = range(lags))
    B <- matrix(as.numeric(B), nrow = length(lags))
    S <- NULL
  }
  list(B = B, S = S)
}

# Lag matrix (N x L) for a block, from a raw column or pre-built columns.
block_lag_matrix <- function(block, data, id, time) {
  if (!is.null(block$var)) {
    return(lag_matrix(data, block$var, block$lags, id, time))
  }
  check_columns(data, block$cols, "Lag columns")
  as.matrix(data[, block$cols, drop = FALSE])
}
