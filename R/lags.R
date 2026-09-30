#' Lagged copies of a monthly panel variable
#'
#' `lag_matrix()` returns a matrix whose column `j` holds `var` at month
#' `t - lags[j]` of the same unit. `add_lags()` appends those columns to the
#' data.
#'
#' Lags are found by matching (unit, month) keys rather than by shifting rows,
#' so the data need not be sorted and a missing month gives `NA` instead of
#' silently borrowing the value from a different month. A negative lag is a
#' lead (month `t + |lag|`), which is useful for falsification checks.
#'
#' Build lags on the full panel *before* dropping early months or restricting
#' the fit window; otherwise the retained rows lose their exposure history.
#'
#' @param data Data frame with one row per unit and month.
#' @param var Name of the column to lag.
#' @param lags Integer vector of lags in months (0 = current month).
#' @param id Name of the unit identifier column.
#' @param time Name of the month column: a `Date` (any day within the month)
#'   or an integer month counter.
#' @param prefix Prefix of the new column names (default `var`).
#'
#' @return `lag_matrix()`: a `nrow(data) x length(lags)` numeric matrix.
#'   `add_lags()`: `data` with columns `<prefix>_lag<k>` (or `_lead<k>`) added.
#' @export
#' @examples
#' d <- data.frame(id = rep(1:2, each = 4),
#'                 month = rep(seq(as.Date("2020-01-01"), by = "month",
#'                                 length.out = 4), 2),
#'                 x = 1:8)
#' lag_matrix(d, "x", lags = 1:2, id = "id", time = "month")
lag_matrix <- function(data, var, lags, id, time) {
  check_columns(data, c(var, id, time))
  lags <- as.integer(lags)
  stopifnot(length(lags) >= 1, !anyNA(lags))

  m <- month_index(data[[time]])
  u <- match(data[[id]], unique(data[[id]]))
  if (anyNA(m) || anyNA(u)) {
    stop("The id and time columns must not contain NA.", call. = FALSE)
  }
  # Numeric key unit * span + month; unique as long as keys are unique.
  span <- diff(range(m)) + max(abs(lags)) + 1
  m0 <- m - min(m)
  key <- u * span + m0
  if (anyDuplicated(key)) {
    stop("Duplicate (", id, ", ", time, ") rows: each unit must have at ",
         "most one row per month.", call. = FALSE)
  }

  x <- as.numeric(data[[var]])
  out <- matrix(NA_real_, nrow = nrow(data), ncol = length(lags))
  for (j in seq_along(lags)) {
    src <- match(u * span + (m0 - lags[j]), key)
    out[, j] <- x[src]
  }
  colnames(out) <- lag_names(var, lags)
  out
}

#' @rdname lag_matrix
#' @export
add_lags <- function(data, var, lags, id, time, prefix = var) {
  mat <- lag_matrix(data, var, lags, id, time)
  new <- lag_names(prefix, lags)
  for (j in seq_along(lags)) data[[new[j]]] <- mat[, j]
  data
}

lag_names <- function(prefix, lags) {
  ifelse(lags >= 0,
         paste0(prefix, "_lag", abs(lags)),
         paste0(prefix, "_lead", abs(lags)))
}
