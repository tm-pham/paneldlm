#' Plot a lag-response curve
#'
#' @param x Output of [lag_response()].
#' @param scale_type `"pct_change"` (default), `"rr"` or `"beta"`.
#' @param ... Unused.
#' @return A `ggplot` object, faceted by group when there are several.
#' @examples
#' d <- simulate_panel(n_units = 60, n_months = 48, seed = 1)
#' fit <- fit_dlm(d, outcome = "cases",
#'                exposure = lag_block("exceed_days", lags = 1:12, k = 6),
#'                id = "unit", time = "month",
#'                fe = c("unit", "region_year", "region_month"),
#'                offset = "population",
#'                conley = conley_control(cutoff = 200))
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_lag_response(lag_response(fit, scale = 14))
#' }
#' @export
plot_lag_response <- function(x, scale_type = c("pct_change", "rr", "beta"),
                              ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("plot_lag_response() needs the ggplot2 package.", call. = FALSE)
  }
  scale_type <- match.arg(scale_type)
  cols <- switch(scale_type,
    pct_change = c("pct_change", "pct_change_lower", "pct_change_upper"),
    rr = c("rr", "rr_lower", "rr_upper"),
    beta = c("beta", "beta_lower", "beta_upper"))
  null_line <- if (scale_type == "rr") 1 else 0
  df <- data.frame(group = x$group, lag = x$lag, est = x[[cols[1]]],
                   lo = x[[cols[2]]], hi = x[[cols[3]]])
  ylab <- switch(scale_type, pct_change = "Change in rate (%)",
                 rr = "Rate ratio", beta = "log rate ratio")
  scl <- attr(x, "scale")
  if (!is.null(scl) && scl != 1) ylab <- sprintf("%s per %g units", ylab, scl)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = lag, y = est)) +
    ggplot2::geom_hline(yintercept = null_line, linetype = "dashed",
                        colour = "grey50") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi),
                         alpha = 0.25) +
    ggplot2::geom_line() +
    ggplot2::labs(x = "Lag (months)", y = ylab) +
    ggplot2::theme_minimal()
  if (length(unique(df$group)) > 1) {
    p <- p + ggplot2::facet_wrap(~group)
  }
  p
}
