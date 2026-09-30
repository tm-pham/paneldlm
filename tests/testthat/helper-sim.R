# Small simulated panel and fits shared across tests (cached per session).
sim_small <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) cache <<- simulate_panel(n_units = 120, n_months = 72, seed = 7)
    cache
  }
})

fit_small <- local({
  cache <- list()
  function(by = NULL, conley = TRUE) {
    key <- paste(by %||% "none", conley)
    if (is.null(cache[[key]])) {
      d <- sim_small()
      cache[[key]] <<- fit_dlm(
        d, outcome = "cases",
        exposure = lag_block("exceed_days", lags = 1:12, k = 6),
        id = "unit", time = "month",
        fe = c("unit", "region_year", "region_month"),
        offset = "population", by = by,
        conley = if (conley) conley_control(cutoff = 150) else NULL
      )
    }
    cache[[key]]
  }
})
