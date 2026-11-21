`%||%` <- function(a, b) if (is.null(a)) b else a

# Base seed drawn from the current RNG stream, so that set.seed() before a
# call makes it reproducible. Kept well below .Machine$integer.max to leave
# room for seed + replicate number.
draw_seed <- function() sample.int(1e9, 1)

# Lower-case ASCII label safe for use inside a model term name:
# "Mata Atlântica + Pampa" -> "mata_atlantica_pampa".
clean_label <- function(x) {
  y <- iconv(as.character(x), to = "ASCII//TRANSLIT")
  y[is.na(y)] <- as.character(x)[is.na(y)]
  # Some iconv builds (macOS) transliterate accents as separate marks: "â" -> "^a".
  y <- gsub("[\\^'`~\"]", "", y)
  y <- tolower(gsub("[^A-Za-z0-9]+", "_", y))
  gsub("^_+|_+$", "", y)
}

# Month index (12 * year + month - 1) for a Date/POSIXt vector, or the
# integer itself when the caller already supplies a month counter.
month_index <- function(x) {
  if (inherits(x, c("Date", "POSIXt"))) {
    lt <- as.POSIXlt(x)
    return(as.integer((lt$year + 1900L) * 12L + lt$mon))
  }
  if (is.numeric(x)) {
    if (any(x != round(x), na.rm = TRUE)) {
      stop("A numeric time column must hold whole month numbers.", call. = FALSE)
    }
    return(as.integer(x))
  }
  stop("The time column must be a Date, POSIXt or integer month index.",
       call. = FALSE)
}

check_columns <- function(data, cols, what = "Columns") {
  missing <- setdiff(cols, names(data))
  if (length(missing) > 0) {
    stop(what, " not found in data: ",
         paste(utils::head(missing, 6), collapse = ", "),
         if (length(missing) > 6) sprintf(" ... (%d more)", length(missing) - 6),
         call. = FALSE)
  }
  invisible(TRUE)
}

z_value <- function(ci_level) {
  stopifnot(is.numeric(ci_level), ci_level > 0, ci_level < 1)
  stats::qnorm(1 - (1 - ci_level) / 2)
}

# Great-circle distance in km between the points (lat1, lon1) and every
# point in (lat2, lon2); returns a length(lat1) x length(lat2) matrix.
haversine_km <- function(lat1, lon1, lat2, lon2) {
  to_rad <- pi / 180
  la1 <- lat1 * to_rad
  la2 <- lat2 * to_rad
  dlat <- outer(la1, la2, "-")
  dlon <- outer(lon1 * to_rad, lon2 * to_rad, "-")
  a <- sin(dlat / 2)^2 + outer(cos(la1), cos(la2)) * sin(dlon / 2)^2
  6371 * 2 * asin(pmin(sqrt(a), 1))
}
