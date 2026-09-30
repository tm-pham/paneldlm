#' paneldlm: penalized distributed lag models for area-level count panels
#'
#' A typical analysis:
#' 1. [lag_block()] specifies the exposure lags and basis; [add_lags()]
#'    builds lag columns on the full panel when rows will be filtered first.
#' 2. [fit_dlm()] fits the model with `mgcv::bam()`, optionally with Conley
#'    spatial HAC standard errors ([conley_control()]) and group-specific
#'    lag-responses (`by`).
#' 3. [lag_response()], [cumulative_effect()] and [test_heterogeneity()]
#'    summarize the lag-response.
#' 4. [attributable()] gives attributable cases and fractions.
#'
#' @keywords internal
#' @importFrom stats coef vcov
"_PACKAGE"

utils::globalVariables(c("lag", "est", "lo", "hi", "brazil_pm25_effect"))
