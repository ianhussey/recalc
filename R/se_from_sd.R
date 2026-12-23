#' Recalculate the standard error of a mean from its SD and n
#'
#' Identity: \eqn{SE = SD / \sqrt{n}}. For the mean of one group of independent people.
#'
#' Not for SEs that were adjusted for covariates or clusters, or that are based on the
#' pooled SD of several groups, as those of estimated marginal means are.
#'
#' The confidence interval of a mean is not checked here; that is left for a later version.
#'
#' @param sd,n Numeric. Reported SD and sample size. `n` is exact.
#' @param se Numeric. Reported SE (optional).
#' @param sd_digits,se_digits Integer. Number of decimal places each value was reported to.
#'   Required for every value supplied (no defaults).
#' @param rounding See [recalc_rounding].
#' @return One-row tibble with the standard columns (see [recalc]). If the values fit only
#'   when swapped, with the SE printed as the SD and the SD as the SE, the value stays
#'   inconsistent and `matched_by` says so.
#' @family descriptive statistics
#' @examples
#' recalc_se_from_sd(sd = 6.1, n = 40, se = 0.96, sd_digits = 1, se_digits = 2)
#' @export
recalc_se_from_sd <- function(
  sd,
  n,
  se = NULL,
  sd_digits = NULL,
  se_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_se_from_sd"))
  .validate_inputs()
  if (n < 2 || n != round(n)) {
    stop("`n` must be a whole number of 2 or more.", call. = FALSE)
  }
  .need_digits(list(sd, se), list(sd_digits = sd_digits, se_digits = se_digits))
  sd_int <- interval_from_digits(sd, sd_digits, lo = 0, rounding = rounding)
  se_int <- reported_interval(se, se_digits, rounding = rounding)
  row <- recalc_result("SE = SD / sqrt(n)", se, se_int,
                       c(lower = sd_int[1], upper = sd_int[2]) / sqrt(n))
  if (row$consistent %in% FALSE && .overlaps(sd_int, se_int / sqrt(n))) {
    row$matched_by <- "if the SD and SE were swapped"
  }
  row
}
