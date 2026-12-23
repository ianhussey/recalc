#' Recalculate p from a z statistic
#'
#' Identity: \eqn{p = 2(1 - \Phi(|z|))}. For any statistic that was compared
#' with the standard normal distribution, such as a Wald z from a logistic or
#' mixed model, or the z of a rank test. Use \code{p_op = "lt"} for reports of
#' the form \code{p < .001}.
#'
#' @section When a correct p does not fit its z:
#' \itemize{
#'   \item \strong{Exact p from a rank test.} In small samples, software often
#'     gives z and an exact p for the Mann-Whitney U or Wilcoxon signed-rank test.
#'     The exact p does not come from z, so use this check only if the p is known
#'     to be asymptotic.
#'   \item \strong{Corrections.} A p that was corrected for multiple comparisons
#'     does not fit its z, nor does a p with a continuity correction if z has none.
#'   \item \strong{Another distribution.} A statistic called z may have been
#'     compared with a t distribution. Use \code{\link{recalc_p_from_t_df}} then.
#' }
#'
#' @param z Numeric. Reported z.
#' @param p Numeric. Reported p (optional).
#' @param p_op One of \code{"eq"}, \code{"lt"}, \code{"le"}, \code{"gt"},
#'   \code{"ge"}.
#' @param alternative \code{"two.sided"} (default) or \code{"one.sided"}
#'   (p from |z| in one tail). A two-sided p that would fit only a one-tailed
#'   test is inconsistent, and its \code{verdict} says so.
#' @param z_digits,p_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble.
#' @examples
#' recalc_p_from_z(z = 2.10, z_digits = 2, p = 0.036, p_digits = 3)
#' recalc_p_from_z(z = -4.52, z_digits = 2, p = 0.001, p_op = "lt")
#' @family test statistics
#' @seealso \code{\link{recalc_p_from_t_df}} and \code{\link{recalc_p_from_f}}
#'   for t and F.
#' @export
recalc_p_from_z <- function(
  z,
  p = NULL,
  p_op = "eq",
  alternative = "two.sided",
  z_digits = NULL,
  p_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_p_from_z"))
  .validate_inputs()
  p_op <- match.arg(p_op, .p_op_choices)
  two_sided <- .match_tails(alternative)
  .need_digits(
    list(
      z,
      if (identical(p_op, "eq")) p
    ),
    list(
      z_digits = z_digits,
      p_digits = p_digits
    )
  )
  z_int <- .with_zero(interval_from_digits(z, z_digits, rounding = rounding))
  p_int <- reported_interval(p, p_digits, op = p_op, rounding = rounding)
  result <- function(fn) {
    recalc_result("p from z", p, p_int, .propagate(fn, list(z = z_int)))
  }
  one_sided <- function() {
    row <- result(function(z) stats::pnorm(abs(z), lower.tail = FALSE))
    if (row$consistent %in% FALSE) {
      # an effect against the predicted direction has a one-tailed p above .5
      against <- result(function(z) stats::pnorm(abs(z)))
      if (against$consistent %in% TRUE) row <- against
    }
    row
  }
  if (!two_sided) {
    return(.with_significance(one_sided()))
  }
  row <- result(function(z) 2 * stats::pnorm(abs(z), lower.tail = FALSE))
  if (row$consistent %in% FALSE && one_sided()$consistent %in% TRUE) {
    row$verdict <- .fits_if_one_tailed
    row$matched_by <- "if the test were one-tailed"
  }
  .with_significance(row)
}

#' Recalculate p from a chi-squared statistic and its df
#'
#' Identity: \eqn{p = 1 - F_{\chi^2}(\chi^2; \text{df})}. For any statistic that
#' was compared with a chi-squared distribution: a test of association, a
#' likelihood-ratio or Wald test, a Kruskal-Wallis or Friedman test, or the fit
#' of a structural equation model. Use \code{p_op = "lt"} for reports of the
#' form \code{p < .001}.
#'
#' This takes the statistic as reported and says nothing about whether it
#' follows from the data. If the cell counts of a contingency table are
#' reported, use \code{\link{recalc_chisq}} instead: it recalculates the statistic
#' and p from the counts with every common method.
#'
#' @section When a correct p does not fit its chi-squared:
#' \itemize{
#'   \item \strong{Another test.} The p may come from Fisher's exact test, an exact
#'     or simulated version of the test, or a chi-squared with Yates' correction
#'     printed next to one without.
#'   \item \strong{Corrections.} A p that was corrected for multiple comparisons does
#'     not fit its statistic.
#'   \item \strong{Halved p.} A likelihood-ratio test of a variance, such as that of a
#'     random effect, is often reported with half the usual p.
#' }
#'
#' @param chi2,df Numeric. Reported chi-squared statistic and its degrees of
#'   freedom.
#' @param p Numeric. Reported p (optional).
#' @param p_op One of \code{"eq"}, \code{"lt"}, \code{"le"}, \code{"gt"},
#'   \code{"ge"}.
#' @param chi2_digits,df_digits,p_digits Integer. Number of decimal places each
#'   value was reported to. Required for every value supplied (no defaults).
#'   \code{df_digits} defaults to \code{Inf}: counts are exact.
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble.
#' @examples
#' recalc_p_from_chisq(chi2 = 6.25, df = 2, chi2_digits = 2,
#'                     p = 0.044, p_digits = 3)
#' recalc_p_from_chisq(chi2 = 31.8, df = 4, chi2_digits = 1,
#'                     p = 0.001, p_op = "lt")
#' @family test statistics
#' @seealso \code{\link{recalc_p_from_t_df}} and \code{\link{recalc_p_from_f}}
#'   for t and F.
#' @export
recalc_p_from_chisq <- function(
  chi2,
  df,
  p = NULL,
  p_op = "eq",
  chi2_digits = NULL,
  df_digits = Inf,
  p_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_p_from_chisq"))
  .validate_inputs()
  p_op <- match.arg(p_op, .p_op_choices)
  if (isTRUE(is.infinite(df))) {
    stop("`df` must be a finite number for a chi-squared statistic.", call. = FALSE)
  }
  .need_digits(
    list(
      chi2,
      if (identical(p_op, "eq")) p
    ),
    list(
      chi2_digits = chi2_digits,
      p_digits = p_digits
    )
  )
  recomp <- .propagate(
    fn = function(chi2, df) stats::pchisq(chi2, df = df, lower.tail = FALSE),
    inputs = list(
      chi2 = interval_from_digits(chi2, chi2_digits, lo = 0, rounding = rounding),
      df = interval_from_digits(df, df_digits, lo = 0, rounding = rounding)
    )
  )
  .with_significance(recalc_result(
    "p from chi-squared and df",
    p,
    reported_interval(p, p_digits, op = p_op, rounding = rounding),
    recomp
  ))
}
