#' Recalculate p from a z statistic
#'
#' Identity: \eqn{p = 2(1 - \Phi(|z|))}. For any statistic that was compared
#' with the standard normal distribution, such as a Wald z from a logistic or
#' mixed model, or the z of a rank test. Use \code{p_op = "lt"} for reports of
#' the form \code{p < .001}.
#'
#' The p-value may have been corrected for multiple comparisons. It then
#' doesn't fit its z even if both are right. To compare one- and two-tailed p,
#' use \code{\link{diagnose_p_tails}} with \code{df = Inf}, where t is z.
#'
#' @param z Numeric. Reported z.
#' @param p Numeric. Reported p (optional).
#' @param p_op One of \code{"eq"}, \code{"lt"}, \code{"le"}, \code{"gt"},
#'   \code{"ge"}.
#' @param alternative \code{"two.sided"} (default) or \code{"one.sided"}
#'   (p from |z| in one tail).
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
  rounding = "up_or_down"
) {
  .validate_inputs()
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
  result <- function(fn) {
    .with_significance(recalc_result(
      if (two_sided) "p = 2(1 - Phi(|z|))" else "p = 1 - Phi(|z|)",
      p,
      reported_interval(p, p_digits, op = p_op, rounding = rounding),
      .propagate(fn, list(
        z = .with_zero(interval_from_digits(z, z_digits, rounding = rounding))
      ))
    ))
  }
  out <- result(function(z) {
    (if (two_sided) 2 else 1) * stats::pnorm(abs(z), lower.tail = FALSE)
  })
  if (!two_sided && out$consistent %in% FALSE) {
    # an effect against the predicted direction has a one-tailed p above .5
    against <- result(function(z) stats::pnorm(abs(z)))
    if (against$consistent %in% TRUE) {
      return(against)
    }
  }
  out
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
#' reported, \code{\link{recalc_chisq}} checks more: it recalculates p from the
#' counts with every common method. A p-value from Fisher's exact test, or one
#' corrected for multiple comparisons, doesn't fit the statistic even if both
#' are right.
#'
#' @param chisq,df Numeric. Reported chi-squared statistic and its degrees of
#'   freedom.
#' @param p Numeric. Reported p (optional).
#' @param p_op One of \code{"eq"}, \code{"lt"}, \code{"le"}, \code{"gt"},
#'   \code{"ge"}.
#' @param chisq_digits,df_digits,p_digits Integer. Number of decimal places each
#'   value was reported to. Required for every value supplied (no defaults).
#'   \code{df_digits} defaults to \code{Inf}: counts are exact.
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble.
#' @examples
#' recalc_p_from_chisq(chisq = 6.25, df = 2, chisq_digits = 2,
#'                     p = 0.044, p_digits = 3)
#' recalc_p_from_chisq(chisq = 31.8, df = 4, chisq_digits = 1,
#'                     p = 0.001, p_op = "lt")
#' @family test statistics
#' @seealso \code{\link{recalc_p_from_t_df}} and \code{\link{recalc_p_from_f}}
#'   for t and F.
#' @export
recalc_p_from_chisq <- function(
  chisq,
  df,
  p = NULL,
  p_op = "eq",
  chisq_digits = NULL,
  df_digits = Inf,
  p_digits = NULL,
  rounding = "up_or_down"
) {
  .validate_inputs()
  .need_digits(
    list(
      chisq,
      if (identical(p_op, "eq")) p
    ),
    list(
      chisq_digits = chisq_digits,
      p_digits = p_digits
    )
  )
  recomp <- .propagate(
    fn = function(chisq, df) {
      stats::pchisq(chisq, df = df, lower.tail = FALSE)
    },
    inputs = list(
      chisq = interval_from_digits(chisq, chisq_digits, lo = 0, rounding = rounding),
      df = interval_from_digits(df, df_digits, rounding = rounding)
    )
  )
  .with_significance(recalc_result(
    "p = 1 - F_chisq(chisq; df)",
    p,
    reported_interval(p, p_digits, op = p_op, rounding = rounding),
    recomp
  ))
}
