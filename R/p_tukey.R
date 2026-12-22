#' Recalculate a Tukey-adjusted p-value from t (or z)
#'
#' Pairwise comparisons after an ANOVA or a mixed model are often reported with
#' an ordinary t or z but a p-value adjusted by Tukey's method, for example by
#' the emmeans package, where this is the default. Such a p does not fit
#' [recalc_p_from_t_df()]. This check recalculates it from the studentised range
#' distribution: \eqn{p = P(Q_{k, \text{df}} > \sqrt{2}\,|t|)}, where \eqn{k} is
#' the number of means that were compared with each other.
#'
#' A p that fits shows that Tukey's method can explain it, not that it was used.
#' If the paper does not say how many means there were, do not simply try
#' several: with enough of them, one will often fit by chance.
#'
#' Tukey's method is only for all pairwise comparisons within one set of means.
#' With groups of unequal size, this is the Tukey-Kramer method. Some software
#' (such as multcomp in R) then uses the multivariate t distribution instead, by
#' simulation, and its p-values can differ slightly.
#'
#' @section Precision:
#' [stats::ptukey()] is an approximation. The recalculated range is widened by
#' somewhat more than the largest error found when it was compared with direct
#' integration (2 to 12 means): .001 if df is below 5, .00005 if it is higher, and
#' .00000001 for `df = Inf`. Below 2 degrees of freedom it gives no value, and
#' `consistent` is `NA`.
#'
#' @param t,df Numeric. Reported t of the comparison and its degrees of freedom.
#'   For a z, give it as `t`, with `df = Inf`.
#' @param n_means Integer. Number of means that were compared with each other,
#'   not the number of comparisons: three means have three pairwise comparisons,
#'   but four have six.
#' @param p Numeric. Reported p (optional).
#' @param p_op One of `"eq"`, `"lt"`, `"le"`, `"gt"`, `"ge"`.
#' @param t_digits,df_digits,p_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#'   `df_digits` defaults to `Inf`: counts are exact.
#' @param rounding How the reported values were rounded; see [recalc_rounding].
#' @return One-row tibble.
#' @examples
#' # z = -2.69, p = .02 for one of three means: p is .007 without adjustment
#' recalc_p_from_t_tukey(t = -2.69, df = Inf, n_means = 3, t_digits = 2,
#'                       p = 0.02, p_digits = 2)
#' recalc_p_from_t_df(t = -2.69, df = Inf, t_digits = 2, p = 0.02, p_digits = 2)
#' @family regression
#' @export
recalc_p_from_t_tukey <- function(
  t,
  df,
  n_means,
  p = NULL,
  p_op = "eq",
  t_digits = NULL,
  df_digits = Inf,
  p_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_p_from_t_tukey"))
  .validate_inputs()
  if (!is.numeric(n_means) || !isTRUE(n_means >= 2 & n_means %% 1 == 0)) {
    stop("`n_means` must be a whole number of 2 or more.", call. = FALSE)
  }
  .need_digits(
    list(
      t,
      if (identical(p_op, "eq")) p
    ),
    list(
      t_digits = t_digits,
      p_digits = p_digits
    )
  )
  df_int <- interval_from_digits(df, df_digits, rounding = rounding)
  recomp <- .propagate(
    # ptukey() warns when it returns NaN, below 2 degrees of freedom
    fn = function(t, df) {
      suppressWarnings(stats::ptukey(
        sqrt(2) * abs(t), nmeans = n_means, df = df, lower.tail = FALSE
      ))
    },
    inputs = list(
      t = .with_zero(interval_from_digits(t, t_digits, rounding = rounding)),
      df = df_int
    )
  )
  # p falls steadily in |t|, and in df, so the corners are the exact range, and
  # only the error of ptukey() has to be allowed for.
  error <- if (is.na(df_int[1])) {
    NA_real_
  } else if (df_int[1] < 5) {
    1e-3
  } else if (is.finite(df_int[1])) {
    5e-5
  } else {
    1e-8
  }
  recomp <- c(
    lower = max(recomp[["lower"]] - error, 0),
    upper = min(recomp[["upper"]] + error, 1)
  )
  .with_significance(recalc_result(
    paste0("Tukey: p = P(Q > sqrt(2)|t|), ", n_means, " means"),
    p,
    reported_interval(p, p_digits, op = p_op, rounding = rounding),
    recomp
  ))
}
