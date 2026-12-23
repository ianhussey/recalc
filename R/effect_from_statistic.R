#' Recalculate Cohen's d from an independent-samples t and the group sizes
#'
#' For papers that report *t* and *d* but not the group means and SDs. If the means and SDs
#' are known, [recalc_independent_t_d()] checks more.
#'
#' @details
#' \deqn{d = t \sqrt{1/n_1 + 1/n_2}}{d = t sqrt(1/n1 + 1/n2)}
#'
#' This is exact for Student's *t* and the pooled SD, and with equal groups also for Welch's
#' *t* and the root mean of the two variances. The shortcut \eqn{2t / \sqrt{df}} is
#' tried too, as a niche choice.
#'
#' **Unequal groups.** With Welch's *t*, or with the root mean of the variances, *d* depends on
#' how much the two SDs differ, which *t* does not show. A *d* that fits
#' only for some ratio of the SDs is therefore "not judged". Set `test = "student"` if the
#' paper says that it used Student's *t* and the pooled SD: such a *d* is then
#' inconsistent.
#'
#' **Glass's delta** cannot be checked here, because *t* does not determine it. Use
#' [recalc_paired_d()] for a paired or one-sample *t*.
#'
#' The CI of *d* is not checked yet; see [recalc_paired_d()].
#'
#' @param t Reported *t*.
#' @param n1,n2 Group sizes. Exact.
#' @param d Reported Cohen's *d* or Hedges' *g* (optional).
#' @param test `NULL` (default) if it is not known whether the test was Student's, or
#'   `"student"`.
#' @param t_digits,d_digits Decimal places of each. Required for each value given.
#' @param hedges_correction Corrections to try: `"none"`, `"approx"`, `"exact"`, or `NULL`
#'   (default) for all of them.
#' @param software Optional: the software the paper used; see [recalc_choices()].
#' @param rounding See [recalc_rounding].
#' @return One-row tibble with the standard columns (see [recalc]).
#' @family test statistics
#' @examples
#' recalc_d_from_t(t = 2.68, n1 = 50, n2 = 48, d = 0.54, t_digits = 2, d_digits = 2)
#' @export
recalc_d_from_t <- function(
  t,
  n1,
  n2,
  d = NULL,
  test = NULL,
  t_digits = NULL,
  d_digits = NULL,
  hedges_correction = NULL,
  software = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_d_from_t"))
  .validate_inputs()
  if (!is.null(test)) test <- match.arg(test, "student")
  if (any(c(n1, n2) != round(c(n1, n2))) || n1 + n2 < 3) {
    stop("`n1` and `n2` must be whole numbers, 3 or more in total.", call. = FALSE)
  }
  .need_digits(list(t, d), list(t_digits = t_digits, d_digits = d_digits))
  set <- .set_by_user(list(hedges_correction = hedges_correction), "hedges_correction")
  software <- .match_software(software)
  corrections <- .all_or(hedges_correction, c("none", "approx", "exact"))
  t_int <- interval_from_digits(t, t_digits, rounding = rounding)
  d_int <- reported_interval(d, d_digits, rounding = rounding)
  df <- n1 + n2 - 2
  unit <- sqrt(1 / n1 + 1 / n2)
  factors <- vapply(corrections, function(h) .hedges_J(df, h), numeric(1))
  factors <- factors[!is.na(factors)]
  possible <- list(list(formula = "pooled_df", d = t_int * unit),
                   list(formula = "from_t", d = t_int * 2 / sqrt(df)))
  row <- .effect_row("d from t", possible, factors, d, d_int, "Cohen's d", software, set)
  if (is.null(test) && n1 != n2 && row$consistent %in% FALSE) {
    unequal <- .size_range(t_int) * .unequal_sd_factors(n1, n2) * range(factors)
    if (.overlaps(.size_range(d_int), unequal)) {
      row$consistent <- NA
      row$verdict <- .not_judged
      row$matched_by <- "could fit if the SDs differ and the test or d allows for it"
      row$last_digits_off <- NA_real_
    }
  }
  row
}

# Internal: the smallest and largest |d / t| over every ratio of the SDs, for each pair of
# Student's or Welch's t and the pooled SD or root mean of the variances. Each squared
# ratio is a weighted mean over the two variances, so its limits are where one is 0.
.unequal_sd_factors <- function(n1, n2) {
  w <- c(n1 - 1, n2 - 1) / (n1 + n2 - 2)
  se <- list(student = w * (1 / n1 + 1 / n2), welch = c(1 / n1, 1 / n2))
  sd <- list(pooled = w, average = c(0.5, 0.5))
  out <- unlist(lapply(se, function(a) lapply(sd, function(b) {
    ratio <- sqrt(a / b)
    ratio[is.finite(ratio)]
  })))
  range(out)
}

#' Recalculate Cramer's V, or phi, from a chi-squared statistic
#'
#' For papers that report chi-squared, N and an effect size, but not the counts.
#'
#' @details
#' \deqn{V = \sqrt{\frac{\chi^2}{N (\min(rows, cols) - 1)}}}{V = sqrt(chi2 / (N (min(rows, cols) - 1)))}
#'
#' In a 2x2 table this is the size of phi. The version with a bias correction (Bergsma,
#' 2013), which \pkg{effectsize} gives by default, is tried as a niche choice.
#'
#' **Yates' correction.** Software usually calculates V from the uncorrected chi-squared, also when the
#' paper reports the one with Yates' correction. V is then larger than the reported
#' chi-squared gives, by at least \eqn{2/N}. For a 2x2 table such a V is "not judged". Set
#' `yates = FALSE` if the paper says that it used no correction.
#'
#' `chi2` must be a Pearson chi-squared. V from a likelihood-ratio chi-squared differs a little.
#'
#' @param chi2 Reported chi-squared statistic.
#' @param n Total number of people in the table. Exact.
#' @param n_rows,n_cols Size of the table. Both 2 by default.
#' @param v Reported Cramer's V, phi or Cohen's *w* of a 2x2 table (optional). The sign is
#'   ignored.
#' @param yates `NULL` (default) if it is not known whether `chi2` has Yates' correction, or
#'   `FALSE`.
#' @param v_formulas Formulas to try: `"plain"`, `"bias_corrected"`, or `NULL` (default)
#'   for both.
#' @param chi2_digits,v_digits Decimal places of each. Required for each value given.
#' @param software Optional: the software the paper used; see [recalc_choices()].
#' @param rounding See [recalc_rounding].
#' @return One-row tibble with the standard columns (see [recalc]).
#' @references
#' Bergsma, W. (2013). A bias-correction for Cramér's V and Tschuprow's T. *Journal of the
#' Korean Statistical Society, 42*(3), 323-328. \doi{10.1016/j.jkss.2012.10.002}
#' @family test statistics
#' @examples
#' recalc_v_from_chisq(chi2 = 9.42, n = 150, v = 0.25, chi2_digits = 2, v_digits = 2)
#' recalc_v_from_chisq(chi2 = 12.8, n = 210, n_rows = 3, n_cols = 4, v = 0.17,
#'                     chi2_digits = 1, v_digits = 2)
#' @export
recalc_v_from_chisq <- function(
  chi2,
  n,
  n_rows = 2,
  n_cols = 2,
  v = NULL,
  yates = NULL,
  v_formulas = NULL,
  chi2_digits = NULL,
  v_digits = NULL,
  software = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_v_from_chisq"))
  .validate_inputs()
  if (n_rows < 2 || n_cols < 2) {
    stop("`n_rows` and `n_cols` must be 2 or more.", call. = FALSE)
  }
  if (!is.null(yates) && !identical(yates, FALSE)) {
    stop("`yates` must be NULL or FALSE. V does not follow from a chi-squared with ",
         "Yates' correction.", call. = FALSE)
  }
  .need_digits(list(chi2, v), list(chi2_digits = chi2_digits, v_digits = v_digits))
  set <- .set_by_user(list(v_formulas = v_formulas), "v_formulas")
  software <- .match_software(software)
  formulas <- .all_or(v_formulas, c("plain", "bias_corrected"))
  chi2_int <- interval_from_digits(chi2, chi2_digits, lo = 0, rounding = rounding)
  size <- if (is.null(v)) NULL else abs(v)
  v_int <- reported_interval(size, v_digits, rounding = rounding)
  # both rise with chi-squared
  value <- function(formula, chi2) {
    if (formula == "plain") return(pmin(sqrt(chi2 / n / (min(n_rows, n_cols) - 1)), 1))
    phi2 <- pmax(chi2 / n - (n_rows - 1) * (n_cols - 1) / (n - 1), 0)
    k <- c(n_rows, n_cols)
    k <- k - (k - 1)^2 / (n - 1)
    pmin(sqrt(phi2 / (min(k) - 1)), 1)
  }
  ranges <- lapply(formulas, value, chi2 = chi2_int)
  fits <- vapply(ranges, function(x) !anyNA(v_int) && .overlaps(x, v_int), logical(1))
  row <- .standard_row("Cramer's V from chi-squared", size, v_int, min(unlist(ranges)),
                       max(unlist(ranges)), if (anyNA(v_int)) NA else any(fits))
  if (anyNA(v_int)) return(row)
  row <- .with_verdict(row, .judge(formulas, "v_formula", "Cramer's V", fits, any(fits),
                                   software, set))
  row <- .distance_to(row, ranges)
  if (!any(fits) && is.null(yates) && n_rows == 2 && n_cols == 2 && "plain" %in% formulas &&
        .at_least(v_int[2], if (chi2_int[1] > 0) value("plain", chi2_int[1]) + 2 / n else 0)) {
    row$consistent <- NA
    row$verdict <- .not_judged
    row$matched_by <- "could fit if chi-squared has Yates' correction and V does not"
    row$last_digits_off <- NA_real_
  }
  row
}
