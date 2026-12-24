#' Recalculate t from a coefficient and its standard error
#'
#' Identity: \eqn{t_i = b_i / \text{SE}_i}. Catches transcription errors and
#' sign flips. Composes with \code{recalc_p_from_t_df()} to recover p.
#'
#' @param b,se Numeric. Reported unstandardised coefficient and its standard
#'   error.
#' @param t Numeric. Reported t (optional).
#' @param b_digits,se_digits,t_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble.
#' @examples
#' recalc_t_from_b_se(b = -5.34, se = 0.56, t = -9.56,
#'                    b_digits = 2, se_digits = 2, t_digits = 2)
#' @family regression
#' @export
recalc_t_from_b_se <- function(
  b,
  se,
  t = NULL,
  b_digits = NULL,
  se_digits = NULL,
  t_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_t_from_b_se"))
  .validate_inputs()
  .need_digits(
    list(
      b,
      se,
      t
    ),
    list(
      b_digits = b_digits,
      se_digits = se_digits,
      t_digits = t_digits
    )
  )
  recomp <- .propagate(
    fn = function(b, se) b / se,
    inputs = list(
      b = interval_from_digits(b, b_digits, rounding = rounding),
      se = interval_from_digits(se, se_digits, lo = 0, rounding = rounding)
    ),
    na.rm = TRUE
  )
  recalc_result(
    "A1: t = b / SE",
    t,
    reported_interval(t, t_digits, rounding = rounding),
    recomp
  )
}

#' Recalculate a coefficient p from its t and residual df
#'
#' Identity: \eqn{p_i = 2(1 - F_t(|t_i|; \text{df}))}. Use
#' \code{p_op = "lt"} for reports of the form \code{p < .001}. Composes with
#' \code{recalc_t_from_b_se()} to recover t first if only b and SE are reported.
#'
#' @param t,df Numeric. Reported t and its degrees of freedom.
#' @param p Numeric. Reported p (optional).
#' @param p_op One of \code{"eq"}, \code{"lt"}, \code{"le"}, \code{"gt"},
#'   \code{"ge"}.
#' @param alternative \code{"two.sided"} (default) or \code{"one.sided"}
#'   (p from |t| in one tail). A two-sided p that would fit only a one-tailed
#'   test is inconsistent, and its \code{verdict} says so.
#' @param t_digits,df_digits,p_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#'   \code{df_digits} defaults to \code{Inf}: counts are exact.
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble.
#' @examples
#' recalc_p_from_t_df(t = -9.56, df = 30, t_digits = 2,
#'                    p = 0.001, p_op = "lt")
#' recalc_p_from_t_df(t = 2.10, df = 48, t_digits = 2,
#'                    p = 0.041, p_digits = 3)
#' @family regression
#' @export
recalc_p_from_t_df <- function(
  t,
  df,
  p = NULL,
  p_op = "eq",
  alternative = "two.sided",
  t_digits = NULL,
  df_digits = Inf,
  p_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_p_from_t_df"))
  .validate_inputs()
  two_sided <- .match_tails(alternative)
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
  inputs <- list(
    t = .with_zero(interval_from_digits(t, t_digits, rounding = rounding)),
    df = interval_from_digits(df, df_digits, rounding = rounding)
  )
  p_int <- reported_interval(p, p_digits, op = p_op, rounding = rounding)
  result <- function(fn) {
    recalc_result("A2: p = 2(1 - F_t(|t|, df))", p, p_int, .propagate(fn, inputs))
  }
  .with_significance(.p_by_tails(
    result,
    upper = function(t, df) stats::pt(abs(t), df = df, lower.tail = FALSE),
    lower = function(t, df) stats::pt(abs(t), df = df),
    two_sided = two_sided
  ))
}

#' Recalculate a Wald CI from b, SE, and df
#'
#' Identity: \eqn{\text{CI}_{1-\alpha} = b_i \pm t_{1-\alpha/2, \text{df}} \cdot \text{SE}_i}.
#' Useful in reverse: when SE is missing, \code{recalc_se_from_ci()} recovers
#' it from the CI, which then feeds \code{recalc_t_from_b_se()} and
#' \code{recalc_p_from_t_df()}.
#'
#' @param b,se,df Numeric. Reported unstandardised coefficient, its
#'   standard error, and the residual degrees of freedom.
#' @param conf_level Numeric. Confidence level of the CI. Default 0.95.
#' @param ci Optional length-2 numeric \code{c(lower, upper)}.
#' @param b_digits,se_digits,df_digits,ci_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#'   \code{ci_digits} takes one number for both limits, or one for each.
#'   \code{df_digits} defaults to \code{Inf}: counts are exact.
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return Two-row tibble, one row per bound. If the t distribution does not
#'   reproduce the CI but \eqn{b \pm z \times SE} (such as \eqn{b \pm 1.96 SE}, with
#'   \eqn{z} in full or rounded to 2 or 3 decimals) gives both bounds, the rows show that range and their \code{verdict} is
#'   \code{"consistent but niche choices"}. For a CI that is known to use z, give
#'   \code{df = Inf}.
#' @examples
#' recalc_ci_from_b_se(b = -5.34, se = 0.56, df = 30,
#'                     ci = c(-6.49, -4.20),
#'                     b_digits = 2, se_digits = 2, ci_digits = 2)
#' @family regression
#' @export
recalc_ci_from_b_se <- function(
  b,
  se,
  df,
  conf_level = 0.95,
  ci = NULL,
  b_digits = NULL,
  se_digits = NULL,
  df_digits = Inf,
  ci_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_ci_from_b_se"))
  .validate_inputs(vector_ok = c("ci"))
  .need_digits(
    list(
      b,
      se,
      ci
    ),
    list(
      b_digits = b_digits,
      se_digits = se_digits,
      ci_digits = ci_digits
    )
  )
  .validate_conf_level(conf_level)
  alpha <- 1 - conf_level
  fn_lower <- function(b, se, df) b - stats::qt(1 - alpha / 2, df) * se
  fn_upper <- function(b, se, df) b + stats::qt(1 - alpha / 2, df) * se
  inputs <- list(
    b = interval_from_digits(b, b_digits, rounding = rounding),
    se = interval_from_digits(se, se_digits, lo = 0, rounding = rounding),
    df = interval_from_digits(df, df_digits, rounding = rounding)
  )
  rows <- .ci_rows(ci, ci_digits, rounding, .propagate(fn_lower, inputs),
                   .propagate(fn_upper, inputs))
  if (any(rows$consistent %in% FALSE)) {
    # b +/- 1.96 SE, a common shortcut and what large-sample methods use. The
    # rounding of z itself matters for coefficients with many digits.
    for (z in .z_values(conf_level)) {
      normal <- .ci_rows(
        ci, ci_digits, rounding,
        .propagate(function(b, se) b - z * se, inputs[c("b", "se")]),
        .propagate(function(b, se) b + z * se, inputs[c("b", "se")])
      )
      if (all(normal$consistent %in% TRUE)) {
        normal$verdict <- .niche_verdict
        normal$matched_by <- .z_label(z, conf_level, inputs$df)
        return(normal)
      }
    }
  }
  rows
}

# Internal: the rows for the lower and upper bound of a coefficient's CI.
.ci_rows <- function(ci, ci_digits, rounding, rec_lo, rec_hi) {
  ci_digits <- .digits_each(ci_digits, 2L, "ci_digits")
  dplyr::bind_rows(
    recalc_result(
      "A3: CI lower = b - t_crit SE",
      if (is.null(ci)) NULL else ci[1],
      reported_interval(
        if (is.null(ci)) NULL else ci[1],
        ci_digits[1],
        rounding = rounding
      ),
      rec_lo
    ),
    recalc_result(
      "A3: CI upper = b + t_crit SE",
      if (is.null(ci)) NULL else ci[2],
      reported_interval(
        if (is.null(ci)) NULL else ci[2],
        ci_digits[2],
        rounding = rounding
      ),
      rec_hi
    )
  )
}

#' Recalculate beta from an unstandardized coefficient and SDs
#'
#' Identity: \eqn{\beta_i = b_i \cdot \text{SD}_{X_i} / \text{SD}_Y}. The
#' diagnostic for b/beta label confusion; see \code{diagnose_beta_label()}.
#'
#' @param b,sd_x,sd_y Numeric. Reported unstandardised coefficient, SD of
#'   the predictor, and SD of the outcome.
#' @param beta Numeric. Reported standardised coefficient (optional).
#' @param b_digits,sd_x_digits,sd_y_digits,beta_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble.
#' @examples
#' recalc_beta_from_b(b = -5.34, sd_x = 0.98, sd_y = 6.03, beta = -0.87,
#'                    b_digits = 2, sd_x_digits = 2, sd_y_digits = 2,
#'                    beta_digits = 2)
#' @family regression
#' @export
recalc_beta_from_b <- function(
  b,
  sd_x,
  sd_y,
  beta = NULL,
  b_digits = NULL,
  sd_x_digits = NULL,
  sd_y_digits = NULL,
  beta_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_beta_from_b"))
  .validate_inputs()
  .need_digits(
    list(
      b,
      sd_x,
      sd_y,
      beta
    ),
    list(
      b_digits = b_digits,
      sd_x_digits = sd_x_digits,
      sd_y_digits = sd_y_digits,
      beta_digits = beta_digits
    )
  )
  recomp <- .propagate(
    fn = function(b, sd_x, sd_y) b * sd_x / sd_y,
    inputs = list(
      b = interval_from_digits(b, b_digits, rounding = rounding),
      sd_x = interval_from_digits(sd_x, sd_x_digits, lo = 0, rounding = rounding),
      sd_y = interval_from_digits(sd_y, sd_y_digits, lo = 0, rounding = rounding)
    ),
    na.rm = TRUE
  )
  recalc_result(
    "A4: beta = b * SD_X / SD_Y",
    beta,
    reported_interval(beta, beta_digits, rounding = rounding),
    recomp
  )
}

#' Upper bound on |t| from standardized beta, R^2, N, k
#'
#' Identity: \eqn{|t_i| \leq |\beta_i| \sqrt{(N-k-1)/(1-R^2)}}, achieved at
#' \eqn{\text{VIF}_i = 1}. A reported |t| above this bound is incompatible with
#' the reported beta, R^2, N, and k.
#'
#' @param beta,r2,n,k Numeric. Reported standardised coefficient, model R^2,
#'   sample size, and number of predictors.
#' @param t Numeric. Reported t (compared in absolute value).
#' @param beta_digits,r2_digits,n_digits,k_digits,t_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#'   \code{n_digits}, \code{k_digits} default to \code{Inf}: counts are exact.
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble. \code{consistent} is TRUE iff |reported t| does not
#'   exceed the upper bound on |t|.
#' @examples
#' recalc_t_bound_from_beta(beta = 0.30, r2 = 0.20, n = 200, k = 3, t = 4.20,
#'                          beta_digits = 2, r2_digits = 2, t_digits = 2)
#' @family regression
#' @export
recalc_t_bound_from_beta <- function(
  beta,
  r2,
  n,
  k,
  t = NULL,
  beta_digits = NULL,
  r2_digits = NULL,
  n_digits = Inf,
  k_digits = Inf,
  t_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_t_bound_from_beta"))
  .validate_inputs()
  .need_digits(
    list(
      beta,
      r2,
      t
    ),
    list(
      beta_digits = beta_digits,
      r2_digits = r2_digits,
      t_digits = t_digits
    )
  )
  recomp <- .propagate(
    fn = function(beta, r2, n, k) abs(beta) * sqrt((n - k - 1) / (1 - r2)),
    inputs = list(
      beta = .with_zero(interval_from_digits(beta, beta_digits, rounding = rounding)),
      r2 = interval_from_digits(r2, r2_digits, lo = 0, hi = 1, rounding = rounding),
      n = interval_from_digits(n, n_digits, rounding = rounding),
      k = interval_from_digits(k, k_digits, rounding = rounding)
    ),
    na.rm = TRUE
  )
  abs_t <- if (is.null(t)) NULL else abs(t)
  t_int <- reported_interval(abs_t, t_digits, rounding = rounding)
  out <- recalc_result(
    "A6 bound: |t| <= |beta| sqrt((N-k-1)/(1-R^2))",
    abs_t,
    t_int,
    recomp
  )
  if (!is.null(t)) {
    out <- .set_consistent(out, unname(.at_least(recomp[["upper"]], t_int[1])))
  }
  out
}

#' Recalculate squared semipartial (= Delta R^2) from t, R^2, df
#'
#' Identity: \eqn{\text{sr}_i^2 = t_i^2 (1 - R^2) / \text{df}}. The squared
#' semipartial equals Delta R^2 for adding X_i to the model. Useful in
#' hierarchical regressions that report per-step Delta R^2.
#'
#' @param t,r2,df Numeric. Reported t of the coefficient, model R^2, and
#'   residual degrees of freedom.
#' @param sr2 Numeric. Reported squared semipartial (optional).
#' @param t_digits,r2_digits,df_digits,sr2_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#'   \code{df_digits} defaults to \code{Inf}: counts are exact.
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble.
#' @examples
#' recalc_semipartial_r2_from_t(t = 3.50, r2 = 0.40, df = 200, sr2 = 0.037,
#'                              t_digits = 2, r2_digits = 2, sr2_digits = 3)
#' @family regression
#' @export
recalc_semipartial_r2_from_t <- function(
  t,
  r2,
  df,
  sr2 = NULL,
  t_digits = NULL,
  r2_digits = NULL,
  df_digits = Inf,
  sr2_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_semipartial_r2_from_t"))
  .validate_inputs()
  .need_digits(
    list(
      t,
      r2,
      sr2
    ),
    list(
      t_digits = t_digits,
      r2_digits = r2_digits,
      sr2_digits = sr2_digits
    )
  )
  recomp <- .propagate(
    fn = function(t, r2, df) t^2 * (1 - r2) / df,
    inputs = list(
      t = .with_zero(interval_from_digits(t, t_digits, rounding = rounding)),
      r2 = interval_from_digits(r2, r2_digits, lo = 0, hi = 1, rounding = rounding),
      df = interval_from_digits(df, df_digits, rounding = rounding)
    )
  )
  recalc_result(
    "A8: sr_i^2 = t_i^2 (1 - R^2) / df",
    sr2,
    reported_interval(sr2, sr2_digits, rounding = rounding),
    recomp
  )
}
