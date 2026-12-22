#' Recalculate F from R^2, N, k
#'
#' Identity: \eqn{F = (R^2/k) / ((1-R^2)/(N-k-1))}. Composes with
#' \code{recalc_p_from_f()} to recover model p. Most common chain: paper omits
#' F but reports R^2, N, k.
#'
#' @param r2,n,k Numeric. Reported R^2, sample size, and number of
#'   predictors.
#' @param f Numeric. Reported F (optional).
#' @param r2_digits,n_digits,k_digits,f_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#'   \code{n_digits}, \code{k_digits} default to \code{Inf}: counts are exact.
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble.
#' @examples
#' recalc_f_from_r2(r2 = 0.41, n = 1923, k = 2, f = 665.4,
#'                  r2_digits = 2, f_digits = 1)
#' @family regression
#' @export
recalc_f_from_r2 <- function(
  r2,
  n,
  k,
  f = NULL,
  r2_digits = NULL,
  n_digits = Inf,
  k_digits = Inf,
  f_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_f_from_r2"))
  .validate_inputs()
  .need_digits(
    list(
      r2,
      f
    ),
    list(
      r2_digits = r2_digits,
      f_digits = f_digits
    )
  )
  recomp <- .propagate(
    fn = function(r2, n, k) (r2 / k) / ((1 - r2) / (n - k - 1)),
    inputs = list(
      r2 = interval_from_digits(r2, r2_digits, lo = 0, hi = 1, rounding = rounding),
      n = interval_from_digits(n, n_digits, rounding = rounding),
      k = interval_from_digits(k, k_digits, rounding = rounding)
    )
  )
  recalc_result(
    "B1: F = (R^2/k) / ((1-R^2)/(N-k-1))",
    f,
    reported_interval(f, f_digits, rounding = rounding),
    recomp
  )
}

#' Recalculate R^2 from F, N, k
#'
#' Identity: \eqn{R^2 = Fk / (Fk + N - k - 1)}.
#'
#' @param f,n,k Numeric. Reported F, sample size, and number of predictors.
#' @param r2 Numeric. Reported R^2 (optional).
#' @param f_digits,n_digits,k_digits,r2_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#'   \code{n_digits}, \code{k_digits} default to \code{Inf}: counts are exact.
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble.
#' @examples
#' recalc_r2_from_f(f = 665.4, n = 1923, k = 2, r2 = 0.41,
#'                  f_digits = 1, r2_digits = 2)
#' @family regression
#' @export
recalc_r2_from_f <- function(
  f,
  n,
  k,
  r2 = NULL,
  f_digits = NULL,
  n_digits = Inf,
  k_digits = Inf,
  r2_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_r2_from_f"))
  .validate_inputs()
  .need_digits(
    list(
      f,
      r2
    ),
    list(
      f_digits = f_digits,
      r2_digits = r2_digits
    )
  )
  recomp <- .propagate(
    fn = function(f, n, k) (f * k) / (f * k + (n - k - 1)),
    inputs = list(
      f = interval_from_digits(f, f_digits, lo = 0, rounding = rounding),
      n = interval_from_digits(n, n_digits, rounding = rounding),
      k = interval_from_digits(k, k_digits, rounding = rounding)
    )
  )
  recalc_result(
    "B1: R^2 = Fk / (Fk + N-k-1)",
    r2,
    reported_interval(r2, r2_digits, rounding = rounding),
    recomp
  )
}

#' Recalculate omnibus model p from F and df
#'
#' Identity: \eqn{p_\text{model} = 1 - F_F(F; k, N-k-1)}. Composes with
#' \code{recalc_f_from_r2()}: when F is not reported, recompute it from R^2
#' first, then call this function. See also \code{recalc_p_from_r2()} for
#' the chained version with rounding propagated across both stages.
#'
#' @param f,df1,df2 Numeric. Reported F and its numerator and denominator
#'   degrees of freedom.
#' @param p Numeric. Reported model p (optional).
#' @param p_op One of \code{"eq"}, \code{"lt"}, \code{"le"}, \code{"gt"},
#'   \code{"ge"}.
#' @param f_digits,df1_digits,df2_digits,p_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#'   \code{df1_digits}, \code{df2_digits} default to \code{Inf}: counts are exact.
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble.
#' @examples
#' recalc_p_from_f(f = 665.4, df1 = 2, df2 = 1920, f_digits = 1,
#'                 p = 0.001, p_op = "lt")
#' @family regression
#' @export
recalc_p_from_f <- function(
  f,
  df1,
  df2,
  p = NULL,
  p_op = "eq",
  f_digits = NULL,
  df1_digits = Inf,
  df2_digits = Inf,
  p_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_p_from_f"))
  .validate_inputs()
  .need_digits(
    list(
      f,
      if (identical(p_op, "eq")) p
    ),
    list(
      f_digits = f_digits,
      p_digits = p_digits
    )
  )
  recomp <- .propagate(
    fn = function(f, df1, df2) {
      stats::pf(f, df1 = df1, df2 = df2, lower.tail = FALSE)
    },
    inputs = list(
      f = interval_from_digits(f, f_digits, lo = 0, rounding = rounding),
      df1 = interval_from_digits(df1, df1_digits, rounding = rounding),
      df2 = interval_from_digits(df2, df2_digits, rounding = rounding)
    )
  )
  .with_significance(recalc_result(
    "B2: p_model = 1 - F_F(F; df1, df2)",
    p,
    reported_interval(p, p_digits, op = p_op, rounding = rounding),
    recomp
  ))
}

#' Recalculate adjusted R^2 from R^2, N, k
#'
#' Identity: \eqn{R^2_\text{adj} = 1 - (1 - R^2)(N-1)/(N-k-1)}. Also the
#' diagnostic for R^2 / adjusted R^2 label confusion; see
#' \code{diagnose_r2_label()}.
#'
#' @param r2,n,k Numeric. Reported R^2, sample size, and number of
#'   predictors.
#' @param adj_r2 Numeric. Reported adjusted R^2 (optional).
#' @param r2_digits,n_digits,k_digits,adj_r2_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#'   \code{n_digits}, \code{k_digits} default to \code{Inf}: counts are exact.
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble.
#' @examples
#' recalc_adj_r2(r2 = 0.41, n = 1923, k = 2, adj_r2 = 0.41,
#'               r2_digits = 2, adj_r2_digits = 2)
#' @family regression
#' @export
recalc_adj_r2 <- function(
  r2,
  n,
  k,
  adj_r2 = NULL,
  r2_digits = NULL,
  n_digits = Inf,
  k_digits = Inf,
  adj_r2_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_adj_r2"))
  .validate_inputs()
  .need_digits(
    list(
      r2,
      adj_r2
    ),
    list(
      r2_digits = r2_digits,
      adj_r2_digits = adj_r2_digits
    )
  )
  recomp <- .propagate(
    fn = function(r2, n, k) 1 - (1 - r2) * (n - 1) / (n - k - 1),
    inputs = list(
      r2 = interval_from_digits(r2, r2_digits, lo = 0, hi = 1, rounding = rounding),
      n = interval_from_digits(n, n_digits, rounding = rounding),
      k = interval_from_digits(k, k_digits, rounding = rounding)
    )
  )
  recalc_result(
    "B3: R^2_adj = 1 - (1-R^2)(N-1)/(N-k-1)",
    adj_r2,
    reported_interval(adj_r2, adj_r2_digits, rounding = rounding),
    recomp
  )
}

#' Recalculate R^2 from standardized betas and zero-order correlations
#'
#' Identity: \eqn{R^2 = \sum_i \beta_i r_{Yi}}. Inputs are vectors; rounding
#' is propagated by enumerating \eqn{2^{2k}} corner combinations.
#'
#' @param betas Numeric vector. Standardized regression coefficients.
#' @param r_y Numeric vector. Zero-order correlations with Y (same length as
#'   \code{betas}).
#' @param r2 Numeric. Reported model R^2 (optional).
#' @param betas_digits,r_y_digits,r2_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble.
#' @examples
#' recalc_r2_from_betas_corrs(betas = c(-0.39, 0.47),
#'                            r_y = c(-0.53, 0.61), r2 = 0.41,
#'                            betas_digits = 2, r_y_digits = 2,
#'                            r2_digits = 2)
#' @family regression
#' @export
recalc_r2_from_betas_corrs <- function(
  betas,
  r_y,
  r2 = NULL,
  betas_digits = NULL,
  r_y_digits = NULL,
  r2_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_r2_from_betas_corrs"))
  .validate_inputs(vector_ok = c("betas", "r_y"))
  .need_digits(
    list(
      betas,
      r_y,
      r2
    ),
    list(
      betas_digits = betas_digits,
      r_y_digits = r_y_digits,
      r2_digits = r2_digits
    )
  )
  .same_length(betas = betas, r_y = r_y)
  k <- length(betas)
  inputs <- c(
    setNames(
      .intervals(betas, betas_digits, rounding = rounding),
      paste0("b", seq_len(k))
    ),
    setNames(
      .intervals(r_y, r_y_digits, rounding = rounding),
      paste0("r", seq_len(k))
    )
  )
  fn <- function(...) {
    args <- list(...)
    bs <- unlist(args[paste0("b", seq_len(k))])
    rs <- unlist(args[paste0("r", seq_len(k))])
    sum(bs * rs)
  }
  recomp <- .propagate(fn, inputs)
  recalc_result(
    "B4: R^2 = sum_i beta_i * r_Yi",
    r2,
    reported_interval(r2, r2_digits, rounding = rounding),
    recomp
  )
}

#' Recalculate R^2 from a sequence of hierarchical Delta R^2 blocks
#'
#' Identity: \eqn{R^2_\text{full} = \sum_j \Delta R^2_j}. Holds by construction
#' in any hierarchical regression. Composes with \code{recalc_semipartial_r2_from_t()}:
#' each per-step Delta R^2 should also equal sr_i^2 for the predictor added that
#' step (when the step adds one predictor).
#'
#' @param delta_r2 Numeric vector. Delta R^2 for each block.
#' @param r2 Numeric. Reported full-model R^2 (optional).
#' @param delta_r2_digits,r2_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble.
#' @examples
#' recalc_r2_from_blocks(delta_r2 = c(0.18, 0.23), r2 = 0.41,
#'                       delta_r2_digits = 2, r2_digits = 2)
#' @family regression
#' @export
recalc_r2_from_blocks <- function(
  delta_r2,
  r2 = NULL,
  delta_r2_digits = NULL,
  r2_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_r2_from_blocks"))
  .validate_inputs(vector_ok = c("delta_r2"))
  .need_digits(
    list(
      delta_r2,
      r2
    ),
    list(
      delta_r2_digits = delta_r2_digits,
      r2_digits = r2_digits
    )
  )
  k <- length(delta_r2)
  inputs <- setNames(
    .intervals(delta_r2, delta_r2_digits, rounding = rounding),
    paste0("d", seq_len(k))
  )
  fn <- function(...) sum(unlist(list(...)))
  recomp <- .propagate(fn, inputs)
  recalc_result(
    "B5: R^2 = sum_j Delta R^2_j",
    r2,
    reported_interval(r2, r2_digits, rounding = rounding),
    recomp
  )
}
