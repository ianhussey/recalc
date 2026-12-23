#' Two derivations of r_12 from k = 2 standardized normal equations
#'
#' For an internally consistent OLS fit the two derivations of r_12 must agree:
#' \eqn{r_{12} = (r_{Y1} - \beta_1)/\beta_2 = (r_{Y2} - \beta_2)/\beta_1}.
#' Composes with \code{recalc_betas_from_corrs_k2()}: if Table 1 reports r_12,
#' the same value should also satisfy B4 via C2's closed form.
#'
#' @param beta1,beta2 Numeric. Standardized regression coefficients.
#' @param r_y1,r_y2 Numeric. Zero-order correlations with Y.
#' @param beta1_digits,beta2_digits,r_y1_digits,r_y2_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return Two-row tibble: one row per derivation of r_12. The second row uses
#'   the first derivation's interval as its reference to show whether both
#'   derivations agree. A row is also inconsistent if its r_12 cannot lie
#'   between -1 and 1.
#' @examples
#' recalc_r12_from_betas_corrs(beta1 = -0.39, beta2 = 0.47,
#'                             r_y1 = -0.53, r_y2 = 0.61,
#'                             beta1_digits = 2, beta2_digits = 2,
#'                             r_y1_digits = 2, r_y2_digits = 2)
#' @family regression
#' @export
recalc_r12_from_betas_corrs <- function(
  beta1,
  beta2,
  r_y1,
  r_y2,
  beta1_digits = NULL,
  beta2_digits = NULL,
  r_y1_digits = NULL,
  r_y2_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_r12_from_betas_corrs"))
  .validate_inputs()
  .need_digits(
    list(
      beta1,
      beta2,
      r_y1,
      r_y2
    ),
    list(
      beta1_digits = beta1_digits,
      beta2_digits = beta2_digits,
      r_y1_digits = r_y1_digits,
      r_y2_digits = r_y2_digits
    )
  )
  inputs <- list(
    beta1 = interval_from_digits(beta1, beta1_digits, rounding = rounding),
    beta2 = interval_from_digits(beta2, beta2_digits, rounding = rounding),
    r_y1 = interval_from_digits(r_y1, r_y1_digits, rounding = rounding),
    r_y2 = interval_from_digits(r_y2, r_y2_digits, rounding = rounding)
  )
  # The identity divides by a beta. When that beta could be 0, r_12 can take any
  # value, however large, so the corners say nothing: the range is unbounded.
  implied_r12 <- function(fn, divisor) {
    if (inputs[[divisor]][1] <= 0 && inputs[[divisor]][2] >= 0) {
      return(c(lower = -Inf, upper = Inf))
    }
    .propagate(fn, inputs)
  }
  recomp1 <- implied_r12(
    function(beta1, beta2, r_y1, r_y2) (r_y1 - beta1) / beta2,
    "beta2"
  )
  recomp2 <- implied_r12(
    function(beta1, beta2, r_y1, r_y2) (r_y2 - beta2) / beta1,
    "beta1"
  )
  # a derivation that gives no value between -1 and 1 is inconsistent on its own
  out <- list(
    recalc_result(
      "C1: r_12 = (r_Y1 - beta_1)/beta_2",
      NULL,
      c(NA_real_, NA_real_),
      recomp1
    ),
    recalc_result(
      "C1: r_12 = (r_Y2 - beta_2)/beta_1",
      NA_real_,
      c(recomp1[["lower"]], recomp1[["upper"]]),
      recomp2
    )
  )
  out <- Map(function(row, implied) {
    possible <- .at_least(implied[["upper"]], -1) &&
      .at_least(1, implied[["lower"]])
    if (possible %in% FALSE) .set_consistent(row, FALSE) else row
  }, out, list(recomp1, recomp2))
  dplyr::bind_rows(out)
}

#' Recalculate k = 2 standardized betas from the three correlations
#'
#' Closed-form solution for a k = 2 OLS regression:
#' \eqn{\beta_1 = (r_{Y1} - r_{12} r_{Y2}) / (1 - r_{12}^2)},
#' \eqn{\beta_2 = (r_{Y2} - r_{12} r_{Y1}) / (1 - r_{12}^2)}.
#' Hard cross-check between Table 1 (correlation matrix) and Table 2
#' (regression table) for any k = 2 paper.
#'
#' @param r_y1,r_y2 Numeric. Zero-order correlations with Y.
#' @param r_12 Numeric. Predictor inter-correlation.
#' @param betas Optional length-2 numeric. Reported standardized betas.
#' @param r_y1_digits,r_y2_digits,r_12_digits,betas_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#'   \code{betas_digits} takes one number for both, or one per beta.
#' @return Three-row tibble: one row per beta, and one that compares r_12 with
#'   the values it can have given r_y1 and r_y2 (three correlations from one
#'   sample limit each other). Correlations that use different cases (pairwise
#'   deletion) can break that limit without any error in the paper.
#' @examples
#' recalc_betas_from_corrs_k2(r_y1 = -0.53, r_y2 = 0.61, r_12 = -0.45,
#'                            betas = c(-0.39, 0.47),
#'                            r_y1_digits = 2, r_y2_digits = 2,
#'                            r_12_digits = 2, betas_digits = 2)
#' @family regression
#' @export
recalc_betas_from_corrs_k2 <- function(
  r_y1,
  r_y2,
  r_12,
  betas = NULL,
  r_y1_digits = NULL,
  r_y2_digits = NULL,
  r_12_digits = NULL,
  betas_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_betas_from_corrs_k2"))
  .validate_inputs(vector_ok = c("betas"))
  .need_digits(
    list(
      r_y1,
      r_y2,
      r_12,
      betas
    ),
    list(
      r_y1_digits = r_y1_digits,
      r_y2_digits = r_y2_digits,
      r_12_digits = r_12_digits,
      betas_digits = betas_digits
    )
  )
  inputs <- list(
    r_y1 = interval_from_digits(r_y1, r_y1_digits, lo = -1, hi = 1, rounding = rounding),
    r_y2 = interval_from_digits(r_y2, r_y2_digits, lo = -1, hi = 1, rounding = rounding),
    r_12 = interval_from_digits(r_12, r_12_digits, lo = -1, hi = 1, rounding = rounding)
  )
  rec1 <- .propagate(
    fn = function(r_y1, r_y2, r_12) (r_y1 - r_12 * r_y2) / (1 - r_12^2),
    inputs = inputs,
    na.rm = TRUE
  )
  rec2 <- .propagate(
    fn = function(r_y1, r_y2, r_12) (r_y2 - r_12 * r_y1) / (1 - r_12^2),
    inputs = inputs,
    na.rm = TRUE
  )
  # r_12 lies within r_Y1 r_Y2 -/+ sqrt((1 - r_Y1^2)(1 - r_Y2^2))
  possible <- function(side) {
    fn <- function(r_y1, r_y2) {
      r_y1 * r_y2 + side * sqrt(pmax(0, (1 - r_y1^2) * (1 - r_y2^2)))
    }
    .search_box(
      .propagate(fn, inputs[c("r_y1", "r_y2")]), c(side, side), fn,
      inputs[c("r_y1", "r_y2")]
    )
  }
  dplyr::bind_rows(
    recalc_result(
      "C2: beta_1 = (r_Y1 - r_12 r_Y2)/(1 - r_12^2)",
      if (is.null(betas)) NULL else betas[1],
      reported_interval(
        if (is.null(betas)) NULL else betas[1],
        .digits_each(betas_digits, 2L, "betas_digits")[1],
        rounding = rounding
      ),
      rec1
    ),
    recalc_result(
      "C2: beta_2 = (r_Y2 - r_12 r_Y1)/(1 - r_12^2)",
      if (is.null(betas)) NULL else betas[2],
      reported_interval(
        if (is.null(betas)) NULL else betas[2],
        .digits_each(betas_digits, 2L, "betas_digits")[2],
        rounding = rounding
      ),
      rec2
    ),
    recalc_result(
      "C2: r_12 possible given r_Y1 and r_Y2",
      r_12,
      reported_interval(r_12, r_12_digits, rounding = rounding),
      c(lower = possible(-1)[["lower"]], upper = possible(1)[["upper"]])
    )
  )
}

#' Lower bound on R^2 from zero-order correlations
#'
#' Identity: \eqn{R^2_\text{full} \geq \max_i r_{Yi}^2}. A reported full-model
#' R^2 below this floor is impossible. Cheap, one-sided, and applicable
#' whenever a correlation table reports correlations of predictors with Y.
#'
#' @param r_y Numeric vector. Zero-order correlations with Y.
#' @param r2 Numeric. Reported model R^2 (optional).
#' @param r_y_digits,r2_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble.
#' @examples
#' recalc_r2_floor_from_correlations(r_y = c(-0.53, 0.61), r2 = 0.41,
#'                                   r_y_digits = 2, r2_digits = 2)
#' @family regression
#' @export
recalc_r2_floor_from_correlations <- function(
  r_y,
  r2 = NULL,
  r_y_digits = NULL,
  r2_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_r2_floor_from_correlations"))
  .validate_inputs(vector_ok = c("r_y"))
  .need_digits(
    list(
      r_y,
      r2
    ),
    list(
      r_y_digits = r_y_digits,
      r2_digits = r2_digits
    )
  )
  .need_at_least(length(r_y), 1L, "correlations with Y")
  # Each r^2 is smallest at the end of its interval closer to 0, or at 0, and
  # largest at the end further from 0. So the limits of max r^2 follow
  # directly, without the 2^k corners.
  ints <- do.call(cbind, .intervals(r_y, r_y_digits, rounding = rounding))
  smallest <- ifelse(ints[1, ] <= 0 & ints[2, ] >= 0, 0,
                     pmin(ints[1, ]^2, ints[2, ]^2))
  recomp <- c(lower = max(smallest), upper = max(ints^2))
  r2_int <- reported_interval(r2, r2_digits, rounding = rounding)
  out <- recalc_result("C4: R^2 >= max_i r_Yi^2", r2, r2_int, recomp)
  if (!is.null(r2)) {
    out <- .set_consistent(out, unname(.at_least(r2_int[2], recomp[["lower"]])))
  }
  out
}

#' Recalculate Delta F for a hierarchical R^2 increment
#'
#' Identity: \eqn{\Delta F = ((R^2_2 - R^2_1)/\Delta k) / ((1 - R^2_2)/(N - k_2 - 1))}.
#' Composes with \code{recalc_p_from_f()} to recalculate the p-value for the
#' increment on (Delta k, N - k_2 - 1) df.
#'
#' @param r2_full,r2_reduced Numeric. Reported R^2 of the full and the
#'   reduced model.
#' @param delta_k Numeric. Number of predictors added.
#' @param n,k_full Numeric. Sample size and number of predictors in the full
#'   model.
#' @param delta_f Numeric. Reported Delta F (optional).
#' @param r2_full_digits,r2_reduced_digits,delta_k_digits,n_digits,k_full_digits,delta_f_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#'   \code{delta_k_digits}, \code{n_digits}, \code{k_full_digits} default to \code{Inf}: counts are exact.
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble.
#' @examples
#' recalc_delta_f(r2_full = 0.41, r2_reduced = 0.18, delta_k = 1,
#'                n = 1923, k_full = 2, delta_f = 750.1,
#'                r2_full_digits = 2, r2_reduced_digits = 2,
#'                delta_f_digits = 1)
#' @family regression
#' @export
recalc_delta_f <- function(
  r2_full,
  r2_reduced,
  delta_k,
  n,
  k_full,
  delta_f = NULL,
  r2_full_digits = NULL,
  r2_reduced_digits = NULL,
  delta_k_digits = Inf,
  n_digits = Inf,
  k_full_digits = Inf,
  delta_f_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_delta_f"))
  .validate_inputs()
  .need_digits(
    list(
      r2_full,
      r2_reduced,
      delta_f
    ),
    list(
      r2_full_digits = r2_full_digits,
      r2_reduced_digits = r2_reduced_digits,
      delta_f_digits = delta_f_digits
    )
  )
  recomp <- .propagate(
    fn = function(r2_full, r2_reduced, delta_k, n, k_full) {
      ((r2_full - r2_reduced) / delta_k) / ((1 - r2_full) / (n - k_full - 1))
    },
    inputs = list(
      r2_full = interval_from_digits(
        r2_full,
        r2_full_digits,
        lo = 0,
        hi = 1,
        rounding = rounding
      ),
      r2_reduced = interval_from_digits(
        r2_reduced,
        r2_reduced_digits,
        lo = 0,
        hi = 1,
        rounding = rounding
      ),
      delta_k = interval_from_digits(
        delta_k,
        delta_k_digits,
        rounding = rounding
      ),
      n = interval_from_digits(n, n_digits, rounding = rounding),
      k_full = interval_from_digits(k_full, k_full_digits, rounding = rounding)
    ),
    na.rm = TRUE
  )
  recalc_result(
    "C5: Delta F = ((R^2_2 - R^2_1)/Dk) / ((1 - R^2_2)/(N-k_2-1))",
    delta_f,
    reported_interval(delta_f, delta_f_digits, rounding = rounding),
    recomp
  )
}

#' Cross-check the beta-r decomposition against F (no R^2 needed)
#'
#' Combines B1 and B4: \eqn{\sum \beta_i r_{Yi} = Fk/(Fk + N - k - 1)}.
#' When the paper omits R^2 but reports F along with betas and r_Yi values,
#' this is the most economical check available.
#'
#' @param betas Numeric vector. Standardized regression coefficients.
#' @param r_y Numeric vector. Zero-order correlations with Y.
#' @param f,n,k Numeric. Reported F, sample size, and number of predictors.
#' @param betas_digits,r_y_digits,f_digits,n_digits,k_digits Integer. Number of decimal places each value
#'   was reported to. Required for every value supplied (no defaults).
#'   \code{n_digits}, \code{k_digits} default to \code{Inf}: counts are exact.
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble.
#' @examples
#' recalc_f_from_betas_corrs(betas = c(-0.39, 0.47), r_y = c(-0.53, 0.61),
#'                           f = 665.4, n = 1923, k = 2,
#'                           betas_digits = 2, r_y_digits = 2, f_digits = 1)
#' @family regression
#' @export
recalc_f_from_betas_corrs <- function(
  betas,
  r_y,
  f,
  n,
  k,
  betas_digits = NULL,
  r_y_digits = NULL,
  f_digits = NULL,
  n_digits = Inf,
  k_digits = Inf,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_f_from_betas_corrs"))
  .validate_inputs(vector_ok = c("betas", "r_y"))
  .need_digits(
    list(
      betas,
      r_y,
      f
    ),
    list(
      betas_digits = betas_digits,
      r_y_digits = r_y_digits,
      f_digits = f_digits
    )
  )
  .same_length(betas = betas, r_y = r_y)
  k_pred <- length(betas)
  rep_int <- .propagate(
    fn = function(f, n, k) (f * k) / (f * k + (n - k - 1)),
    inputs = list(
      f = interval_from_digits(f, f_digits, lo = 0, rounding = rounding),
      n = interval_from_digits(n, n_digits, rounding = rounding),
      k = interval_from_digits(k, k_digits, rounding = rounding)
    )
  )
  inputs <- c(
    setNames(
      .intervals(betas, betas_digits, rounding = rounding),
      paste0("b", seq_len(k_pred))
    ),
    setNames(
      .intervals(r_y, r_y_digits, rounding = rounding),
      paste0("r", seq_len(k_pred))
    )
  )
  fn <- function(...) {
    args <- list(...)
    bs <- unlist(args[paste0("b", seq_len(k_pred))])
    rs <- unlist(args[paste0("r", seq_len(k_pred))])
    sum(bs * rs)
  }
  recomp <- .propagate(fn, inputs)
  recalc_result(
    "C6: sum beta_i r_Yi = Fk/(Fk + N-k-1)",
    NA_real_,
    c(rep_int[["lower"]], rep_int[["upper"]]),
    recomp
  )
}


