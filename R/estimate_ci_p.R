#' Check that an estimate, its confidence interval and its p-value agree
#'
#' An estimate, its confidence interval and its *p* carry the same information, so
#' any two give the third. This works for a difference between means, a regression
#' coefficient, a risk difference, and for odds, risk and hazard ratios, also when
#' they are adjusted for covariates. It needs no raw data and no group statistics.
#'
#' @details
#' With `scale = "linear"` the interval is estimate +/- critical value x SE. With
#' `scale = "log"` the same holds for the logarithms, as for a Wald interval of a
#' ratio. The checks are:
#'
#' * **estimate inside its CI**;
#' * **estimate at the centre of its CI** (the geometric centre for ratios);
#' * **p from the estimate and its CI**, or from the CI alone without an estimate.
#'
#' **Ratios.** Profile-likelihood and exact intervals of a ratio are not symmetric on
#' the log scale, and a likelihood-ratio *p* differs from a Wald *p*. The
#' difference is large in small samples. A centre or *p* that does not fit is therefore
#' "not judged" for a ratio, with `consistent = NA`, unless `ci_method = "wald"` says
#' that the paper used Wald intervals. An estimate outside its interval is
#' inconsistent with any of these methods.
#'
#' **Intervals made with z.** An interval of estimate +/- 1.96 x SE beside a *p* from
#' the *t* distribution is common in regression tables. It is tried as a niche choice, with
#' *z* in full and rounded to 2 or 3 decimals.
#'
#' **Not for bootstrapped intervals**, nor for *p*-values corrected for multiple
#' comparisons beside uncorrected intervals. For another kind of interval, set
#' `ci_method = "other"`; only the first check is then made.
#'
#' @param estimate Reported estimate (optional if `ci` and `p` are given).
#' @param ci `c(lower, upper)`. The reported confidence limits.
#' @param p Reported *p* (optional).
#' @param scale `"linear"` for differences and coefficients, `"log"` for odds, risk and
#'   hazard ratios (as printed, not as logarithms). Required.
#' @param df Degrees of freedom of the *t* distribution behind the interval: one number,
#'   or `c(lowest, highest)` if they are not known exactly. Use `Inf` for a normal
#'   distribution. Required with `scale = "linear"`; `Inf` by default with `"log"`.
#' @param estimate_digits,ci_digits,p_digits Decimal places of each. `ci_digits` is one
#'   number, or one for each limit. Required for each value given, except a *p*
#'   reported as an inequality.
#' @param p_op How *p* was reported: `"eq"`, `"lt"`, `"le"`, `"gt"` or `"ge"`.
#' @param conf_level Confidence level of the interval.
#' @param null Value under the null hypothesis: 0 for `"linear"` and 1 for `"log"` by
#'   default.
#' @param ci_method `NULL` (default) if the paper does not say how the interval was made,
#'   `"wald"` if it is a Wald (or, for a difference, a *t*) interval, `"other"` for any
#'   other kind.
#' @param rounding See [recalc_rounding].
#' @return A tibble with the standard columns (see [recalc]), one row per check.
#' @family t-tests and ANOVA
#' @examples
#' # a mean difference from 38 people
#' recalc_estimate_ci_p(
#'   estimate = 1.93, ci = c(0.41, 3.45), p = 0.014, scale = "linear", df = 37,
#'   estimate_digits = 2, ci_digits = 2, p_digits = 3
#' )
#' # an adjusted odds ratio with a Wald interval
#' recalc_estimate_ci_p(
#'   estimate = 1.62, ci = c(1.10, 2.39), p = 0.015, scale = "log",
#'   estimate_digits = 2, ci_digits = 2, p_digits = 3, ci_method = "wald"
#' )
#' @export
recalc_estimate_ci_p <- function(
  estimate = NULL,
  ci,
  p = NULL,
  scale,
  df = NULL,
  estimate_digits = NULL,
  ci_digits = NULL,
  p_digits = NULL,
  p_op = "eq",
  conf_level = 0.95,
  null = NULL,
  ci_method = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_estimate_ci_p"))
  if (missing(scale)) {
    stop("`scale` is required: \"linear\" for a difference or coefficient, ",
         "\"log\" for an odds, risk or hazard ratio.", call. = FALSE)
  }
  .validate_inputs(vector_ok = c("ci", "df"))
  scale <- match.arg(scale, c("linear", "log"))
  p_op <- match.arg(p_op, .p_op_choices)
  if (!is.null(ci_method)) ci_method <- match.arg(ci_method, c("wald", "other"))
  .validate_conf_level(conf_level)
  known <- function(x) !is.null(x) && !is.na(x)
  if (length(ci) != 2L || anyNA(ci) || ci[1] > ci[2]) {
    stop("`ci` must be c(lower, upper), with the lower limit first.", call. = FALSE)
  }
  if (!known(estimate) && !known(p)) {
    stop("Give `estimate`, `p` or both to compare with `ci`.", call. = FALSE)
  }
  .need_digits(
    list(estimate, ci, if (p_op == "eq") p),
    list(estimate_digits = estimate_digits, ci_digits = ci_digits,
         p_digits = p_digits)
  )
  if (is.null(df)) {
    if (scale == "linear") {
      stop("`df` is required with `scale = \"linear\"`. Give c(lowest, highest) if ",
           "it is not known exactly, or Inf for a normal distribution.",
           call. = FALSE)
    }
    df <- Inf
  }
  if (length(df) > 2L || anyNA(df)) {
    stop("`df` must be one number, or c(lowest, highest).", call. = FALSE)
  }
  log_scale <- scale == "log"
  if (is.null(null)) null <- if (log_scale) 1 else 0
  if (log_scale && (any(c(ci, estimate) < 0) || null <= 0)) {
    stop("A ratio, its limits and `null` cannot be negative. Give them as printed, ",
         "not as logarithms.", call. = FALSE)
  }
  rounding <- .rw_mode(rounding)
  low <- if (log_scale) 0 else -Inf
  limits <- .intervals(ci, ci_digits, lo = low, rounding = rounding)
  names(limits) <- c("lower", "upper")
  est_int <- if (known(estimate)) {
    interval_from_digits(estimate, estimate_digits, lo = low, rounding = rounding)
  }

  # a difference may be printed with the sign of the other order
  flip <- !log_scale && known(estimate) && null == 0 &&
    !.overlaps(est_int, .centre_of(limits, FALSE)) &&
    .overlaps(-rev(est_int), .centre_of(limits, FALSE))
  shown <- estimate
  if (flip) est_int <- -rev(est_int)
  judged <- !log_scale || identical(ci_method, "wald")
  finish <- function(row) {
    if (flip && row$consistent %in% TRUE) {
      row$matched_by <- .opposite_sign
    }
    row
  }
  rows <- list()
  if (known(estimate)) {
    side <- if (flip) -1 else 1
    range_row <- function(check, range) {
      if (flip) range <- -rev(range)
      finish(recalc_result(check, shown, sort(side * est_int),
                           c(lower = range[1], upper = range[2])))
    }
    rows$inside <- range_row("estimate inside its CI",
                             c(limits$lower[1], limits$upper[2]))
    if (!identical(ci_method, "other")) {
      rows$centre <- range_row("estimate at the centre of its CI",
                               .centre_of(limits, log_scale))
      if (!judged) rows$centre <- .unless_wald(rows$centre)
    }
  }
  if (known(p) && !identical(ci_method, "other")) {
    p_int <- reported_interval(p, p_digits, p_op, rounding)
    ratio <- .estimate_over_width(limits, est_int, log_scale, null)
    p_range <- function(tails) .p_from_width(ratio, df, conf_level, tails)
    row <- recalc_result("p from the estimate and its CI", p, p_int, p_range(2))
    if (row$consistent %in% FALSE && judged) {
      for (z in .z_values(conf_level)) {
        by_z <- recalc_result("p from the estimate and its CI", p, p_int,
                              .p_from_width(ratio, df, conf_level, 2, crit = z))
        if (by_z$consistent %in% TRUE) {
          row <- by_z
          row$verdict <- .niche_verdict
          row$matched_by <- .z_label(z, conf_level, df)
          break
        }
      }
    }
    if (row$consistent %in% FALSE) {
      if (!judged) {
        row <- .unless_wald(row)
      } else if (.overlaps(p_int, p_range(1))) {
        row$verdict <- .fits_if_one_tailed
        row$matched_by <- "if the test were one-tailed"
      }
    }
    rows$p <- .with_significance(row)
  }
  .new_recalc_tbl(dplyr::bind_rows(rows))
}

.not_judged <- "not judged"

# Internal: a ratio that no Wald interval fits may come from another kind of interval.
.unless_wald <- function(row) {
  if (row$consistent %in% FALSE) {
    row$consistent <- NA
    row$verdict <- .not_judged
    row$matched_by <- "does not fit a Wald CI, but could fit another kind"
    row$last_digits_off <- NA_real_
  }
  row
}

.overlaps <- function(a, b) .at_least(a[2], b[1]) && .at_least(b[2], a[1])

# Internal: the limits as intervals of the linear or log scale. A limit printed as 0
# has no logarithm.
.to_scale <- function(x, log_scale) if (log_scale) log(pmax(x, 1e-12)) else x

.centre_of <- function(limits, log_scale) {
  x <- lapply(limits, .to_scale, log_scale)
  centre <- (x$lower + x$upper) / 2
  if (log_scale) exp(centre) else centre
}

# Internal: range of |estimate - null| / half-width of the CI. The centre m and
# half-width h satisfy m - h in the lower limit's interval, m + h in the upper's, and m
# in the estimate's. The ratio is monotone along any line, so its limits are at the
# corners of that polygon, or 0 where m can equal the null.
.estimate_over_width <- function(limits, est_int, log_scale, null) {
  x <- lapply(limits, .to_scale, log_scale)
  corners <- expand.grid(l = x$lower, u = x$upper)
  m <- (corners$l + corners$u) / 2
  h <- (corners$u - corners$l) / 2
  centre <- range(m)
  if (!is.null(est_int)) {
    e <- .to_scale(est_int, log_scale)
    fits <- .overlaps(e, centre)
    cut_l <- expand.grid(m = e, l = x$lower)
    cut_u <- expand.grid(m = e, u = x$upper)
    m <- c(m, cut_l$m, cut_u$m)
    h <- c(h, cut_l$m - cut_l$l, cut_u$u - cut_u$m)
    if (fits) {
      eps <- 1e-9 * max(1, abs(c(x$lower, x$upper)))
      inside <- m >= e[1] - eps & m <= e[2] + eps &
        m - h >= x$lower[1] - eps & m - h <= x$lower[2] + eps &
        m + h >= x$upper[1] - eps & m + h <= x$upper[2] + eps
      m <- m[inside]
      h <- h[inside]
    } else {
      # An estimate off the centre has its own row. It must not cause a second flag
      # here, so p may follow from the estimate or from the centre.
      width <- range(corners$u - corners$l) / 2
      m <- c((corners$l + corners$u) / 2, rep(e, 2L))
      h <- c((corners$u - corners$l) / 2, rep(width, each = 2L))
    }
  }
  zero <- if (log_scale) log(null) else null
  ratio <- abs(m - zero) / pmax(h, 1e-300)
  lowest <- if (min(m) <= zero && max(m) >= zero) 0 else min(ratio)
  c(lowest, max(ratio))
}

# Internal: the values of z that a CI may have been made with, such as 1.959964 and 1.96.
.z_values <- function(conf_level) {
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  unique(c(z, round(z, 3), round(z, 2)))
}

# Internal: what `matched_by` says about a CI made with `z`, where the check was given `df`.
.z_label <- function(z, conf_level, df) {
  rounded <- z != stats::qnorm(1 - (1 - conf_level) / 2)
  if (all(is.infinite(df))) return(paste("CI made with z rounded to", z))
  paste0("normal distribution (z", if (rounded) paste(" =", z), ") instead of t for the CI")
}

# Internal: p for a range of |estimate - null| / half-width. `crit` is the critical value
# of the CI, if it is not that of the t distribution with `df`.
.p_from_width <- function(ratio, df, conf_level, tails, crit = NULL) {
  # p need not be monotone in df, so some values in between are tried too
  dfs <- 1 / seq(1 / max(df), 1 / min(df), length.out = if (length(df) == 2L) 9L else 1L)
  crit <- if (is.null(crit)) {
    stats::qt(1 - (1 - conf_level) / 2, dfs)
  } else {
    rep(crit, length(dfs))
  }
  p <- outer(ratio, seq_along(dfs), function(x, i) {
    tails * stats::pt(-x * crit[i], dfs[i])
  })
  c(lower = min(p), upper = max(p))
}
