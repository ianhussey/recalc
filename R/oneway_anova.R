#' Recalculate a one-way between-groups ANOVA from group means, SDs and Ns
#'
#' Recalculates F, its *p*, the error df and eta-squared from the mean, SD and n
#' of each group, and compares them with the reported values. Both Fisher's ANOVA
#' (equal variances) and Welch's ANOVA are tried, because papers often do not say
#' which was used.
#'
#' @details
#' Every mean and SD can lie anywhere in its rounding interval. For Fisher's ANOVA
#' with up to 12 groups the recalculated range of F is exact. For Welch's ANOVA, and
#' for more groups, it is slightly wider than the exact range, never narrower.
#'
#' Eta-squared is the between-groups share of the total sum of squares, for both
#' tests. In a one-way design it equals partial eta-squared. A *p* or eta-squared
#' that is exactly what the reported, rounded F gives is consistent.
#'
#' If several of F, *p* and eta-squared are reported and each is consistent, a last
#' row asks whether one F gives them all.
#'
#' The result does not apply to weighted data, to ANOVAs with covariates or further
#' factors, or if the group statistics and the test are from different people, for
#' example because of missing data.
#'
#' The check follows Nick Brown's (2018) `f_range()`, which found the possible values of F
#' from rounded means and SDs. That function was built on the rpsychi package (Okumura).
#'
#' @param m,sd,n Numeric vectors with one value per group: means, SDs and
#'   sample sizes. The sizes are exact.
#' @param m_digits,sd_digits Decimal places the means and SDs were reported to: one
#'   number, or one per group. Required.
#' @param f,p,eta2 Reported F, *p* and eta-squared (all optional).
#' @param df2 Reported error (denominator) df (optional).
#' @param f_digits,p_digits,eta2_digits,df2_digits Decimal places of each. Required
#'   for each value given, except a *p* reported as an inequality.
#' @param p_op How *p* was reported: `"eq"`, `"lt"`, `"le"`, `"gt"` or `"ge"`.
#' @param p_methods Tests to consider: `"classic_f"` (Fisher's ANOVA) and
#'   `"welch_f"`. `NULL` (default) tries both.
#' @param software Optional name of the program the paper used; see
#'   [recalc_choices()].
#' @param rounding See [recalc_rounding].
#' @return A tibble with the standard columns (see [recalc]): one row for F and one
#'   for *p*, and rows for `df2` and `eta2` if they were given. Without reported
#'   values the rows show the recalculated ranges.
#' @references
#' Brown, N. J. L. (2018). *Some quick and dirty R code for checking between-subjects F (and
#' t) statistics*. <https://steamtraen.blogspot.com/2018/01/some-quick-and-dirty-r-code-for.html>
#'
#' Okumura, Y. *rpsychi: Statistics for psychiatric research* (version 0.8). R package, no
#' longer on CRAN.
#'
#' Welch, B. L. (1951). On the comparison of several mean values: An alternative
#' approach. *Biometrika*, 38(3/4), 330-336.
#' @family t-tests and ANOVA
#' @examples
#' recalc_oneway_anova(
#'   m = c(5.21, 4.87, 6.02), sd = c(1.32, 1.18, 1.41), n = c(30, 32, 29),
#'   m_digits = 2, sd_digits = 2,
#'   f = 6.08, f_digits = 2, p = 0.003, p_digits = 3
#' )
#' @export
recalc_oneway_anova <- function(
  m,
  sd,
  n,
  m_digits = NULL,
  sd_digits = NULL,
  f = NULL,
  f_digits = NULL,
  df2 = NULL,
  df2_digits = NULL,
  p = NULL,
  p_digits = NULL,
  p_op = "eq",
  eta2 = NULL,
  eta2_digits = NULL,
  p_methods = NULL,
  software = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_oneway_anova"))
  .validate_inputs(vector_ok = c("m", "sd", "n"))
  p_op <- match.arg(p_op, .p_op_choices)
  .same_length(m = m, sd = sd, n = n)
  .need_at_least(length(m), 2L, "groups")
  if (anyNA(c(m, sd, n))) {
    stop("Every group needs a mean, an SD and an n.", call. = FALSE)
  }
  if (any(n < 2 | n != round(n))) {
    stop("`n` must be whole numbers of 2 or more.", call. = FALSE)
  }
  if (!is.null(f) && !is.na(f) && f < 0) {
    stop("`f` must be 0 or more.", call. = FALSE)
  }
  .need_digits(
    list(m, sd, f, df2, if (p_op == "eq") p, eta2),
    list(m_digits = m_digits, sd_digits = sd_digits, f_digits = f_digits,
         df2_digits = df2_digits, p_digits = p_digits, eta2_digits = eta2_digits)
  )
  rounding <- .rw_mode(rounding)
  software <- .match_software(software)
  set <- if (is.null(p_methods)) character() else "p_methods"
  tests <- .validate_methods(p_methods, c("classic_f", "welch_f"), "p_methods")
  known <- function(x) !is.null(x) && !is.na(x)

  m_int <- .intervals(m, m_digits, rounding = rounding)
  sd_int <- .intervals(sd, sd_digits, lo = 0, rounding = rounding)
  by_test <- .anova_by_test(m_int, sd_int, n, tests)
  se_int <- Map(function(s, n) s * sqrt(n), sd_int, n)
  if_se <- .anova_by_test(m_int, se_int, n, tests)

  row_for <- function(check, value, interval, column, reading = TRUE) {
    lo <- vapply(by_test, function(x) x[[column]][1], numeric(1))
    hi <- vapply(by_test, function(x) x[[column]][2], numeric(1))
    reached <- .at_least(hi, interval[1]) & .at_least(interval[2], lo)
    row <- .standard_row(check, value, interval, min(lo), max(hi), any(reached))
    if (!known(value)) return(row)
    row <- .with_verdict(
      row, .judge(tests, "p_method", "one-way ANOVA", reached, any(reached),
                  software, set)
    ) |>
      .with_distance(lo, hi)
    if (reading && !any(reached)) {
      fits <- vapply(if_se, function(x) {
        .at_least(x[[column]][2], interval[1]) &&
          .at_least(interval[2], x[[column]][1])
      }, logical(1))
      if (any(fits)) {
        row$verdict <- .fits_if_se
        row$matched_by <- "if the SDs were SEs"
      }
    }
    row
  }

  f_int <- reported_interval(f, f_digits, rounding = rounding)
  p_int <- reported_interval(p, p_digits, p_op, rounding)
  f_row <- row_for("one-way ANOVA: F", f, f_int, "f")
  rows <- list(f_row)
  if (known(df2)) {
    df_int <- reported_interval(df2, df2_digits, rounding = rounding)
    # whole df from Welch's test may have been cut off rather than rounded
    if (df2_digits == 0) df_int[2] <- max(df_int[2], df2 + 1)
    rows <- c(rows, list(
      row_for("one-way ANOVA: df2", df2, df_int, "df2", reading = FALSE)
    ))
  }

  # p and eta-squared may have been looked up from the F in the paper
  from_f <- known(f) && f_row$consistent %in% TRUE
  df1 <- length(m) - 1
  p_row <- row_for("one-way ANOVA: p", p, p_int, "p")
  p_from_f <- if (from_f) {
    unlist(lapply(by_test, function(x) {
      stats::pf(f, df1, x$df2, lower.tail = FALSE)
    }))
  }
  if (from_f && p_op == "eq" && p_row$consistent %in% FALSE) {
    p_row <- .from_reported_t(p_row, p_from_f, .from_f)
  }
  rows <- c(rows, list(.with_significance(p_row)))

  classic <- .anova_by_test(m_int, sd_int, n, "classic_f")[[1]]
  to_eta2 <- function(f) {
    ifelse(is.infinite(f), 1, f * df1 / (f * df1 + classic$df2[1]))
  }
  eta2_int <- reported_interval(eta2, eta2_digits, rounding = rounding)
  if (known(eta2)) {
    eta2_range <- to_eta2(classic$f)
    eta2_row <- recalc_result("one-way ANOVA: eta-squared", eta2, eta2_int,
                              c(lower = eta2_range[1], upper = eta2_range[2]))
    if (from_f && eta2_row$consistent %in% FALSE) {
      eta2_row <- .from_reported_t(eta2_row, to_eta2(f), .from_f)
    }
    rows <- c(rows, list(eta2_row))
  }
  rows <- dplyr::bind_rows(rows)

  if (known(f) + known(p) + known(eta2) >= 2L && !any(rows$consistent %in% FALSE)) {
    inside <- function(x, int) {
      any(.at_least(x, int[1]) & .at_least(int[2], x))
    }
    fits <- vapply(by_test, function(x) {
      ranges <- list(x$f)
      if (known(f)) ranges <- c(ranges, list(f_int))
      if (known(p) && !(from_f && p_op == "eq" && inside(p_from_f, p_int))) {
        bounds <- pmin(pmax(p_int, 0), 1)
        q <- outer(bounds, x$df2, function(p, df) {
          stats::qf(p, df1, df, lower.tail = FALSE)
        })
        ranges <- c(ranges, list(range(q)))
      }
      # eta-squared follows from the classic F only
      if (known(eta2) && x$test == "classic_f" &&
            !(from_f && inside(to_eta2(f), eta2_int))) {
        e <- pmin(pmax(eta2_int, 0), 1)
        ranges <- c(ranges, list(e / (1 - e) * x$df2[1] / df1))
      }
      .at_least(min(vapply(ranges, max, numeric(1))),
                max(vapply(ranges, min, numeric(1))))
    }, logical(1))
    rows <- dplyr::bind_rows(rows, .standard_row(
      .one_set_check[2], NA_real_, c(NA_real_, NA_real_), NA_real_, NA_real_,
      any(fits)
    ) |> .set_consistent(any(fits)))
  }
  .new_recalc_tbl(rows)
}

.from_f <- "computed from the reported F, as rounded"

# Internal: ranges of F, df2 and p for each test, over the rounding intervals.
.anova_by_test <- function(m_int, sd_int, n, tests) {
  k <- length(n)
  m_lo <- vapply(m_int, `[`, numeric(1), 1)
  m_hi <- vapply(m_int, `[`, numeric(1), 2)
  # an SD that rounds to 0 is not taken as exactly 0
  s_lo <- pmax(vapply(sd_int, `[`, numeric(1), 1), 1e-8)
  s_hi <- pmax(vapply(sd_int, `[`, numeric(1), 2), 1e-8)
  lapply(tests, function(test) {
    if (test == "classic_f") {
      between <- .between_ss(m_lo, m_hi, n, n) / (k - 1)
      within <- c(sum((n - 1) * s_lo^2), sum((n - 1) * s_hi^2)) / (sum(n) - k)
      f <- between / rev(within)
      df2 <- rep(sum(n) - k, 2L)
    } else {
      w_lo <- n / s_hi^2
      w_hi <- n / s_lo^2
      # the weighted sum of squares rises with every weight, so its limits are
      # at the lowest and the highest weights
      between <- .between_ss(m_lo, m_hi, w_lo, w_hi) / (k - 1)
      share_lo <- w_lo / (w_lo + sum(w_hi) - w_hi)
      share_hi <- w_hi / (w_hi + sum(w_lo) - w_lo)
      a <- c(sum((1 - share_hi)^2 / (n - 1)), sum((1 - share_lo)^2 / (n - 1)))
      f <- between / rev(1 + 2 * (k - 2) / (k^2 - 1) * a)
      df2 <- rev((k^2 - 1) / (3 * a))
    }
    # p falls as F rises; it need not be monotone in df2
    df_try <- seq(df2[1], df2[2], length.out = 5L)
    list(
      test = test, f = f, df2 = df2,
      p = c(min(stats::pf(f[2], k - 1, df_try, lower.tail = FALSE)),
            max(stats::pf(f[1], k - 1, df_try, lower.tail = FALSE)))
    )
  })
}

# Internal: smallest and largest sum of w * (m - weighted mean)^2 for means inside
# their intervals, with weights `w_min` for the smallest and `w_max` for the largest.
.between_ss <- function(lo, hi, w_min, w_max) {
  centre <- mean(c(lo, hi))
  lo <- lo - centre
  hi <- hi - centre
  # smallest: move every mean as close as possible to a common value
  smallest <- 0
  if (max(lo) > min(hi)) {
    miss <- function(x) sum(w_min * pmax(lo - x, x - hi, 0)^2)
    smallest <- stats::optimize(miss, c(min(hi), max(lo)), tol = 1e-10)$objective
  }
  # largest: a convex function, so it is at a corner
  if (length(lo) <= 12L) {
    ends <- as.matrix(expand.grid(Map(c, lo, hi)))
    largest <- max(drop(ends^2 %*% w_max) - drop(ends %*% w_max)^2 / sum(w_max))
  } else {
    # too many corners: an upper limit, by duality
    far <- function(x) sum(w_max * pmax(abs(lo - x), abs(hi - x))^2)
    largest <- stats::optimize(far, c(min(lo), max(hi)), tol = 1e-10)$objective
  }
  c(smallest, max(largest, smallest))
}
