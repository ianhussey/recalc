#' Recalculate a paired t-test from the mean, SD and n at each time
#'
#' A paired (dependent) *t*-test depends on the correlation between the two
#' measurements, which papers rarely report. This check recalculates *t* and *p* for
#' every correlation that is allowed, and shows the correlation that the reported
#' values imply.
#'
#' @details
#' \deqn{t = \frac{M_1 - M_2}{SD_{diff} / \sqrt{n}}, \quad
#' SD_{diff}^2 = SD_1^2 + SD_2^2 - 2 r\, SD_1 SD_2}{t = (M1 - M2) / (SD_diff / sqrt(n)),
#' SD_diff^2 = SD1^2 + SD2^2 - 2 r SD1 SD2}
#'
#' **Which correlations are allowed.**
#'
#' * By default, any from -1 to 1. Then "inconsistent" means that no correlation gives
#'   the reported value. This flags no correct result, but it also misses many errors.
#' * With `r`, only the reported correlation, within its rounding.
#' * With `r_range`, only the correlations in that range. A value that needs one outside
#'   it is inconsistent, so a narrow range flags correct results whose correlation
#'   happens to be unusual. Published pre-post correlations vary widely: the middle half
#'   of 811 in one review was .40 to .81 (Balk et al., 2012).
#'
#' **The implied correlation** has a row of its own: the range of correlations that
#' gives all the reported values together, limited to -1 to 1 where some value in
#' that range fits. A value near 0 is also what an independent-samples test would give,
#' and a negative one is unusual for a repeated measure. Neither is an error by itself, so
#' this row has no verdict unless you gave `r` or `r_range`.
#'
#' If two or more of *t*, *p* and `sd_diff` are reported and each is consistent, another
#' row asks whether one correlation gives them all.
#'
#' If the paper reports the mean and SD of the change, give them as `m_diff` and
#' `sd_diff`. They are enough without the values at each time, and no correlation is then
#' needed.
#'
#' The means, SDs and the test must be from the same `n` people. For the confidence
#' interval of the mean change, see [recalc_estimate_ci_p()].
#'
#' The app and code \pkg{within} by Lisa DeBruine (2021) answered the same question by
#' trying correlations from -.99 to .99. This check solves the equation and adds the
#' rounding of every input.
#'
#' @param m1,m2,sd1,sd2 Mean and SD at each time (or in each condition).
#' @param n Number of pairs. Exact.
#' @param m_digits,sd_digits Decimal places: one number, or one for each time.
#' @param m_diff,sd_diff Reported mean and SD of the change scores (optional).
#' @param t,p Reported *t* and *p* (optional).
#' @param r Reported correlation between the two measurements (optional).
#' @param r_range `c(lowest, highest)`: correlations to allow when `r` is not reported.
#'   `NULL` (default) allows -1 to 1.
#' @param m_diff_digits,sd_diff_digits,t_digits,p_digits,r_digits Decimal places of each.
#'   Required for each value given, except a *p* reported as an inequality.
#' @param p_op How *p* was reported: `"eq"`, `"lt"`, `"le"`, `"gt"` or `"ge"`.
#' @param alternative `"two.sided"` or `"one.sided"`.
#' @param direction `NULL` (default) accepts a *t* or `m_diff` with either sign.
#'   `"m1_minus_m2"` or `"m2_minus_m1"` allows that order only.
#' @param rounding See [recalc_rounding].
#' @return A tibble with the standard columns (see [recalc]): a row for each of `m_diff`,
#'   `sd_diff`, `t` and `p` that was given, one for all of them together, and one for the
#'   implied correlation.
#' @references
#' Balk, E. M., Earley, A., Patel, K., Trikalinos, T. A., & Dahabreh, I. J. (2012).
#' *Empirical assessment of within-arm correlation imputation in trials of continuous
#' outcomes*. Agency for Healthcare Research and Quality.
#'
#' DeBruine, L. (2021). *Within-subject t-test forensics*.
#' <https://github.com/debruine/within/>
#' @family t-tests and ANOVA
#' @examples
#' # any correlation
#' args <- list(
#'   m1 = 24.7, m2 = 21.9, sd1 = 6.1, sd2 = 6.8, n = 40, m_digits = 1, sd_digits = 1,
#'   t = 3.02, t_digits = 2, p = 0.004, p_digits = 3
#' )
#' do.call(recalc_paired_t, args)
#' # only correlations from .7 to .9
#' do.call(recalc_paired_t, c(args, list(r_range = c(0.7, 0.9))))
#' # the correlation in the paper
#' do.call(recalc_paired_t, c(args, r = 0.59, r_digits = 2))
#' @export
recalc_paired_t <- function(
  m1 = NULL,
  m2 = NULL,
  sd1 = NULL,
  sd2 = NULL,
  n,
  m_digits = NULL,
  sd_digits = NULL,
  t = NULL,
  t_digits = NULL,
  p = NULL,
  p_digits = NULL,
  p_op = "eq",
  r = NULL,
  r_digits = NULL,
  r_range = NULL,
  m_diff = NULL,
  m_diff_digits = NULL,
  sd_diff = NULL,
  sd_diff_digits = NULL,
  alternative = "two.sided",
  direction = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_paired_t"))
  .validate_inputs(vector_ok = c("m", "sd", "r_range"))
  known <- function(x) !is.null(x) && !is.na(x)
  p_op <- match.arg(p_op, .p_op_choices)
  two_sided <- .match_tails(alternative)
  if (!is.null(direction)) {
    direction <- match.arg(direction, c("m1_minus_m2", "m2_minus_m1"))
  }
  if (!known(n) || n < 2 || n != round(n)) {
    stop("`n` must be a whole number of 2 or more.", call. = FALSE)
  }
  means <- known(m1) && known(m2)
  sds <- known(sd1) && known(sd2)
  if (!means && !known(m_diff) && (known(t) || known(p))) {
    stop("Give `m1` and `m2`, or `m_diff`.", call. = FALSE)
  }
  if (!sds && !known(sd_diff)) {
    stop("Give `sd1` and `sd2`, or `sd_diff`.", call. = FALSE)
  }
  if (!known(t) && !known(p) && !known(sd_diff) && !known(m_diff)) {
    stop("Give at least one of `t`, `p`, `m_diff` and `sd_diff` to check.",
         call. = FALSE)
  }
  .need_digits(
    list(if (means) c(m1, m2), if (sds) c(sd1, sd2), m_diff, sd_diff, t,
         if (p_op == "eq") p, r),
    list(m_digits = m_digits, sd_digits = sd_digits, m_diff_digits = m_diff_digits,
         sd_diff_digits = sd_diff_digits, t_digits = t_digits, p_digits = p_digits,
         r_digits = r_digits)
  )
  if (!is.null(r_range)) {
    if (length(r_range) != 2L || anyNA(r_range) || r_range[1] > r_range[2] ||
          any(abs(r_range) > 1)) {
      stop("`r_range` must be c(lowest, highest), between -1 and 1.", call. = FALSE)
    }
    if (known(r)) stop("Give `r` or `r_range`, not both.", call. = FALSE)
  }
  rounding <- .rw_mode(rounding)
  df <- n - 1
  allowed <- if (known(r)) {
    interval_from_digits(r, r_digits, lo = -1, hi = 1, rounding = rounding)
  } else if (!is.null(r_range)) {
    r_range
  } else {
    c(-1, 1)
  }

  rows <- list()
  # difference between the means, as M1 - M2
  diff <- NULL
  if (means) {
    m <- .intervals(c(m1, m2), m_digits, rounding = rounding)
    diff <- c(m[[1]][1] - m[[2]][2], m[[1]][2] - m[[2]][1])
  }
  # a reported difference or t, compared with a range for M1 - M2
  signed_row <- function(check, value, interval, range) {
    row_for <- function(sign) {
      now <- if (sign == 1) range else -rev(range)
      recalc_result(check, value, interval, c(lower = now[1], upper = now[2]))
    }
    if (!is.null(direction)) {
      return(row_for(if (direction == "m1_minus_m2") 1 else -1))
    }
    row <- row_for(1)
    if (row$consistent %in% FALSE) row <- .either_sign(row, row_for(-1))
    row
  }
  if (known(m_diff)) {
    m_diff_int <- interval_from_digits(m_diff, m_diff_digits, rounding = rounding)
    if (!means) {
      diff <- m_diff_int
    } else {
      row <- signed_row("paired t-test: mean change", m_diff, m_diff_int, diff)
      rows$m_diff <- row
      turned <- .is_opposite_sign(row$consistent, row$matched_by) ||
        identical(direction, "m2_minus_m1")
      if (turned) m_diff_int <- -rev(m_diff_int)
      # a reported mean change is closer to the test than the two means are
      diff <- if (row$consistent) {
        c(max(diff[1], m_diff_int[1]), min(diff[2], m_diff_int[2]))
      } else {
        m_diff_int
      }
    }
  }

  # SD of the change
  s <- if (sds) .intervals(c(sd1, sd2), sd_digits, lo = 0, rounding = rounding)
  change <- if (sds) .change_sd_range(s[[1]], s[[2]], allowed)
  sd_diff_int <- NULL
  if (known(sd_diff)) {
    sd_diff_int <- interval_from_digits(sd_diff, sd_diff_digits, lo = 0,
                                        rounding = rounding)
    if (sds) {
      row <- recalc_result("paired t-test: SD of the change", sd_diff, sd_diff_int,
                           c(lower = change[1], upper = change[2]))
      rows$sd_diff <- row
      change <- if (row$consistent) {
        c(max(change[1], sd_diff_int[1]), min(change[2], sd_diff_int[2]))
      } else {
        sd_diff_int
      }
    } else {
      change <- sd_diff_int
    }
  }

  t_int <- if (known(t)) interval_from_digits(t, t_digits, rounding = rounding)
  p_int <- reported_interval(p, p_digits, p_op, rounding)
  if (known(t) || known(p)) {
    t_range <- .t_range(diff, change, n)
    # the same if the SDs were SEs
    se_range <- .t_range(
      diff,
      if (sds && !known(sd_diff)) {
        .change_sd_range(s[[1]] * sqrt(n), s[[2]] * sqrt(n), allowed)
      } else {
        change * sqrt(n)
      },
      n
    )
    if_se <- function(row, fits) {
      if (row$verdict %in% "inconsistent" && fits) {
        row$verdict <- .fits_if_se
        row$matched_by <- "if the SDs were SEs"
      }
      row
    }
  }
  if (known(t)) {
    row <- signed_row("paired t-test: t", t, t_int, t_range)
    rows$t <- if_se(row, signed_row("", t, t_int, se_range)$consistent)
  }
  p_from_t <- FALSE
  if (known(p)) {
    p_row <- function(range, one_sided = !two_sided) {
      size <- .size_range(range)
      tail <- stats::pt(-rev(size), df)
      row <- recalc_result("paired t-test: p", p, p_int,
                           if (one_sided) c(lower = tail[1], upper = tail[2])
                           else c(lower = 2 * tail[1], upper = 2 * tail[2]))
      if (one_sided && row$consistent %in% FALSE) {
        # an effect against the predicted direction has a one-tailed p above .5
        against <- recalc_result("paired t-test: p", p, p_int,
                                 c(lower = 1 - tail[2], upper = 1 - tail[1]))
        if (against$consistent) row <- against
      }
      row
    }
    row <- p_row(t_range)
    if (known(t) && p_op == "eq" && rows$t$consistent %in% TRUE) {
      given <- stats::pt(-abs(t), df)
      given <- if (two_sided) 2 * given else c(given, 1 - given)
      p_from_t <- any(.at_least(given, p_int[1]) & .at_least(p_int[2], given))
      if (row$consistent %in% FALSE) row <- .from_reported_t(row, given)
    }
    if (row$consistent %in% FALSE) {
      if (two_sided && p_row(t_range, TRUE)$consistent) {
        row$verdict <- .fits_if_one_tailed
        row$matched_by <- "if the test were one-tailed"
      } else {
        row <- if_se(row, p_row(se_range)$consistent)
      }
    }
    rows$p <- .with_significance(row)
  }

  if (sds && (known(t) || known(p) || known(sd_diff))) {
    # |t| that fits both the reported t and the reported p
    size <- if (known(t)) .size_range(t_int) else c(0, Inf)
    if (known(p) && !p_from_t) {
      q <- .t_size_from_p(p_int, df, two_sided)
      size <- c(max(size[1], q[1]), min(size[2], q[2]))
    }
    together <- .at_least(size[2], size[1])
    needed <- if (known(t) || known(p)) {
      ends <- .size_range(diff) * sqrt(n)
      c(.divide(ends[1], size[2]), .divide(ends[2], size[1], Inf))
    } else {
      c(0, Inf)
    }
    if (!is.null(sd_diff_int)) {
      needed <- c(max(needed[1], sd_diff_int[1]), min(needed[2], sd_diff_int[2]))
    }
    together <- together && .at_least(needed[2], needed[1])
    alone <- !any(vapply(rows, function(x) x$consistent %in% FALSE, logical(1)))
    implied <- if (together) .implied_r_range(s[[1]], s[[2]], needed) else c(NA, NA)
    fits <- together && .overlaps(implied, allowed)
    if (together && .overlaps(implied, c(-1, 1))) {
      implied <- pmin(pmax(implied, -1), 1)
    }
    # One correlation has to give all the reported values. This is asked only once each
    # fits by itself: otherwise it is the same mismatch again.
    if (alone && known(t) + known(p) + known(sd_diff) >= 2L) {
      rows$together <- .set_consistent(
        .standard_row(.one_set_check[3], NA_real_, c(NA_real_, NA_real_),
                      NA_real_, NA_real_, fits),
        fits
      )
    }
    # The implied correlation is a reported value only if the user gave one.
    judged <- alone && fits && (known(r) || !is.null(r_range))
    rows$r <- .set_consistent(
      .standard_row(
        "paired t-test: implied pre-post r",
        if (judged && known(r)) r else NA_real_,
        if (judged) allowed else c(NA_real_, NA_real_),
        implied[1], implied[2], NA
      ),
      if (judged) TRUE else NA
    )
  }
  .new_recalc_tbl(dplyr::bind_rows(rows))
}

# Internal: x / y with 0 / 0 as `zero`.
.divide <- function(x, y, zero = 0) if (x == 0 && y == 0) zero else x / y

# Internal: range of |t| for a p in an interval.
.t_size_from_p <- function(p_int, df, two_sided) {
  bounds <- pmin(pmax(p_int, 0), 1)
  if (two_sided) {
    return(stats::qt(rev(bounds) / 2, df, lower.tail = FALSE))
  }
  # either direction: |t| for p, or for 1 - p
  side <- if (bounds[1] >= 0.5) 1 - bounds else rev(bounds)
  pmax(stats::qt(side, df, lower.tail = FALSE), 0)
}

# Internal: range of |x| for x in an interval.
.size_range <- function(x) {
  if (x[1] <= 0 && x[2] >= 0) c(0, max(abs(x))) else sort(abs(x))
}

# Internal: range of t for a mean change and an SD of the change in these intervals.
.t_range <- function(diff, change, n) {
  end <- function(d, up) {
    s <- if ((d > 0) == up) change[1] else change[2]
    .divide(d, s) * sqrt(n)
  }
  c(end(diff[1], FALSE), end(diff[2], TRUE))
}

# Internal: range of SD_diff for SDs in s1 and s2 and a correlation in r. SD_diff falls as
# r rises, and its square is convex in the SDs, so the largest value is at a corner. The
# smallest is at a corner, or on an edge where one SD is r times the other.
.change_sd_range <- function(s1, s2, r) {
  square <- function(a, b, r) pmax(a^2 + b^2 - 2 * r * a * b, 0)
  into <- function(x, int) pmin(pmax(x, int[1]), int[2])
  corners <- expand.grid(a = s1, b = s2)
  a <- c(corners$a, s1, into(r[2] * s2, s1))
  b <- c(corners$b, into(r[2] * s1, s2), s2)
  sqrt(c(min(square(a, b, r[2])), max(square(corners$a, corners$b, r[1]))))
}

# Internal: range of r = (s1^2 + s2^2 - change^2) / (2 s1 s2). It falls as the SD of the
# change rises. In one SD it is convex if the other exceeds the SD of the change, so the
# smallest value can be on an edge.
.implied_r_range <- function(s1, s2, change) {
  s1 <- pmax(s1, 1e-12)
  s2 <- pmax(s2, 1e-12)
  if (is.infinite(change[2])) change[2] <- 1e6 * max(s1, s2)
  implied <- function(a, b, d) (a^2 + b^2 - d^2) / (2 * a * b)
  into <- function(x, int) pmin(pmax(x, int[1]), int[2])
  corners <- expand.grid(a = s1, b = s2)
  turn <- function(b) sqrt(pmax(b^2 - change[2]^2, 0))
  a <- c(corners$a, into(turn(s2), s1), s1)
  b <- c(corners$b, s2, into(turn(s1), s2))
  c(min(implied(a, b, change[2])), max(implied(corners$a, corners$b, change[1])))
}
