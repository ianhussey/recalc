#' Recalculate a one-sample t-test from the mean, SD and n
#'
#' Recalculates *t*, *p* and Cohen's *d* of a test of one mean against a fixed value, such
#' as the midpoint of a scale, chance performance or a published norm.
#'
#' @details
#' \deqn{t = \frac{M - \mu}{SD / \sqrt{n}}, \quad d = \frac{M - \mu}{SD}}{t = (M - mu) /
#' (SD / sqrt(n)), d = (M - mu) / SD}
#'
#' **Relation to the paired *t*-test.** A paired *t*-test is a one-sample test of the change
#' scores, so *t* and *p* are calculated by [recalc_paired_t()], with `sd` as the SD of the
#' change. No correlation is involved, so nothing about the data has to be assumed.
#'
#' **Cohen's *d*.** The formula is the same as for d_z in a paired design, and
#' \eqn{d = t / \sqrt{n}}{d = t / sqrt(n)}. The meaning is not the same. Here the SD is that
#' of the scores themselves, so *d* is in the units of differences between people, as d_av
#' is, and can be compared with it. d_z is in units of the SD of the change, which also
#' depends on the correlation between the two measurements. The *d* checked here has the sample
#' SD as its denominator. A *d* divided by the SD of the population, for example 15 for
#' an IQ, can be inconsistent without being wrong.
#'
#' The confidence interval of *d* is not checked yet. There are many ways to calculate it,
#' so an interval that one method does not give is not necessarily wrong.
#'
#' **The test value.** `mu` is taken as exact, because a test uses the number that was
#' typed in. This holds for a scale midpoint. If the paper prints a rounded norm and the test may have
#' used more decimals, give `mu_digits`.
#'
#' If two or more of *t*, *p* and *d* are reported and each is consistent, another row asks
#' whether one set of unrounded values gives them all.
#'
#' For the confidence interval of the mean, or of its difference from `mu`, see
#' [recalc_estimate_ci_p()] with `df = n - 1`.
#'
#' @param m,sd Mean and SD of the scores. If the paper gives the difference from the test
#'   value instead of the mean, give it as `m`, with `mu = 0`.
#' @param n Number of people. Exact.
#' @param mu The value the mean was tested against.
#' @param m_digits,sd_digits Decimal places of `m` and `sd`.
#' @param t,p,d Reported *t*, *p* and Cohen's *d* (or Hedges' *g*). At least one is needed.
#' @param t_digits,p_digits,d_digits Decimal places of each. Required for each value given,
#'   except a *p* reported as an inequality.
#' @param mu_digits Decimal places of `mu`. `Inf` (default) means that it is exact.
#' @param p_op How *p* was reported: `"eq"`, `"lt"`, `"le"`, `"gt"` or `"ge"`.
#' @param hedges_correction Which small-sample corrections of *d* to try: any of `"none"`,
#'   `"approx"` and `"exact"`. `NULL` (default) tries all.
#' @param alternative `"two.sided"` or `"one.sided"`.
#' @param direction `NULL` (default) accepts a *t* or *d* with either sign.
#'   `"m_minus_mu"` or `"mu_minus_m"` allows that order only.
#' @param rounding See [recalc_rounding].
#' @return A tibble with the standard columns (see [recalc]): a row for each of `t`, `p` and
#'   `d` that was given, and one for all of them together.
#' @family t-tests and ANOVA
#' @examples
#' # ratings on a 1 to 7 scale, tested against the midpoint
#' recalc_one_sample_t(
#'   m = 4.52, sd = 1.31, n = 48, mu = 4, m_digits = 2, sd_digits = 2,
#'   t = 2.75, t_digits = 2, p = 0.008, p_digits = 3, d = 0.40, d_digits = 2
#' )
#' @export
recalc_one_sample_t <- function(
  m,
  sd,
  n,
  mu,
  m_digits = NULL,
  sd_digits = NULL,
  t = NULL,
  t_digits = NULL,
  p = NULL,
  p_digits = NULL,
  p_op = "eq",
  d = NULL,
  d_digits = NULL,
  mu_digits = Inf,
  hedges_correction = NULL,
  alternative = "two.sided",
  direction = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_one_sample_t"))
  .validate_inputs()
  known <- function(x) !is.null(x) && !is.na(x)
  p_op <- match.arg(p_op, .p_op_choices)
  two_sided <- .match_tails(alternative)
  orders <- c(m_minus_mu = "m1_minus_m2", mu_minus_m = "m2_minus_m1")
  if (!is.null(direction)) direction <- match.arg(direction, names(orders))
  if (!known(m) || !known(sd) || !known(mu)) {
    stop("Give `m`, `sd` and `mu`.", call. = FALSE)
  }
  if (!known(n) || n < 2 || n != round(n)) {
    stop("`n` must be a whole number of 2 or more.", call. = FALSE)
  }
  if (!known(t) && !known(p) && !known(d)) {
    stop("Give at least one of `t`, `p` and `d` to check.", call. = FALSE)
  }
  .need_digits(
    list(m, sd, mu, t, if (p_op == "eq") p, d),
    list(m_digits = m_digits, sd_digits = sd_digits, mu_digits = mu_digits,
         t_digits = t_digits, p_digits = p_digits, d_digits = d_digits)
  )
  hedges <- if (is.null(hedges_correction)) {
    c("none", "approx", "exact")
  } else {
    match.arg(hedges_correction, c("none", "approx", "exact"), several.ok = TRUE)
  }
  rounding <- .rw_mode(rounding)

  rows <- NULL
  if (known(t) || known(p)) {
    # M and mu are given as the two means, not as their difference, because a mean that
    # was truncated is not the same as a truncated difference.
    rows <- recalc_paired_t(
      m1 = m, m2 = mu, m_digits = c(m_digits, mu_digits), n = n,
      sd_diff = sd, sd_diff_digits = sd_digits,
      t = t, t_digits = t_digits, p = p, p_digits = p_digits, p_op = p_op,
      alternative = alternative,
      direction = if (!is.null(direction)) orders[[direction]],
      rounding = rounding
    )
    rows$check <- sub("^paired t-test", "one-sample t-test", rows$check)
    rows$matched_by <- sub("if the SDs were SEs", "if the SD were an SE",
                           rows$matched_by, fixed = TRUE)
  }

  at <- .intervals(c(m, mu), c(m_digits, mu_digits), rounding = rounding)
  sd_int <- interval_from_digits(sd, sd_digits, lo = 0, rounding = rounding)
  ratio <- .t_range(c(at[[1]][1] - at[[2]][2], at[[1]][2] - at[[2]][1]), sd_int, 1)
  t_int <- if (known(t)) interval_from_digits(t, t_digits, rounding = rounding)
  from_t <- c(p = FALSE, d = FALSE)
  if (known(d)) {
    d_int <- interval_from_digits(d, d_digits, rounding = rounding)
    factors <- .one_sample_d_factors(n, hedges)
    row_for <- function(sign) {
      .one_sample_d_row(d, d_int, sort(sign * ratio), factors,
                        set = .set_by_user(list(hedges_correction = hedges_correction),
                                           "hedges_correction"))
    }
    row <- row_for(if (identical(direction, "mu_minus_m")) -1 else 1)
    if (is.null(direction) && row$consistent %in% FALSE) {
      row <- .either_sign(row, row_for(-1))
    }
    # d may have been worked out from the printed t
    if (known(t) && rows$consistent[1] %in% TRUE) {
      given <- t / sqrt(n) * factors$factor[factors$sd_interpretation == "sd"]
      if (is.null(direction)) given <- c(given, -given)
      from_t["d"] <- any(.at_least(given, d_int[1]) & .at_least(d_int[2], given))
      if (row$consistent %in% FALSE) row <- .from_reported_t(row, given)
    }
    rows <- dplyr::bind_rows(rows, row)
  }
  rows$matched_by <- sub("(M2 - M1)", "(mu - M)", rows$matched_by, fixed = TRUE)

  # t, p and d are all functions of (M - mu) / SD, so they fit together if one value of
  # that ratio is in the range that each of them allows.
  if (known(t) + known(p) + known(d) >= 2L && !any(rows$consistent %in% FALSE)) {
    size <- .size_range(ratio) * sqrt(n)
    narrow <- function(range) c(max(size[1], range[1]), min(size[2], range[2]))
    if (known(t)) size <- narrow(.size_range(t_int))
    if (known(p)) {
      p_int <- reported_interval(p, p_digits, p_op, rounding)
      if (known(t) && p_op == "eq") {
        given <- stats::pt(-abs(t), n - 1)
        given <- if (two_sided) 2 * given else c(given, 1 - given)
        from_t["p"] <- any(.at_least(given, p_int[1]) & .at_least(p_int[2], given))
      }
      if (!from_t[["p"]]) size <- narrow(.t_size_from_p(p_int, n - 1, two_sided))
    }
    fits <- .at_least(size[2], size[1])
    if (fits && known(d) && !from_t[["d"]]) {
      scale <- factors$factor[factors$sd_interpretation == "sd"]
      fits <- any(vapply(scale, function(k) {
        .overlaps(size, .size_range(d_int) * sqrt(n) / k)
      }, logical(1)))
    }
    rows <- dplyr::bind_rows(rows, .set_consistent(
      .standard_row(.one_set_check[5], NA_real_, c(NA_real_, NA_real_),
                    NA_real_, NA_real_, fits),
      fits
    ))
  }
  .new_recalc_tbl(rows)
}

# Internal: what (M - mu) / SD is multiplied by to give d, for each combination of choices.
.one_sample_d_factors <- function(n, hedges) {
  out <- expand.grid(
    d_formula = c("sample_sd", "n_divisor"), hedges_correction = hedges,
    sd_interpretation = c("sd", "se_converted"), stringsAsFactors = FALSE
  )
  # with n = 2 there is no correction
  J <- vapply(out$hedges_correction, function(type) {
    if (type == "none") 1 else .hedges_J(n - 1, type)
  }, numeric(1))
  out$factor <- J * ifelse(out$d_formula == "n_divisor", sqrt(n / (n - 1)), 1) /
    ifelse(out$sd_interpretation == "se_converted", sqrt(n), 1)
  out[!is.na(out$factor), ]
}

# Internal: the row for a reported d, given the range of (M - mu) / SD.
.one_sample_d_row <- function(d, d_int, ratio, factors, set) {
  cols <- c("d_formula", "hedges_correction", "sd_interpretation")
  lower <- ratio[1] * factors$factor
  upper <- ratio[2] * factors$factor
  reached <- .at_least(upper, d_int[1]) & .at_least(d_int[2], lower)
  correct <- factors$sd_interpretation == "sd"
  row <- .standard_row("one-sample t-test: d", d, d_int, min(lower[correct]),
                       max(upper[correct]), any(reached))
  row <- .with_verdict(row, .judge(
    do.call(paste, c(factors[cols], sep = "|")), cols, "one-sample d", reached,
    any(reached), set = set
  ))
  .with_distance(row, lower[correct], upper[correct])
}
