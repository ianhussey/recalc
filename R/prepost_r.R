#' Implied pre-post (within-person) correlation from reported SDs
#'
#' For a pre/post (repeated-measures) design the change-score variance is tied
#' to the pre and post SDs and the within-person correlation \eqn{r} by
#' \deqn{Var(change) = SD_{pre}^2 + SD_{post}^2 - 2 r\, SD_{pre} SD_{post},}
#' so a reported change SD pins down \eqn{r}:
#' \deqn{r = (SD_{pre}^2 + SD_{post}^2 - SD_{change}^2) / (2\, SD_{pre} SD_{post}).}
#'
#' This is the analytic inverse of the quantity DeBruine's \pkg{within}
#' package/app obtains by simulation (it builds an exact-statistics sample with
#' \code{faux::rnorm_multi(..., empirical = TRUE)} and solves for \eqn{r} by
#' optimisation); the closed form here avoids optimiser tolerance and returns
#' values outside \eqn{[-1, 1]} so impossibility is visible.
#'
#' \strong{Possibility.} A real change SD must lie in
#' \eqn{[\,|SD_{pre} - SD_{post}|,\ SD_{pre} + SD_{post}\,]} (the \eqn{r = +1}
#' and \eqn{r = -1} limits). When the whole recalculated interval falls above
#' \eqn{+1} or below \eqn{-1}, the three SDs cannot coexist, and
#' \code{consistent} is \code{FALSE} even if no \code{r} was reported. This
#' assumes that all three SDs describe the same participants. Whether a given
#' \eqn{r} is *plausible* (e.g. negative, or near 1) is a separate, measure-
#' dependent judgement left to the caller.
#'
#' Input rounding/truncation is propagated to the recalculated interval by
#' corner enumeration over the per-input preimage intervals (see
#' \code{\link{recalc_rounding}}); exact while the identity is monotone in each
#' input across the (sub-ULP) interval, which holds over typical reporting
#' ranges.
#'
#' @param sd_pre,sd_post,sd_change Numeric. Reported pre, post, and change-score
#'   SDs.
#' @param r Numeric. A reported pre-post correlation to check (optional).
#' @param sd_pre_digits,sd_post_digits,sd_change_digits Integer. Decimal places
#'   each SD was reported to. Required.
#' @param r_digits Integer. Decimal places \code{r} was reported to; required
#'   only when \code{r} is supplied.
#' @param rounding How the reported values were rounded; see
#'   \code{\link{recalc_rounding}}.
#' @return One-row tibble with the standard columns (see
#'   \code{\link{recalc}}): the recalculated
#'   \code{[lower, upper]} interval for the implied \eqn{r}. \code{consistent}
#'   says whether a reported \code{r} lies in that interval or, without one,
#'   whether the interval reaches \eqn{[-1, 1]}, i.e. whether the SDs are
#'   possible together.
#' @examples
#' # Gauhar (2016) TSC-40, change SD 13.01 with the TABLE component SDs:
#' recalc_prepost_r(sd_pre = 6.77, sd_post = 7.45, sd_change = 13.01,
#'                  sd_pre_digits = 2, sd_post_digits = 2, sd_change_digits = 2)
#' # ... and with the (incompatible) TEXT component SDs:
#' recalc_prepost_r(sd_pre = 14.58, sd_post = 7.79, sd_change = 13.01,
#'                  sd_pre_digits = 2, sd_post_digits = 2, sd_change_digits = 2)
#' @family pre-post designs
#' @export
recalc_prepost_r <- function(
  sd_pre,
  sd_post,
  sd_change,
  r = NULL,
  sd_pre_digits = NULL,
  sd_post_digits = NULL,
  sd_change_digits = NULL,
  r_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_prepost_r"))
  .validate_inputs()
  rounding <- .rw_mode(rounding)
  require_digits(
    sd_pre_digits = sd_pre_digits,
    sd_post_digits = sd_post_digits,
    sd_change_digits = sd_change_digits
  )
  if (!is.null(r)) {
    require_digits(r_digits = r_digits)
  }

  inputs <- list(
    sd_pre = interval_from_digits(
      sd_pre,
      sd_pre_digits,
      lo = 0,
      rounding = rounding
    ),
    sd_post = interval_from_digits(
      sd_post,
      sd_post_digits,
      lo = 0,
      rounding = rounding
    ),
    sd_change = interval_from_digits(
      sd_change,
      sd_change_digits,
      lo = 0,
      rounding = rounding
    )
  )
  fn <- function(sd_pre, sd_post, sd_change) {
    (sd_pre^2 + sd_post^2 - sd_change^2) / (2 * sd_pre * sd_post)
  }
  recomp <- .propagate(fn, inputs)
  .implied_r_result(
    "implied pre-post r = (sd_pre^2 + sd_post^2 - sd_change^2) / (2 sd_pre sd_post)",
    r,
    reported_interval(r, r_digits, rounding = rounding),
    recomp
  )
}

# Result row for an implied correlation. One that cannot lie in [-1, 1] for any
# rounding of the inputs is inconsistent whether or not an r was reported.
#' @noRd
.implied_r_result <- function(check, r, reported_int, recomp) {
  box <- attr(recomp, "box")
  attr(recomp, "box") <- NULL
  possible <- .search_box(recomp, c(-1, 1), box$fn, box$inputs)
  feasible <- possible[["upper"]] >= -1 - 1e-9 && possible[["lower"]] <= 1 + 1e-9
  if (is.null(r) || is.na(feasible) || !feasible) {
    out <- recalc_result(check, r, reported_int, possible)
    return(.set_consistent(out, feasible))
  }
  attr(recomp, "box") <- box
  reported_int <- c(max(reported_int[1], -1), min(reported_int[2], 1))
  recalc_result(check, r, reported_int, recomp)
}

#' Change-score SD expected for a given pre-post correlation (reverse direction)
#'
#' \eqn{SD_{change} = \sqrt{SD_{pre}^2 + SD_{post}^2 - 2 r\, SD_{pre} SD_{post}}}.
#' The complement of \code{\link{recalc_prepost_r}}: given component SDs and a
#' correlation, what change SD should appear? Useful for checking a reported
#' change SD against the change SD a normal \eqn{r} (say 0.5) would produce.
#'
#' @inheritParams recalc_prepost_r
#' @param sd_pre,sd_post Numeric. Reported pre-test and post-test SDs.
#' @param sd_pre_digits,sd_post_digits Integer. Decimal places \code{sd_pre} /
#'   \code{sd_post} were reported to. Required.
#' @param r Numeric. Pre-post correlation to assume.
#' @param r_digits Integer. Decimal places \code{r} was reported to. Required.
#' @param sd_change Numeric. A reported change SD to check (optional).
#' @param sd_change_digits Integer. Required only when \code{sd_change} is given.
#' @return One-row tibble with the standard columns (see
#'   \code{\link{recalc}}).
#' @examples
#' recalc_change_sd_from_r(sd_pre = 14.58, sd_post = 7.79, r = 0.46,
#'                         sd_pre_digits = 2, sd_post_digits = 2, r_digits = 2)
#' @family pre-post designs
#' @export
recalc_change_sd_from_r <- function(
  sd_pre,
  sd_post,
  r,
  sd_change = NULL,
  sd_pre_digits = NULL,
  sd_post_digits = NULL,
  r_digits = NULL,
  sd_change_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_change_sd_from_r"))
  .validate_inputs()
  rounding <- .rw_mode(rounding)
  require_digits(
    sd_pre_digits = sd_pre_digits,
    sd_post_digits = sd_post_digits,
    r_digits = r_digits
  )
  if (!is.null(sd_change)) {
    require_digits(sd_change_digits = sd_change_digits)
  }

  inputs <- list(
    sd_pre = interval_from_digits(
      sd_pre,
      sd_pre_digits,
      lo = 0,
      rounding = rounding
    ),
    sd_post = interval_from_digits(
      sd_post,
      sd_post_digits,
      lo = 0,
      rounding = rounding
    ),
    r = interval_from_digits(r, r_digits, lo = -1, hi = 1, rounding = rounding)
  )
  fn <- function(sd_pre, sd_post, r) {
    sqrt(max(sd_pre^2 + sd_post^2 - 2 * r * sd_pre * sd_post, 0))
  }
  recomp <- .propagate(fn, inputs)
  recalc_result(
    "change SD = sqrt(sd_pre^2 + sd_post^2 - 2 r sd_pre sd_post)",
    sd_change,
    reported_interval(sd_change, sd_change_digits, rounding = rounding),
    recomp
  )
}

#' Implied common pre-post correlation from a 2x2 RM-ANOVA interaction F
#'
#' For two timepoints the Group x Time interaction \eqn{F} of a 2 (group) x 2
#' (time) repeated-measures ANOVA equals \eqn{t^2} of an independent-samples
#' test on the change scores, so \eqn{F} fixes the pooled change-score SD
#' \deqn{SD_{pool} = |\bar{d}_1 - \bar{d}_2| / (\sqrt{F}\,\sqrt{1/n_1 + 1/n_2}),}
#' where \eqn{\bar{d}_g} is the group-\eqn{g} mean change. Assuming a single
#' common within-person \eqn{r} across groups, the pooled change variance is
#' linear in \eqn{r} and is solved in closed form. As with
#' \code{\link{recalc_prepost_r}}, an \eqn{r} outside \eqn{[-1, 1]} signals an
#' \eqn{F} incompatible with the reported means and SDs, and \code{consistent}
#' is then \code{FALSE} even if no \code{r} was reported.
#'
#' @param f Numeric. Reported Group x Time interaction F.
#' @param m_pre1,sd_pre1,m_post1,sd_post1,n1 Numeric. Group 1 pre (baseline)
#'   and post means and SDs, and its n.
#' @param m_pre2,sd_pre2,m_post2,sd_post2,n2 Numeric. Group 2 pre and post
#'   means and SDs, and its n.
#' @param f_digits,m_digits,sd_digits Integer. Decimal places F, the means, and
#'   the SDs were reported to. Required. \code{m_digits} and \code{sd_digits} take
#'   one number for all four values, or one for each, in the order pre 1, post 1,
#'   pre 2, post 2. \code{n1}, \code{n2} are treated as exact.
#' @param r,r_digits Optional reported r to check, and its decimal places.
#' @param rounding See \code{\link{recalc_rounding}}.
#' @return One-row tibble with the standard columns (see
#'   \code{\link{recalc}}).
#' @examples
#' # Pu et al. (2026) HAMD-17: F(1,76) = 117.055 -> r ~ 0.885
#' recalc_prepost_r_from_f(
#'   f = 117.055,
#'   m_pre1 = 24.71, sd_pre1 = 4.137, m_post1 = 8.96,  sd_post1 = 5.237,
#'   n1 = 52,
#'   m_pre2 = 24.81, sd_pre2 = 3.774, m_post2 = 15.95, sd_post2 = 5.714,
#'   n2 = 26,
#'   f_digits = 3, m_digits = 2, sd_digits = 3)
#' @family pre-post designs
#' @export
recalc_prepost_r_from_f <- function(
  f,
  m_pre1,
  sd_pre1,
  m_post1,
  sd_post1,
  n1,
  m_pre2,
  sd_pre2,
  m_post2,
  sd_post2,
  n2,
  r = NULL,
  f_digits = NULL,
  m_digits = NULL,
  sd_digits = NULL,
  r_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_prepost_r_from_f"))
  .validate_inputs(vector_ok = c("m", "sd"))
  old_names <- c(
    m1b = "m_pre1", sd1b = "sd_pre1", m1p = "m_post1", sd1p = "sd_post1",
    m2b = "m_pre2", sd2b = "sd_pre2", m2p = "m_post2", sd2p = "sd_post2"
  )
  m1b <- m_pre1
  sd1b <- sd_pre1
  m1p <- m_post1
  sd1p <- sd_post1
  m2b <- m_pre2
  sd2b <- sd_pre2
  m2p <- m_post2
  sd2p <- sd_post2
  rounding <- .rw_mode(rounding)
  require_digits(
    f_digits = f_digits,
    m_digits = m_digits,
    sd_digits = sd_digits
  )
  if (!is.null(r)) {
    require_digits(r_digits = r_digits)
  }

  means <- .intervals(
    c(m1b, m1p, m2b, m2p), .digits_each(m_digits, 4L, "m_digits"),
    rounding = rounding
  )
  names(means) <- c("m1b", "m1p", "m2b", "m2p")
  sds <- .intervals(
    c(sd1b, sd1p, sd2b, sd2p), .digits_each(sd_digits, 4L, "sd_digits"),
    lo = 0, rounding = rounding
  )
  names(sds) <- c("sd1b", "sd1p", "sd2b", "sd2p")
  inputs <- list(
    f = interval_from_digits(f, f_digits, lo = 0, rounding = rounding),
    # The means enter only through |difference in change|, which turns at 0.
    diff_change = .with_zero(c(
      (means$m1p[1] - means$m1b[2]) - (means$m2p[2] - means$m2b[1]),
      (means$m1p[2] - means$m1b[1]) - (means$m2p[1] - means$m2b[2])
    )),
    sd1b = sds$sd1b,
    sd1p = sds$sd1p,
    sd2b = sds$sd2b,
    sd2p = sds$sd2p
  )
  fn <- function(f, diff_change, sd1b, sd1p, sd2b, sd2p) {
    s_pooled <- abs(diff_change) / (sqrt(f) * sqrt(1 / n1 + 1 / n2))
    Nden <- n1 + n2 - 2
    A <- ((n1 - 1) * (sd1b^2 + sd1p^2) + (n2 - 1) * (sd2b^2 + sd2p^2)) / Nden
    B <- ((n1 - 1) * (2 * sd1b * sd1p) + (n2 - 1) * (2 * sd2b * sd2p)) / Nden
    (A - s_pooled^2) / B
  }
  recomp <- .propagate(fn, inputs, na.rm = TRUE)
  .implied_r_result(
    "implied common pre-post r from 2x2 (group x time) RM-ANOVA interaction F",
    r,
    reported_interval(r, r_digits, rounding = rounding),
    recomp
  )
}

#' Recalculate partial eta-squared from an F statistic
#'
#' \eqn{\eta_p^2 = (F\, df_{effect}) / (F\, df_{effect} + df_{error})}. For a
#' 1-df effect this also pins the total N implied by the test
#' (\eqn{df_{error} = N - \#groups}), a useful cross-check against the reported
#' sample size.
#'
#' @param f Numeric. Reported F.
#' @param df_effect,df_error Numeric. Effect and error degrees of freedom.
#' @param f_digits Integer. Decimal places F was reported to. Required.
#' @param partial_eta2,partial_eta2_digits Optional reported partial
#'   eta-squared to check, and its decimal places.
#' @param df_effect_digits,df_error_digits Integer. Decimal places the df were
#'   reported to. The default, \code{Inf}, means that they are exact. Give the decimals if
#'   the df are not whole numbers, for example after a Greenhouse-Geisser or
#'   Huynh-Feldt correction.
#' @param rounding See \code{\link{recalc_rounding}}.
#' @return One-row tibble with the standard columns (see
#'   \code{\link{recalc}}).
#' @examples
#' recalc_partial_eta2_from_f(f = 117.055, df_effect = 1, df_error = 76,
#'                            partial_eta2 = 0.606,
#'                            f_digits = 3, partial_eta2_digits = 3)
#' # with a Greenhouse-Geisser correction the df are rounded too
#' recalc_partial_eta2_from_f(f = 2.35, df_effect = 1.83, df_error = 53.18,
#'                            partial_eta2 = 0.08,
#'                            f_digits = 2, partial_eta2_digits = 2,
#'                            df_effect_digits = 2, df_error_digits = 2)
#' @family pre-post designs
#' @export
recalc_partial_eta2_from_f <- function(
  f,
  df_effect,
  df_error,
  partial_eta2 = NULL,
  f_digits = NULL,
  partial_eta2_digits = NULL,
  df_effect_digits = Inf,
  df_error_digits = Inf,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_partial_eta2_from_f"))
  .validate_inputs()
  rounding <- .rw_mode(rounding)
  require_digits(f_digits = f_digits)
  if (!is.null(partial_eta2)) {
    require_digits(partial_eta2_digits = partial_eta2_digits)
  }

  inputs <- list(
    f = interval_from_digits(f, f_digits, lo = 0, rounding = rounding),
    df_effect = interval_from_digits(df_effect, df_effect_digits, lo = 0,
                                     rounding = rounding),
    df_error = interval_from_digits(df_error, df_error_digits, lo = 0,
                                    rounding = rounding)
  )
  fn <- function(f, df_effect, df_error) (f * df_effect) / (f * df_effect + df_error)
  recomp <- .propagate(fn, inputs)
  recalc_result(
    "partial eta^2 = (F df_effect) / (F df_effect + df_error)",
    partial_eta2,
    reported_interval(partial_eta2, partial_eta2_digits, rounding = rounding),
    recomp
  )
}

