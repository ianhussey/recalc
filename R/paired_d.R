#' Recalculate Cohen's d of a paired t-test
#'
#' "Cohen's *d*" for a paired design can be any of several effect sizes that differ in the
#' SD they divide by. This check tries each of them, with and without Hedges'
#' correction, and names the ones that give the reported value.
#'
#' @details
#' | `d_formulas` | Divides the mean change by | Needs |
#' |---|---|---|
#' | `"dz"` | the SD of the change; also \eqn{t / \sqrt{n}} | `t`, or the mean and SD of the change |
#' | `"dav"` | the root mean of the two variances | means and SDs |
#' | `"drm"` | the SD of the change, divided by \eqn{\sqrt{2(1 - r)}} | means, SDs, and `t`, `sd_diff` or `r` |
#' | `"dav_sd"` | the mean of the two SDs | means and SDs |
#' | `"sd1"`, `"sd2"` | the SD at one time (Becker's *d*, or Glass's delta) | means and SDs |
#'
#' Formulas that the inputs do not allow are left out, so **give the means and SDs as well
#' as `t` if the paper has them**. If only `t` and `n` are given, *d* is compared with d_z
#' alone, and a correct d_av is inconsistent.
#'
#' If the correlation between the measurements is needed and none of `t`, `sd_diff`, `r`
#' and `r_range` is given, any correlation from -1 to 1 is allowed. Almost every *d* is
#' then possible as a d_z.
#'
#' **A wrong *d* often fits another formula.** In a simulation, a d_z that was 20% too large
#' was called inconsistent in about 30% of cases with all formulas allowed, and in 90% with
#' `d_formulas = "dz"`. Set `d_formulas` if the paper says which one it used.
#'
#' **Confidence intervals** of these effect sizes are not checked yet. There are many ways to
#' calculate them, and the checks for them are planned for a later version.
#'
#' **Other packages.** \pkg{effectsize}, \pkg{MOTE}, \pkg{metafor} and \pkg{TOSTER} calculate
#' these effect sizes from data or exact statistics, and \pkg{effectcheck} compares them with
#' reported ones in the text of an article, within a fixed tolerance. This check uses the
#' rounding of each printed number instead.
#'
#' @param d Reported effect size (optional).
#' @param n Number of pairs, or of people in a one-sample test. Exact.
#' @param t Reported *t* (optional).
#' @param m1,m2,sd1,sd2 Mean and SD at each time, or in each condition (optional).
#' @param m_diff,sd_diff Reported mean and SD of the change (optional).
#' @param r,r_range The reported correlation, or a range to allow; see [recalc_paired_t()].
#' @param d_digits,t_digits,m_diff_digits,sd_diff_digits,r_digits Decimal places of each.
#'   Required for each value given.
#' @param m_digits,sd_digits Decimal places: one number, or one for each value.
#' @param d_formulas,hedges_correction Choices to try. `NULL` (default) tries all.
#'   Set them if the paper says what it used. `hedges_correction`: `"none"`,
#'   `"approx"`, `"exact"` or `"exact_2n"` (with \eqn{2(n - 1)} df).
#' @param software Optional: the software the paper used; see [recalc_choices()].
#' @param rounding See [recalc_rounding].
#' @return One-row tibble with the standard columns (see [recalc]). A *d* with the opposite
#'   sign is consistent, and `matched_by` says so.
#' @references
#' Jané, M. B., Xiao, Q., Yeung, S. K., et al. (2024). *Guide to effect sizes and confidence
#' intervals*. <https://matthewbjane.quarto.pub/>
#'
#' Lakens, D. (2013). Calculating and reporting effect sizes to facilitate cumulative science:
#' A practical primer for t-tests and ANOVAs. *Frontiers in Psychology, 4*, 863.
#' \doi{10.3389/fpsyg.2013.00863}
#' @family t-tests and ANOVA
#' @examples
#' # d_z from t and n
#' recalc_paired_d(d = 0.48, d_digits = 2, n = 40, t = 3.02, t_digits = 2)
#' # this d is a d_av
#' recalc_paired_d(
#'   d = 0.43, d_digits = 2, n = 40, t = 3.02, t_digits = 2,
#'   m1 = 24.7, m2 = 21.9, sd1 = 6.1, sd2 = 6.8, m_digits = 1, sd_digits = 1
#' )
#' @export
recalc_paired_d <- function(
  d = NULL,
  n,
  t = NULL,
  m1 = NULL,
  m2 = NULL,
  sd1 = NULL,
  sd2 = NULL,
  m_diff = NULL,
  sd_diff = NULL,
  r = NULL,
  r_range = NULL,
  d_digits = NULL,
  t_digits = NULL,
  m_digits = NULL,
  sd_digits = NULL,
  m_diff_digits = NULL,
  sd_diff_digits = NULL,
  r_digits = NULL,
  d_formulas = NULL,
  hedges_correction = NULL,
  software = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_paired_d"))
  .validate_inputs(vector_ok = c("m", "sd", "r_range"))
  known <- function(x) !is.null(x) && !anyNA(x)
  if (!known(n) || n < 2 || n != round(n)) {
    stop("`n` must be a whole number of 2 or more.", call. = FALSE)
  }
  means <- known(m1) && known(m2)
  sds <- known(sd1) && known(sd2)
  has_diff <- means || known(m_diff)
  if (!known(t) && !(has_diff && (sds || known(sd_diff)))) {
    stop("Give `t`, or the means and SDs (`m1`, `m2`, `sd1`, `sd2`), or `m_diff` and ",
         "`sd_diff`.", call. = FALSE)
  }
  .need_digits(
    list(d, t, if (means) c(m1, m2), if (sds) c(sd1, sd2), m_diff, sd_diff, r),
    list(d_digits = d_digits, t_digits = t_digits, m_digits = m_digits,
         sd_digits = sd_digits, m_diff_digits = m_diff_digits,
         sd_diff_digits = sd_diff_digits, r_digits = r_digits)
  )
  if (!is.null(r_range)) {
    if (length(r_range) != 2L || anyNA(r_range) || r_range[1] > r_range[2] ||
          any(abs(r_range) > 1)) {
      stop("`r_range` must be c(lowest, highest), between -1 and 1.", call. = FALSE)
    }
    if (known(r)) stop("Give `r` or `r_range`, not both.", call. = FALSE)
  }
  set <- .set_by_user(
    list(d_formulas = d_formulas, hedges_correction = hedges_correction),
    c("d_formulas", "hedges_correction")
  )
  software <- .match_software(software)
  formulas <- .all_or(d_formulas, c("dz", "dav", "drm", "dav_sd", "sd1", "sd2"))
  corrections <- .all_or(hedges_correction, c("none", "approx", "exact", "exact_2n"))
  rounding <- .rw_mode(rounding)
  int <- function(x, digits, ...) {
    if (known(x)) interval_from_digits(x, digits, ..., rounding = rounding)
  }
  m <- if (means) .intervals(c(m1, m2), m_digits, rounding = rounding)
  s <- if (sds) .intervals(c(sd1, sd2), sd_digits, lo = 0, rounding = rounding)
  values <- list(
    n = n,
    t = int(t, t_digits),
    diff = if (known(m_diff)) {
      int(m_diff, m_diff_digits)
    } else if (means) {
      c(m[[1]][1] - m[[2]][2], m[[1]][2] - m[[2]][1])
    },
    s1 = s[[1]], s2 = s[[2]],
    change = int(sd_diff, sd_diff_digits, lo = 0),
    r = if (known(r)) {
      int(r, r_digits, lo = -1, hi = 1)
    } else if (!is.null(r_range)) {
      r_range
    } else {
      c(-1, 1)
    }
  )
  possible <- .paired_d_ranges(values, formulas)
  if (length(possible) == 0L) {
    stop("The formula in `d_formulas` needs ",
         if (has_diff && sds) "`t`, `sd_diff` or `r`." else "the means and SDs.",
         call. = FALSE)
  }
  d_int <- reported_interval(d, d_digits, rounding = rounding)
  factors <- vapply(corrections, .paired_J, numeric(1), n = n)
  factors <- factors[!is.na(factors)]
  run <- function(possible) {
    .effect_row("paired t-test: d", possible, factors, d, d_int, "paired Cohen's d",
                software, set)
  }
  row <- run(possible)
  if (row$consistent %in% FALSE && (sds || known(sd_diff))) {
    # the same if the SDs were SEs
    as_se <- values
    for (nm in c("s1", "s2", "change")) {
      if (!is.null(as_se[[nm]])) as_se[[nm]] <- as_se[[nm]] * sqrt(n)
    }
    if (run(.paired_d_ranges(as_se, formulas))$consistent) {
      row$verdict <- .fits_if_se
      row$matched_by <- "if the SDs were SEs"
    }
  }
  row
}

# Internal: Hedges' correction for n pairs. TOSTER and others use 2(n - 1) df.
.paired_J <- function(type, n) {
  if (type == "exact_2n") .hedges_J(2 * (n - 1), "exact") else .hedges_J(n - 1, type)
}

# Internal: the uncorrected d that each formula can give, as a list with the `formula` and
# range `d` of each.
#
# A reported t fixes the ratio of the mean change to its SD. If it does not agree with the
# means and SDs, one of them is wrong. That is for recalc_paired_t() to say, so a d that
# follows from either is possible here.
.paired_d_ranges <- function(v, formulas) {
  root_n <- sqrt(v$n)
  sds <- !is.null(v$s1)
  change <- v$change
  if (sds) {
    allowed <- .change_sd_range(v$s1, v$s2, v$r)
    change <- if (is.null(change)) {
      allowed
    } else if (.overlaps(change, allowed)) {
      c(max(change[1], allowed[1]), min(change[2], allowed[2]))
    } else {
      change
    }
  }
  t <- v$t
  dz <- list()
  if (!is.null(v$diff) && !is.null(change)) {
    dz <- list(.t_range(v$diff, change, v$n) / root_n)
    if (!is.null(t)) {
      if (!.overlaps(t / root_n, dz[[1]]) && .overlaps(-rev(t) / root_n, dz[[1]])) {
        t <- -rev(t)
      }
      from_t <- t / root_n
      if (.overlaps(from_t, dz[[1]])) {
        dz <- list(c(max(from_t[1], dz[[1]][1]), min(from_t[2], dz[[1]][2])))
        # the SD of the change that t implies
        ends <- .size_range(v$diff) * root_n
        size <- .size_range(t)
        implied <- c(.divide(ends[1], size[2]), .divide(ends[2], size[1], Inf))
        if (.overlaps(implied, change)) {
          change <- c(max(change[1], implied[1]), min(change[2], implied[2]))
        }
      } else {
        dz <- c(dz, list(from_t))
      }
    }
  } else if (!is.null(t)) {
    dz <- list(t / root_n)
  }
  out <- list()
  add <- function(formula, d) {
    if (formula %in% formulas) {
      out[[length(out) + 1L]] <<- list(formula = formula, d = unname(d))
    }
  }
  for (x in dz) add("dz", x)
  if (is.null(v$diff) || !sds) return(out)
  s <- lapply(v[c("s1", "s2")], pmax, 1e-12)
  r <- .implied_r_range(s$s1, s$s2, change)
  r <- if (.overlaps(r, v$r)) c(max(r[1], v$r[1]), min(r[2], v$r[2])) else v$r
  over <- function(fn) {
    range(unlist(.corner_values(function(diff, a, b) diff / fn(a, b),
                                list(diff = v$diff, a = s$s1, b = s$s2))))
  }
  add("dav", over(function(a, b) sqrt((a^2 + b^2) / 2)))
  add("dav_sd", over(function(a, b) (a + b) / 2))
  add("sd1", over(function(a, b) a))
  add("sd2", over(function(a, b) b))
  # d_rm falls as r rises, and is d / SD whatever r is if the SDs are equal. In one SD it
  # can turn inside the box, so points where one SD is r times the other, or the SDs are
  # equal, are tried too.
  into <- function(x, int) pmin(pmax(x, int[1]), int[2])
  grid <- expand.grid(a = seq(s$s1[1], s$s1[2], length.out = 5L),
                      b = seq(s$s2[1], s$s2[2], length.out = 5L), r = unique(r))
  grid <- rbind(grid, expand.grid(a = into(s$s2, s$s1), b = s$s2, r = unique(r)),
                expand.grid(a = s$s1, b = into(s$s1, s$s2), r = unique(r)))
  square <- (1 - grid$r) * 2 / (grid$a^2 + grid$b^2 - 2 * grid$r * grid$a * grid$b)
  # r = 1 with equal SDs: the limit is 1 / SD^2
  square[!is.finite(square)] <- (1 / grid$a^2)[!is.finite(square)]
  square <- sqrt(range(pmax(square, 0)))
  add("drm", range(outer(v$diff, square)))
  out
}

# Internal: the row for an effect size. `possible` is a list of ranges of the uncorrected
# effect size, with the formula of each, and `factors` the small-sample corrections.
.effect_row <- function(check, possible, factors, d, d_int, quantity, software, set) {
  combos <- expand.grid(i = seq_along(possible), j = names(factors),
                        stringsAsFactors = FALSE)
  formula <- vapply(possible, `[[`, "", "formula")[combos$i]
  methods <- paste(formula, combos$j, sep = "|")
  ranges <- lapply(seq_len(nrow(combos)), function(k) {
    possible[[combos$i[k]]]$d * factors[[combos$j[k]]]
  })
  row_for <- function(ranges) {
    all <- range(unlist(ranges))
    if (anyNA(d_int)) {
      return(.standard_row(check, NULL, d_int, all[1], all[2], NA))
    }
    fits <- vapply(ranges, .overlaps, logical(1), b = d_int)
    row <- .standard_row(check, d, d_int, all[1], all[2], any(fits))
    row <- .with_verdict(row, .judge(
      methods, c("d_formula", "hedges_correction"), quantity, fits, any(fits), software, set
    ))
    .distance_to(row, ranges)
  }
  row <- row_for(ranges)
  if (row$consistent %in% FALSE) {
    row <- .either_sign(row, row_for(lapply(ranges, function(x) -rev(x))))
  }
  row
}

# Internal: `last_digits_off` measured to the nearest of several ranges.
.distance_to <- function(row, ranges) {
  .with_distance(row, lower = vapply(ranges, `[`, numeric(1), 1L),
                 upper = vapply(ranges, `[`, numeric(1), 2L))
}

# Internal: the choices the user set, or all of them.
.all_or <- function(x, choices) {
  if (is.null(x)) choices else match.arg(x, choices, several.ok = TRUE)
}
