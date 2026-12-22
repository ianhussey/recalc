#' Recalculate overall N, mean, and SD from subgroup statistics
#'
#' Identities:
#' \deqn{N = \sum_g n_g}
#' \deqn{M = \sum_g n_g M_g / N}
#' \deqn{\text{SD}^2 = \big(\sum_g (n_g - 1) s_g^2 + \sum_g n_g (M_g - M)^2\big)
#'                   / (N - 1)}
#'
#' The SD identity is the total-variance decomposition (within + between SS).
#' The textbook "pooled SD" formula
#' \eqn{\sqrt{\sum_g (n_g - 1) s_g^2 / \sum_g (n_g - 1)}} equals total SD only
#' when subgroup means coincide; using it as a check would false-flag any
#' paper whose subgroup means differ.
#'
#' Mismatch is a forensic signal: subgroup statistics were not computed from
#' the same observations as the overall statistics, a subgroup is missing or
#' misreported, or rounding was applied differently across rows.
#'
#' @param n Integer vector of subgroup sample sizes.
#' @param m Numeric vector of subgroup means.
#' @param sd Numeric vector of subgroup SDs (optional; if `NULL`
#'   the SD row is omitted).
#' @param overall_n,overall_m,overall_sd Reported overall values (optional).
#' @param n_digits,m_digits,sd_digits Integer. Number of decimal places each
#'   value was reported to. `m_digits` and `sd_digits` have no defaults:
#'   the caller must specify the precision of every value they supply.
#'   `sd_digits` is required only when
#'   `sd` is provided.
#'   Sample sizes are exact counts, so `n_digits` defaults to `Inf` (a
#'   zero-width interval). `n_digits = 0` treats each n as rounded to the
#'   nearest integer (+/-0.5), which lets a reported N that differs from the sum of
#'   the subgroup ns by up to (k + 1)/2 pass as consistent, and doubles the
#'   number of rounding corners per n.
#'   `m_digits` and `sd_digits` take one number for all subgroups, or one per
#'   subgroup.
#' @param overall_m_digits,overall_sd_digits Integer. Number of decimal places
#'   `overall_m` and `overall_sd` were reported to, if it differs from the
#'   subgroups. By default `m_digits` and `sd_digits` are used.
#' @return Tibble with one row per checked quantity.
#' @examples
#' recalc_total_from_subgroups(
#'   n    = c(16, 16),
#'   m = c(4.50, 4.90),
#'   sd   = c(2.30, 2.50),
#'   overall_n = 32, overall_m = 4.70, overall_sd = 2.42,
#'   n_digits = Inf, m_digits = 2, sd_digits = 2
#' )
#' @family subgroups
#' @export
#' @param rounding See \code{\link{recalc_rounding}} for the accepted values.
recalc_total_from_subgroups <- function(
  n,
  m,
  sd = NULL,
  overall_n = NULL,
  overall_m = NULL,
  overall_sd = NULL,
  n_digits = Inf,
  m_digits = NULL,
  sd_digits = NULL,
  overall_m_digits = NULL,
  overall_sd_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_total_from_subgroups"))
  .validate_inputs(vector_ok = c("n", "m", "sd"))
  subgroup_ns <- n
  subgroup_means <- m
  subgroup_sds <- sd
  overall_mean <- overall_m
  mean_digits <- m_digits
  require_digits(mean_digits = mean_digits)
  if (!is.null(subgroup_sds)) {
    require_digits(sd_digits = sd_digits)
  }

  k <- length(subgroup_ns)
  .same_length(n = subgroup_ns, m = subgroup_means, sd = subgroup_sds)
  overall_m_digits <- .overall_digits(
    overall_m_digits, mean_digits, overall_mean, "m_digits"
  )
  overall_sd_digits <- .overall_digits(
    overall_sd_digits, sd_digits, overall_sd, "sd_digits"
  )
  .need_at_least(k, 2, "subgroups")

  n_names <- paste0("n", seq_len(k))
  m_names <- paste0("m", seq_len(k))
  inputs_nm <- c(
    setNames(.intervals(subgroup_ns, n_digits), n_names),
    setNames(
      .intervals(subgroup_means, mean_digits, rounding = rounding),
      m_names
    )
  )

  recomp_N <- .propagate(
    fn = function(...) sum(unlist(list(...))),
    inputs = inputs_nm[n_names]
  )
  # The overall mean rises with every subgroup mean, so they move together.
  means_at <- .move_together(subgroup_means, mean_digits, rounding = rounding)
  recomp_M <- .propagate(
    fn = function(...) {
      args <- list(...)
      ns <- unlist(args[n_names])
      sum(ns * means_at(args$m_pos)) / sum(ns)
    },
    inputs = c(inputs_nm[n_names], list(m_pos = c(0, 1)))
  )

  out <- dplyr::bind_rows(
    recalc_result(
      "E1: N = sum n_g",
      overall_n,
      reported_interval(overall_n, n_digits, rounding = rounding),
      recomp_N
    ),
    recalc_result(
      "E1: M = (sum n_g M_g) / N",
      overall_mean,
      reported_interval(overall_mean, overall_m_digits, rounding = rounding),
      recomp_M
    )
  )

  subgroup_sds <- .sd_of_one(subgroup_sds, subgroup_ns, n_digits)
  if (!is.null(subgroup_sds)) {
    # The overall SD rises with every subgroup SD, so they move together. (It
    # does not rise or fall with every mean.)
    sds_at <- .move_together(subgroup_sds, sd_digits, lo = 0,
                             rounding = rounding)
    recomp_SD <- .propagate(
      fn = function(...) {
        args <- list(...)
        ns <- unlist(args[n_names])
        ms <- unlist(args[m_names])
        ss <- sds_at(args$s_pos)
        N <- sum(ns)
        M <- sum(ns * ms) / N
        # an n of 1 has no within-group part, and may be rounded below 1
        within_ss <- sum(pmax(ns - 1, 0) * ss^2)
        between_ss <- sum(ns * (ms - M)^2)
        sqrt((within_ss + between_ss) / (N - 1))
      },
      inputs = c(inputs_nm, list(s_pos = c(0, 1)))
    )
    out <- dplyr::bind_rows(
      out,
      recalc_result(
        "E1: SD = sqrt((sum (n_g-1) s_g^2 + sum n_g (M_g - M)^2) / (N - 1))",
        overall_sd,
        reported_interval(overall_sd, overall_sd_digits, rounding = rounding),
        recomp_SD
      )
    )
  }
  out
}

#' Derive the implied N, mean, and SD of an unreported subgroup
#'
#' Given the overall N, M, and (optionally) SD and the reported subgroups,
#' invert the aggregation identities used by [recalc_total_from_subgroups()]
#' to recover what an unreported \eqn{k}-th subgroup would have to be for the
#' reported totals to be consistent.
#'
#' \deqn{n_\star = N - \sum_g n_g}
#' \deqn{M_\star = (N M - \sum_g n_g M_g) / n_\star}
#' \deqn{s_\star^2 = \big((N - 1) \text{SD}^2 - \sum_g (n_g - 1) s_g^2
#'                     - n_\star (M_\star - M)^2 - \sum_g n_g (M_g - M)^2\big)
#'                  / (n_\star - 1)}
#'
#' The `consistent` column reports physical-feasibility checks on the implied
#' missing-subgroup statistics:
#'
#' \describe{
#'   \item{`n_miss`}{`TRUE` iff the recalculated interval reaches \eqn{\geq 1}
#'         (i.e. some rounding makes the missing group non-empty); `FALSE`
#'         if the reported subgroup Ns already saturate or exceed
#'         `overall_n`.}
#'   \item{`M_miss`}{When `scale_min` and `scale_max` are supplied, `TRUE`
#'         iff the recalculated interval intersects `[scale_min, scale_max]`.
#'         `NA` when scale endpoints are not supplied (no bound to check).}
#'   \item{`SD_miss`}{The implied variance (not the SD) is propagated over the
#'         rounding box. `FALSE`, with `NaN` bounds, if the implied variance
#'         is negative at every corner, so no real subgroup reconciles the
#'         reported values. If it is negative at only some corners, a variance
#'         of 0 is attainable, and the SD interval starts at 0. A missing
#'         group of exactly one participant has no SD (bounds `NA`); it is
#'         `TRUE` if the leftover sum of squares can be exactly 0, which a
#'         single participant requires. When `scale_min`
#'         and `scale_max` are supplied, additionally `FALSE` if the implied
#'         SD exceeds the largest SD attainable over the rounding box by any
#'         sample of \eqn{n_\star} values on `[scale_min, scale_max]` with
#'         mean \eqn{M_\star}, as computed by [strait::sd_bounds()]. This
#'         bound is sharper than the Bhatia-Davis bound (Bhatia & Davis, 2000)
#'         used before recalc 0.8.4. It needs the 'strait' package.}
#' }
#'
#' @param n,m Numeric vectors. Statistics for the
#'   \eqn{k - 1} reported subgroups.
#' @param sd Numeric vector (optional).
#' @param overall_n,overall_m,overall_sd Numeric. Reported overall values.
#'   `overall_sd` is required to derive the SD row.
#' @param scale_min,scale_max Numeric. Optional logical endpoints of the
#'   measurement scale (e.g. `1` and `7` for a 7-point Likert). When supplied,
#'   the `M_miss` row is checked against `[scale_min, scale_max]` and the
#'   `SD_miss` row is additionally checked against the largest attainable SD
#'   from [strait::sd_bounds()], which needs the 'strait' package. Both must
#'   be supplied together.
#' @param n_digits,m_digits,sd_digits Integer. Number of decimal places each
#'   value was reported to. `m_digits` and `sd_digits` have no defaults:
#'   the caller must specify the precision of every value they supply.
#'   `sd_digits` is required only when
#'   `sd` and `overall_sd` are provided.
#'   Sample sizes are exact counts, so `n_digits` defaults to `Inf` (a
#'   zero-width interval). `n_digits = 0` treats each n as rounded to the
#'   nearest integer (+/-0.5), which lets a reported N that differs from the sum of
#'   the subgroup ns by up to (k + 1)/2 pass as consistent, and doubles the
#'   number of rounding corners per n.
#'   `m_digits` and `sd_digits` take one number for all subgroups, or one per
#'   subgroup.
#' @param overall_m_digits,overall_sd_digits Integer. Number of decimal places
#'   `overall_m` and `overall_sd` were reported to, if it differs from the
#'   subgroups. By default `m_digits` and `sd_digits` are used.
#' @return Tibble with one row per derived quantity. The `consistent` column
#'   reports the feasibility verdicts described in Details; `reported`
#'   columns remain `NA` (there is no reported missing-group value).
#' @references
#'   Bhatia, R., & Davis, C. (2000). A better bound on the variance.
#'   *American Mathematical Monthly*, 107(4), 353-357.
#' @examples
#' # 7-point Likert: bound checks via the scale endpoints (needs 'strait')
#' if (requireNamespace("strait", quietly = TRUE)) {
#'   recalc_missing_subgroup(
#'     n = 50,
#'     m = 3.50,
#'     sd = 1.40,
#'     overall_n = 100, overall_m = 4.50, overall_sd = 1.50,
#'     scale_min = 1, scale_max = 7,
#'     n_digits = Inf, m_digits = 2, sd_digits = 2
#'   )
#' }
#' @family subgroups
#' @export
#' @param rounding See \code{\link{recalc_rounding}} for the accepted values.
recalc_missing_subgroup <- function(
  n,
  m,
  sd = NULL,
  overall_n,
  overall_m,
  overall_sd = NULL,
  scale_min = NULL,
  scale_max = NULL,
  n_digits = Inf,
  m_digits = NULL,
  sd_digits = NULL,
  overall_m_digits = NULL,
  overall_sd_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_missing_subgroup"))
  .validate_inputs(vector_ok = c("n", "m", "sd"))
  reported_ns <- n
  reported_means <- m
  reported_sds <- sd
  overall_mean <- overall_m
  mean_digits <- m_digits
  require_digits(mean_digits = mean_digits)
  if (!is.null(reported_sds) && !is.null(overall_sd)) {
    require_digits(sd_digits = sd_digits)
  }

  has_scale <- !is.null(scale_min) || !is.null(scale_max)
  if (has_scale) {
    if (is.null(scale_min) || is.null(scale_max)) {
      stop("scale_min and scale_max must both be supplied (or both NULL).")
    }
    if (!(scale_min < scale_max)) {
      stop("scale_min must be strictly less than scale_max.")
    }
  }

  k <- length(reported_ns)
  .same_length(n = reported_ns, m = reported_means, sd = reported_sds)
  overall_m_digits <- .overall_digits(
    overall_m_digits, mean_digits, overall_mean, "m_digits"
  )
  overall_sd_digits <- .overall_digits(
    overall_sd_digits, sd_digits, overall_sd, "sd_digits"
  )
  .need_at_least(k, 1, "reported subgroups")

  n_names <- paste0("n", seq_len(k))
  m_names <- paste0("m", seq_len(k))
  inputs_nm <- c(
    list(
      N = interval_from_digits(overall_n, n_digits, rounding = rounding),
      M = interval_from_digits(overall_mean, overall_m_digits, rounding = rounding)
    ),
    setNames(.intervals(reported_ns, n_digits), n_names),
    setNames(
      .intervals(reported_means, mean_digits, rounding = rounding),
      m_names
    )
  )

  recomp_n <- .propagate(
    fn = function(...) {
      args <- list(...)
      args$N - sum(unlist(args[n_names]))
    },
    inputs = inputs_nm[c("N", n_names)]
  )
  # The reported subgroups' means all move the implied mean the same way.
  means_at <- .move_together(reported_means, mean_digits, rounding = rounding)
  recomp_m <- .propagate(
    fn = function(...) {
      args <- list(...)
      N <- args$N
      ns <- unlist(args[n_names])
      (N * args$M - sum(ns * means_at(args$m_pos))) / (N - sum(ns))
    },
    inputs = c(inputs_nm[c("N", "M", n_names)], list(m_pos = c(0, 1)))
  )

  out <- dplyr::bind_rows(
    recalc_result(
      "E2: n_miss = N - sum n_g",
      NULL,
      c(NA_real_, NA_real_),
      recomp_n
    ),
    recalc_result(
      "E2: M_miss = (N M - sum n_g M_g) / n_miss",
      NULL,
      c(NA_real_, NA_real_),
      recomp_m
    )
  )

  # n_miss feasibility: must reach >= 1 at some rounding
  # (a missing input gives a missing verdict, here and below)
  no_n <- anyNA(c(reported_ns, overall_n))
  no_m <- no_n || anyNA(c(reported_means, overall_mean))
  out$consistent[1] <- if (no_n) NA else .at_least(recomp_n[["upper"]], 1)
  # M_miss feasibility: intersects [scale_min, scale_max] (if scale supplied)
  if (has_scale) {
    out$consistent[2] <- if (no_m) {
      NA
    } else {
      isTRUE(
        .at_least(recomp_m[["upper"]], scale_min) &&
          .at_least(scale_max, recomp_m[["lower"]])
      )
    }
  } else {
    out$consistent[2] <- NA
  }
  if (!no_m && recomp_n[["upper"]] < 1) {
    # nobody is missing, so there is no mean to imply (dividing by an n of 0)
    out$recalculated_lower[2] <- out$recalculated_upper[2] <- NA_real_
    out$consistent[2] <- NA
  }

  reported_sds <- .sd_of_one(reported_sds, reported_ns, n_digits)
  if (!is.null(reported_sds) && !is.null(overall_sd) &&
        (no_m || anyNA(c(reported_sds, overall_sd)))) {
    nothing <- c(lower = NA_real_, upper = NA_real_)
    out <- dplyr::bind_rows(out, recalc_result(
      "E2: SD_miss = sqrt(((N-1) SD^2 - within_g - between_g) / (n_miss - 1))",
      NULL, c(NA_real_, NA_real_), nothing
    ))
  } else if (!is.null(reported_sds) && !is.null(overall_sd)) {
    # Every reported SD lowers what is left for the missing group, so they move
    # together.
    sds_at <- .move_together(reported_sds, sd_digits, lo = 0,
                             rounding = rounding)
    inputs_all <- c(
      inputs_nm,
      list(
        SD = interval_from_digits(
          overall_sd, overall_sd_digits, lo = 0, rounding = rounding
        ),
        s_pos = c(0, 1)
      )
    )
    # The missing group's sum of squares: what is left of the whole sample's
    # sum of squares after the reported subgroups' within- and between-group
    # parts and the missing group's own between-group part.
    ss_miss <- function(args) {
      N <- args$N
      M <- args$M
      ns <- unlist(args[n_names])
      ms <- unlist(args[m_names])
      sds <- sds_at(args$s_pos)
      n_miss <- N - sum(ns)
      m_miss <- (N * M - sum(ns * ms)) / n_miss
      leftover <- (N - 1) *
        args$SD^2 -
        sum(pmax(ns - 1, 0) * sds^2) -
        n_miss * (m_miss - M)^2 -
        sum(ns * (ms - M)^2)
      c(n_miss = n_miss, ss = leftover)
    }
    n_lo <- recomp_n[["lower"]]
    n_hi <- recomp_n[["upper"]]

    # The implied variance is propagated rather than the SD, so that corners
    # where it is negative do not turn the whole interval into NaN. Corners
    # where the missing group would have fewer than 2 members have no
    # variance and are left out. Because the variance is continuous in the
    # inputs, an interval that straddles 0 means that a variance of exactly 0
    # is attainable, so the SD interval then starts at 0.
    var_recomp <- if (n_hi >= 2) {
      .propagate(
        fn = function(...) {
          v <- ss_miss(list(...))
          if (v[["n_miss"]] < 2) NA_real_ else v[["ss"]] / (v[["n_miss"]] - 1)
        },
        inputs = inputs_all,
        na.rm = TRUE
      )
    } else {
      c(lower = NA_real_, upper = NA_real_)
    }
    if (!is.null(attr(var_recomp, "box"))) {
      # a variance of 0 or more may only be attainable inside the box
      var_recomp <- .search_box(
        var_recomp,
        c(0, Inf),
        attr(var_recomp, "box")$fn,
        inputs_all
      )
    }
    var_feasible <- isTRUE(var_recomp[["upper"]] >= 0)
    recomp_sd <- if (var_feasible) {
      c(
        lower = sqrt(max(var_recomp[["lower"]], 0)),
        upper = sqrt(var_recomp[["upper"]])
      )
    } else if (n_hi >= 2) {
      # negative everywhere: no real group of 2 or more has this variance
      c(lower = NaN, upper = NaN)
    } else {
      c(lower = NA_real_, upper = NA_real_)
    }

    # A missing group of exactly one participant has no SD, but the identity
    # still constrains it: its sum of squares is 0, so the leftover sum of
    # squares must be able to equal 0 somewhere in the rounding box.
    single_feasible <- FALSE
    if (n_lo <= 1 && n_hi >= 1) {
      ss_recomp <- .propagate(
        fn = function(...) {
          v <- ss_miss(list(...))
          if (v[["n_miss"]] != 1) NA_real_ else v[["ss"]]
        },
        inputs = inputs_all,
        na.rm = TRUE
      )
      tol <- 1e-9 * max(1, abs(unlist(ss_recomp)), na.rm = TRUE)
      single_feasible <- isTRUE(
        ss_recomp[["lower"]] <= tol && ss_recomp[["upper"]] >= -tol
      )
    }

    out <- dplyr::bind_rows(
      out,
      recalc_result(
        "E2: SD_miss = sqrt(((N-1) SD^2 - within_g - between_g) / (n_miss - 1))",
        NULL,
        c(NA_real_, NA_real_),
        recomp_sd
      )
    )

    # SD_miss feasibility:
    #   - variance negative everywhere (NaN bounds) -> FALSE, unless a missing
    #     group of one participant is possible
    #   - scale supplied -> additionally check against the largest attainable
    #     SD from strait::sd_bounds()
    sd_lo <- recomp_sd[["lower"]]
    if (!var_feasible) {
      out$consistent[3] <- single_feasible
    } else if (single_feasible) {
      out$consistent[3] <- TRUE
    } else if (has_scale) {
      # Largest attainable SD, from strait::sd_bounds() (scale limits, n and
      # mean), over the means the missing group can have. It is largest near the
      # middle of the scale, so the means between the limits matter too.
      .need_strait()
      middle <- (scale_min + scale_max) / 2
      m_range <- c(
        max(recomp_m[["lower"]], scale_min),
        min(recomp_m[["upper"]], scale_max)
      )
      n_whole <- seq(max(2, ceiling(n_lo - 1e-8)), floor(n_hi + 1e-8))
      bd_max <- if (anyNA(m_range)) {
        NA_real_
      } else if (m_range[1] > m_range[2]) {
        0
      } else {
        max(vapply(n_whole, function(n_miss) {
          # ... and so do the means of samples with every value at a limit
          at_limits <- scale_min +
            (scale_max - scale_min) * seq(0, n_miss) / n_miss
          means <- c(m_range, min(max(middle, m_range[1]), m_range[2]),
                     at_limits[at_limits > m_range[1] & at_limits < m_range[2]])
          max(vapply(means, function(m_miss) {
            strait::sd_bounds(
              scale_min = scale_min,
              scale_max = scale_max,
              n = n_miss,
              mean = m_miss
            )$max_sd
          }, numeric(1)))
        }, numeric(1)))
      }
      out$consistent[3] <- if (is.na(bd_max)) NA else .at_least(bd_max, sd_lo)
    } else {
      out$consistent[3] <- TRUE
    }
  }
  out
}

#' Test for insufficient variance among subgroup SDs (Bartlett, lower tail)
#'
#' \ifelse{html}{\href{https://lifecycle.r-lib.org/articles/stages.html#experimental}{\figure{lifecycle-experimental.svg}{options: alt='[Experimental]'}}}{\strong{[Experimental]}}
#'
#' **Status: exploratory.** This function is offered as a candidate forensic
#' signal, not as a calibrated hypothesis test. The chi^2(k-1) approximation
#' underlying Bartlett's K^2 is documented for the upper tail; lower-tail
#' calibration in the regimes psychology papers actually use (k = 2-5,
#' n_g = 20-100, mild non-normality) has not been validated. Use the output
#' as a flag for closer inspection of a table, not as evidence on its own.
#' See "Limitations" below.
#'
#' Bartlett's homogeneity-of-variance test, interpreted as a forensic check:
#' \deqn{K^2 = \big(\ln(s^2_\text{pooled}) \sum_g (n_g - 1)
#'                 - \sum_g (n_g - 1) \ln(s_g^2)\big) \,/\, C}
#' \deqn{C = 1 + \frac{1}{3(k - 1)}\left(\sum_g \frac{1}{n_g - 1}
#'                                       - \frac{1}{\sum_g (n_g - 1)}\right)}
#' Under a common-population null, \eqn{K^2 \sim \chi^2_{k-1}} approximately.
#' Subgroup SDs that cluster *more tightly* than sampling theory predicts
#' produce a small \eqn{K^2} and therefore a small *lower-tail* p-value. This
#' is TIVA's logic (Test of Insufficient Variance) applied at the
#' descriptive-statistic level rather than the test-statistic level.
#'
#' Sample SD has its own sampling variability - `SE(s)` is of order
#' \eqn{\sigma / \sqrt{2(n - 1)}} for normal data - and a paper whose
#' subgroup SDs do not exhibit that variability is a candidate for
#' interpolated or copy-pasted values.
#'
#' @section Limitations:
#' \itemize{
#'   \item **Calibration not validated.** Bartlett's chi^2(k - 1) approximation
#'     was derived for upper-tail variance-heterogeneity testing. Its
#'     accuracy in the *lower* tail at small `n_g`, modest `k`, or under
#'     non-normality has not been established. The nominal `p < 0.05`
#'     threshold may not correspond to a 5\% false-positive rate.
#'   \item **Power against fabrication is unknown.** There is no published
#'     evidence that fabricated or interpolated SDs produce the specific
#'     pattern this test is sensitive to. Treat small p as a flag, not as a
#'     verdict.
#'   \item **Substantive heteroscedasticity is rare in honest data.** A
#'     small lower-tail p can arise from genuinely homoscedastic sampling
#'     (stratified designs, capped scales, treatment that homogenizes a
#'     dependent variable). The signal is "this looks unusual", not "this is
#'     fabricated".
#'   \item **Not yet wired into audit wrappers.** Intentionally excluded
#'     from any \code{audit_*()} dispatcher until the points above are
#'     resolved by simulation.
#' }
#'
#' @param n Integer vector.
#' @param sd Numeric vector (same length as `n`, at least
#'   2 entries).
#' @param n_digits,sd_digits Integer. Number of decimal places each value was
#'   reported to. `sd_digits` has no default: the caller must specify the
#'   precision of every value they supply.
#'   Sample sizes are exact counts, so `n_digits` defaults to `Inf` (a
#'   zero-width interval). `n_digits = 0` treats each n as rounded to the
#'   nearest integer (+/-0.5), which needlessly widens the interval and doubles the
#'   number of rounding corners per n.
#' @return One-row tibble. `recalculated_lower` / `recalculated_upper` bracket the
#'   lower-tail p-value over the rounding box. Small values (e.g. < 0.05) are
#'   the forensic flag - subject to the caveats in "Limitations".
#' @examples
#' recalc_sd_concentration(n  = c(40, 40, 40, 40),
#'                         sd = c(2.40, 2.40, 2.40, 2.40),
#'                         n_digits = Inf, sd_digits = 2)
#' @family subgroups
#' @export
#' @param rounding See \code{\link{recalc_rounding}} for the accepted values.
recalc_sd_concentration <- function(
  n,
  sd,
  n_digits = Inf,
  sd_digits = NULL,
  rounding = "up_or_down"
) {
  .validate_inputs(vector_ok = c("n", "sd"))
  subgroup_ns <- n
  subgroup_sds <- sd
  require_digits(sd_digits = sd_digits)

  k <- length(subgroup_ns)
  .same_length(n = subgroup_ns, sd = subgroup_sds)
  .need_at_least(k, 2, "subgroups")

  n_names <- paste0("n", seq_len(k))
  s_names <- paste0("s", seq_len(k))
  inputs <- c(
    setNames(.intervals(subgroup_ns, n_digits), n_names),
    setNames(
      .intervals(subgroup_sds, sd_digits, lo = 0, rounding = rounding),
      s_names
    )
  )

  fn <- function(...) {
    args <- list(...)
    ns <- unlist(args[n_names])
    ss <- unlist(args[s_names])
    df_g <- ns - 1
    df_tot <- sum(df_g)
    s2_pool <- sum(df_g * ss^2) / df_tot
    M <- df_tot * log(s2_pool) - sum(df_g * log(ss^2))
    C <- 1 + (sum(1 / df_g) - 1 / df_tot) / (3 * (k - 1))
    K2 <- M / C
    stats::pchisq(K2, df = k - 1)
  }
  recomp <- .propagate(fn, inputs, na.rm = TRUE)
  # The p is lowest where the SDs are most alike, which can be between the ends
  # of their intervals, so its lower limit always needs the search.
  if (!anyNA(recomp)) {
    recomp[] <- .search_box(recomp, c(0, 0), fn, inputs)
    attr(recomp, "box") <- NULL
  }
  recalc_result(
    "E3: Bartlett K^2 lower-tail p (SD concentration)",
    NULL,
    c(NA_real_, NA_real_),
    recomp
  )
}

# Internal: a subgroup of one person has no SD, and adds nothing to the
# within-group sum of squares, so a missing SD there is not a missing input.
.sd_of_one <- function(sds, ns, n_digits) {
  if (is.null(sds) || !is.infinite(n_digits)) {
    return(sds)
  }
  sds[is.na(sds) & ns %in% 1] <- 0
  sds
}

# Internal: inputs that push a result in the same direction can be moved
# together, because its extremes then have all of them at the same end of their
# intervals. `n` intervals of `values` become one input between 0 and 1, which
# keeps the number of corners from doubling with every subgroup.
.move_together <- function(values, digits, lo = -Inf, rounding) {
  ends <- vapply(.intervals(values, digits, lo = lo, rounding = rounding),
                 identity, numeric(2))
  function(position) ends[1, ] + position * (ends[2, ] - ends[1, ])
}

# Internal: the decimals of an overall mean or SD. The subgroups' number is used
# unless they have several.
.overall_digits <- function(own, subgroups, value, name) {
  if (!is.null(own)) {
    return(own)
  }
  if (!is.null(value) && !is.na(value) && length(unique(subgroups)) > 1L) {
    stop(
      "The subgroups have several numbers of decimals, so `overall_", name,
      "` is needed too.",
      call. = FALSE
    )
  }
  if (is.null(subgroups)) NULL else subgroups[1L]
}
