#' Propagate input rounding intervals through a function by corner enumeration
#'
#' Returns the min and max of `fn` over the Cartesian product of input
#' intervals. Exact when `fn` is monotone in each input over the interval.
#' Where it is not, add the turning point to that input's vector, e.g.
#' `c(lower, upper, 0)` for a function of `abs(x)` when 0 is inside the
#' interval: `fn` is evaluated at every value given.
#'
#' The checks in this package go one step further. When the corners alone say
#' that a reported value is inconsistent, they search the inside of the box
#' for inputs that reproduce it before returning that verdict.
#' @param fn Function of the named inputs, returning a single number.
#' @param inputs Named list of `c(lower, upper)` intervals, each optionally
#'   with further values to try.
#' @param na.rm Logical. Leave out corners where `fn` returns `NA`.
#' @return A named numeric vector `c(lower = , upper = )`.
#' @family helpers
#' @examples
#' # Range of a / b when a = 1.2 and b = 0.4 were each reported to 1 decimal
#' propagate_intervals(
#'   function(a, b) a / b,
#'   list(a = interval_from_digits(1.2, 1), b = interval_from_digits(0.4, 1))
#' )
#' @export
propagate_intervals <- function(fn, inputs, na.rm = FALSE) {
  out <- .propagate(fn, inputs, na.rm)
  attr(out, "box") <- NULL
  out
}

# Internal: propagate_intervals(), with `fn` and `inputs` attached so that
# recalc_result() can search the box before it calls a value inconsistent.
.propagate <- function(fn, inputs, na.rm = FALSE) {
  vals <- vapply(.corner_values(fn, inputs), as.numeric, numeric(1))
  # With na.rm = TRUE, corners where fn returns NA (e.g. where the quantity is
  # undefined) are left out; if every corner is NA, both bounds are NA.
  if (na.rm) {
    vals <- vals[!is.na(vals)]
    if (length(vals) == 0) {
      return(c(lower = NA_real_, upper = NA_real_))
    }
  }
  structure(
    c(lower = min(vals), upper = max(vals)),
    box = list(fn = fn, inputs = inputs)
  )
}

# Internal: look inside the rounding box for a value that reaches `target`.
#
# Corners give the exact range of `fn` only if it is monotone in each input. If
# it has a turning point inside the box, the corners understate the range and an
# honest value could be flagged. This is called when the corners miss `target`
# (a c(lower, upper) interval): it maximises or minimises `fn` over the box,
# in the direction of `target`, and returns `interval` widened to the most
# extreme value found. Every value it adds is reproduced by inputs that round
# to the reported ones, so it can clear a false flag but not a true one.
.search_box <- function(interval, target, fn, inputs) {
  if (anyNA(interval) || anyNA(target)) {
    return(interval)
  }
  side <- if (interval[["upper"]] < target[1]) {
    "upper"
  } else if (interval[["lower"]] > target[2]) {
    "lower"
  } else {
    return(interval)
  }
  lo <- vapply(inputs, min, numeric(1))
  hi <- vapply(inputs, max, numeric(1))
  free <- which(hi > lo & is.finite(lo) & is.finite(hi))
  if (length(free) == 0L) {
    return(interval)
  }
  sign <- if (side == "upper") -1 else 1
  goal <- if (side == "upper") target[1] else target[2]
  gap <- abs(goal - interval[[side]])
  best <- interval[[side]]
  # Position in the box as fractions of each interval; the objective is the
  # remaining distance to the target, as a share of the gap left by the corners.
  objective <- function(u) {
    x <- lo
    x[free] <- lo[free] + u * (hi[free] - lo[free])
    value <- tryCatch(
      suppressWarnings(as.numeric(do.call(fn, as.list(x)))),
      error = function(e) NA_real_
    )
    if (length(value) != 1L || !is.finite(value)) {
      return(1e6)
    }
    if (sign * value < sign * best) best <<- value
    sign * (value - goal) / gap
  }
  reached <- function() sign * best <= sign * goal
  k <- length(free)
  starts <- c(
    list(rep(0.5, k)),
    # one input at a time towards each of its ends
    lapply(seq_len(k), function(j) replace(rep(0.5, k), j, 0.95)),
    lapply(seq_len(k), function(j) replace(rep(0.5, k), j, 0.05)),
    list(rep(0.95, k), rep(0.05, k))
  )
  # the most promising starts first, so that most searches stop early
  starts <- starts[order(vapply(starts, objective, numeric(1)))]
  for (start in starts[seq_len(min(4L, length(starts)))]) {
    if (reached()) break
    tryCatch(
      stats::optim(start, objective, method = "L-BFGS-B", lower = 0, upper = 1),
      error = function(e) NULL
    )
  }
  interval[[side]] <- best
  interval
}

# Internal: fn evaluated at every corner of the box spanned by `inputs` (a
# named list of c(lower, upper) intervals); returns a list, one element per
# corner. The one corner-enumeration engine in recalc: propagate_intervals()
# and recalc_regression_from_cor_mat() both use it.
.corner_values <- function(fn, inputs) {
  # An input with a degenerate interval (e.g. an exact count, digits = Inf)
  # contributes one corner, not two. Duplicate corners cannot change the min
  # or max, and dropping them halves the grid for every such input.
  inputs <- lapply(inputs, unique)
  grid <- do.call(
    expand.grid,
    c(inputs, list(KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE))
  )
  # Iterate over the grid's columns rather than indexing its rows, which is
  # far slower for the large grids produced by many inputs.
  .mapply(fn, grid, NULL)
}

# === Shared: per-method intervals and gap-aware union ========================
#
# The recalculated values in a multiverse are not a continuous band: each
# distinct combination of *discrete* analytic choices (the test method, the
# effect-size formula, etc.) produces its own value, and across the *continuous*
# input-rounding variation each becomes a narrow interval. Between those
# per-method intervals there can be gaps that the global [min, max] hull fills
# in. The union of the per-method intervals is a subset of that hull but still
# contains every legitimately-producible value, so a union-based reproducibility
# decision is strictly sharper than a hull-based one at no cost in coverage.
# These helpers are shared by the chi-square, t-test p, and Cohen's d functions.

#' Per-"method" intervals over a multiverse results frame.
#'
#' Groups `results` by the discrete analytic-choice columns `group_cols` and,
#' for each group, returns the `[min, max]` of `value_col` across the remaining
#' (input-rounding) variation, plus those bounds rounded to reporting precision.
#' Returns a data frame with columns `method`, `v_min`, `v_max`,
#' `v_min_rounded`, `v_max_rounded` (callers rename the `v_*` columns), or NULL
#' if there is nothing to summarise.
#' @noRd
.method_intervals <- function(
  results,
  value_col,
  group_cols,
  digits,
  rounding
) {
  if (
    is.null(results) || nrow(results) == 0 || !value_col %in% names(results)
  ) {
    return(NULL)
  }
  group_cols <- intersect(group_cols, names(results))
  v <- results[[value_col]]
  keep <- is.finite(v)
  if (!any(keep)) {
    return(NULL)
  }
  v <- v[keep]
  if (length(group_cols) == 0) {
    grp <- factor(rep("all", length(v)))
  } else {
    grp <- interaction(
      results[keep, group_cols, drop = FALSE],
      drop = TRUE,
      sep = "|"
    )
  }
  vmin <- tapply(v, grp, min)
  vmax <- tapply(v, grp, max)
  out <- data.frame(
    method = names(vmin),
    v_min = as.numeric(vmin),
    v_max = as.numeric(vmax),
    stringsAsFactors = FALSE
  )
  out$v_min_rounded <- .round_for_report(out$v_min, digits, rounding)
  out$v_max_rounded <- .round_for_report(out$v_max, digits, rounding, "upper")
  out[order(out$v_min, out$v_max), , drop = FALSE]
}

#' Can a recalculated range satisfy a reported inequality?
#'
#' `lower` and `upper` are unrounded and the threshold is taken at face value,
#' as in `reported_interval()`. The range is treated as closed.
#' @noRd
.meets_threshold <- function(lower, upper, threshold, operator) {
  if (operator %in% c("less_than", "less_than_or_equal_to")) {
    lower <= threshold
  } else {
    upper >= threshold
  }
}

#' Gap-aware union summary from per-method intervals.
#'
#' Merges the per-method rounded intervals (treating a gap of at most one
#' reporting ULP as contiguous) into disjoint intervals, then reports the
#' union-based `inbounds` decision plus the total covered width, the hull
#' width, and `covered_fraction = covered_width / hull_width` (small means the
#' hull is mostly gap). Widths are measured at reporting resolution: each
#' disjoint interval also covers its own ULP cell. For the inequality operators
#' the union adds no sharpness (a half-line), so the hull rule is used. There
#' the reported number is a threshold rather than a rounded result, so it is
#' compared with the unrounded bounds (a recalculated p of .0503 does not
#' satisfy "p < .05", although it rounds to .05).
#' @noRd
.union_summary <- function(method_intervals, value_num, operator, digits) {
  ulp <- 10^(-digits)
  tol <- ulp * 1e-6
  if (is.null(method_intervals) || nrow(method_intervals) == 0) {
    return(tibble::tibble(
      inbounds_union = NA,
      n_method_intervals = NA_integer_,
      covered_width = NA_real_,
      hull_width = NA_real_,
      covered_fraction = NA_real_
    ))
  }
  lo <- method_intervals$v_min_rounded
  hi <- method_intervals$v_max_rounded
  ord <- order(lo, hi)
  lo <- lo[ord]
  hi <- hi[ord]

  m_lo <- lo[1]
  m_hi <- hi[1]
  merged_lo <- numeric(0)
  merged_hi <- numeric(0)
  if (length(lo) > 1) {
    for (i in 2:length(lo)) {
      if (lo[i] <= m_hi + ulp * 1.5) {
        m_hi <- max(m_hi, hi[i])
      } else {
        merged_lo <- c(merged_lo, m_lo)
        merged_hi <- c(merged_hi, m_hi)
        m_lo <- lo[i]
        m_hi <- hi[i]
      }
    }
  }
  merged_lo <- c(merged_lo, m_lo)
  merged_hi <- c(merged_hi, m_hi)

  covered_width <- sum((merged_hi - merged_lo) + ulp)
  hull_width <- (max(hi) - min(lo)) + ulp
  covered_fraction <- if (is.finite(hull_width) && hull_width > 0) {
    covered_width / hull_width
  } else {
    NA_real_
  }

  if (is.na(value_num)) {
    inb <- NA
  } else if (operator == "equals") {
    inb <- any(value_num >= merged_lo - tol & value_num <= merged_hi + tol)
  } else {
    inb <- .meets_threshold(
      min(method_intervals$v_min),
      max(method_intervals$v_max),
      value_num,
      operator
    )
  }

  tibble::tibble(
    inbounds_union = inb,
    n_method_intervals = length(merged_lo),
    covered_width = covered_width,
    hull_width = hull_width,
    covered_fraction = covered_fraction
  )
}

#' Attach the union (default) decision + hull fallback + descriptors to a
#' one-row reproduced summary, and rename a method-intervals frame's value
#' columns. `inbounds_col` is e.g. "p_inbounds" or "d_inbounds".
#' @noRd
.apply_union_default <- function(
  reproduced,
  method_intervals,
  value_num,
  operator,
  digits,
  inbounds_col,
  value_prefix
) {
  union_out <- .union_summary(method_intervals, value_num, operator, digits)
  hull_col <- paste0(inbounds_col, "_hull")
  reproduced[[hull_col]] <- reproduced[[inbounds_col]] # keep hull for legibility
  reproduced[[inbounds_col]] <- union_out$inbounds_union # union is the default
  reproduced <- dplyr::bind_cols(
    reproduced,
    union_out[c(
      "n_method_intervals",
      "covered_width",
      "hull_width",
      "covered_fraction"
    )]
  )
  if (!is.null(method_intervals)) {
    names(method_intervals) <- sub(
      "^v_",
      paste0(value_prefix, "_"),
      names(method_intervals)
    )
  }
  list(reproduced = reproduced, method_intervals = method_intervals)
}

#' Consistency of a reported CI with a multiverse of recalculated CIs
#'
#' `cols` are the discrete choices that make up one CI "method". For each
#' method, the range of each bound across the input-rounding variation is
#' rounded to `digits`. A reported bound is consistent if it lies in that range
#' for at least one method, and the reported CI is consistent if a single
#' method contains both of its bounds. Each bound's range is taken separately
#' within a method, so the joint check allows the two bounds to be matched at
#' different roundings of the inputs.
#'
#' A method with no finite value for a bound (e.g. an infinite upper limit from
#' a table with an empty cell) cannot reproduce a reported finite one. If no
#' method has a finite value for a bound, that bound cannot be judged (NA).
#'
#' `widen` may extend the per-method ranges beyond what `results` shows.
#' @return A list with `summary` (one row) and `method_intervals`.
#' @noRd
.ci_consistency <- function(results, cols, ci_lower, ci_upper, digits,
                            rounding, widen = identity) {
  digits <- rep_len(digits, 2L) # one number for both limits, or one for each
  bound <- function(value_col, prefix) {
    out <- .method_intervals(
      results, value_col, cols, digits[if (prefix == "ci_lower_") 1 else 2],
      rounding
    )
    if (is.null(out)) {
      return(NULL)
    }
    names(out)[-1] <- sub("^v_", prefix, names(out)[-1])
    out
  }
  lower <- bound("ci_lower_unrounded", "ci_lower_")
  upper <- bound("ci_upper_unrounded", "ci_upper_")
  ok <- function(value, intervals, side) {
    lo <- intervals[[paste0("ci_", side, "_min_rounded")]]
    hi <- intervals[[paste0("ci_", side, "_max_rounded")]]
    if (is.na(value) || is.null(lo)) {
      return(rep(NA, nrow(intervals)))
    }
    tol <- 10^(-digits[if (side == "lower") 1 else 2]) * 1e-6
    !is.na(lo) & value >= lo - tol & value <= hi + tol
  }
  range_of <- function(intervals, side, fun) {
    v <- intervals[[paste0("ci_", side, "_", fun)]]
    if (is.null(v)) NA_real_ else match.fun(fun)(v, na.rm = TRUE)
  }

  intervals <- if (is.null(lower) || is.null(upper)) {
    if (is.null(lower)) upper else lower
  } else {
    merge(lower, upper, by = "method", all = TRUE)
  }
  if (!is.null(intervals)) {
    intervals <- widen(intervals)
    intervals$ci_lower_inbounds <- ok(ci_lower, intervals, "lower")
    intervals$ci_upper_inbounds <- ok(ci_upper, intervals, "upper")
    intervals$ci_inbounds <-
      intervals$ci_lower_inbounds & intervals$ci_upper_inbounds
    intervals <- intervals[order(intervals$method), , drop = FALSE]
  }
  verdict <- function(x) if (is.null(x)) NA else any(x)
  list(
    summary = tibble::tibble(
      min_ci_lower = range_of(intervals, "lower", "min"),
      max_ci_lower = range_of(intervals, "lower", "max"),
      min_ci_upper = range_of(intervals, "upper", "min"),
      max_ci_upper = range_of(intervals, "upper", "max"),
      ci_lower_inbounds = verdict(intervals$ci_lower_inbounds),
      ci_upper_inbounds = verdict(intervals$ci_upper_inbounds),
      ci_inbounds = if (is.na(ci_lower) || is.na(ci_upper)) {
        NA
      } else {
        verdict(intervals$ci_inbounds)
      }
    ),
    method_intervals = intervals
  )
}

# Internal: is x >= y, allowing for floating-point error? Interval ends and
# recalculated values are computed decimals, so two that are equal on paper can
# differ in the last bits. The margin is far below any reported precision.
.at_least <- function(x, y) {
  size <- pmax(abs(x), abs(y))
  size[!is.finite(size)] <- 0
  x >= y - pmax(1e-9 * size, 1e-12)
}

#' Standard return shape: tibble with reported and recalculated intervals
#' @noRd
recalc_result <- function(
  check,
  reported_value,
  reported_int,
  recalculated_int
) {
  box <- attr(recalculated_int, "box")
  if (!is.null(box)) {
    attr(recalculated_int, "box") <- NULL
    recalculated_int <- .search_box(
      recalculated_int,
      reported_int,
      box$fn,
      box$inputs
    )
  }
  if (anyNA(reported_int)) {
    consistent <- NA
  } else {
    consistent <- .at_least(recalculated_int[["upper"]], reported_int[1]) &
      .at_least(reported_int[2], recalculated_int[["lower"]])
  }
  .new_recalc_tbl(tibble::tibble(
    check = check,
    reported = if (is.null(reported_value)) {
      NA_real_
    } else {
      as.numeric(reported_value)
    },
    reported_lower = reported_int[1],
    reported_upper = reported_int[2],
    recalculated_lower = recalculated_int[["lower"]],
    recalculated_upper = recalculated_int[["upper"]],
    consistent = consistent
  ))
}
