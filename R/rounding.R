# Rounding: every check in recalc gets its rounding intervals and its
# re-rounding from roundwork (unround() and reround()). This file is the only
# place that talks to roundwork, so modes behave the same way everywhere.

#' Rounding modes accepted package-wide
#'
#' Every check that propagates input rounding takes a `rounding` argument.
#' recalc does not implement rounding itself: the interval a reported value
#' could have been rounded from comes from [roundwork::unround()], and
#' recalculated bounds are rounded back to reporting precision with
#' [roundwork::reround()].
#'
#' With the default, `NULL`, a value is checked with `"up_or_down"`. If it is
#' inconsistent, it is checked again as if every number had been truncated. A
#' value that fits only then has the verdict "consistent but niche choices", because
#' truncation is a form of rounding, but not one that reporting guidelines
#' recommend. Setting `rounding` uses that form of rounding alone, and a fit is
#' then plain "consistent".
#'
#' The accepted values are roundwork's names:
#'
#' * `"up_or_down"`: rounded to the nearest value, with ties going
#'   up or down. Covers round half up, half down and half to even, which all
#'   give the closed interval from `value - ULP/2` to `value + ULP/2`.
#' * `"up"`: round half up. The interval includes `value - ULP/2` but not
#'   `value + ULP/2`.
#' * `"down"`: round half down. The interval includes `value + ULP/2` but not
#'   `value - ULP/2`.
#' * `"even"`: round half to even ("bankers' rounding").
#' * `"trunc"`: truncated toward zero. The interval is asymmetric: from
#'   `value` up to (not including) `value + ULP` for `value > 0`, from
#'   `value - ULP` (not included) up to `value` for `value < 0`, and strictly
#'   between `-ULP` and `ULP` for 0.
#' * `"anti_trunc"`: rounded away from zero.
#' * `"ceiling"`, `"floor"`: always rounded up or down.
#' * `"ceiling_or_floor"`: either of the two.
#'
#' `ULP = 10^(-digits)` is the unit of least precision implied by the digit
#' count. Values with `digits = Inf` (exact counts) have no interval. recalc
#' treats every interval as closed, so the open or closed ends only matter
#' for exact ties.
#'
#' Before 0.8.2 the values were `"either"`, `"half_up"`, `"bankers"` and
#' `"truncate"`; use `"up_or_down"`, `"up"`, `"even"` and `"trunc"`.
#' @name recalc_rounding
#' @family helpers
NULL

# Internal: valid rounding modes (roundwork's names).
.recalc_rounding_choices <- c(
  "up_or_down",
  "up",
  "down",
  "even",
  "trunc",
  "anti_trunc",
  "ceiling",
  "floor",
  "ceiling_or_floor"
)

# Internal: validate a rounding mode, with a pointer for the pre-0.8.2 names.
.rw_mode <- function(rounding) {
  old <- c(
    either = "up_or_down",
    half_up = "up",
    bankers = "even",
    truncate = "trunc"
  )
  if (length(rounding) == 1 && rounding %in% names(old)) {
    stop(
      "`rounding = \"", rounding, "\"` was renamed in recalc 0.8.2; use ",
      "`rounding = \"", old[[rounding]], "\"`.",
      call. = FALSE
    )
  }
  match.arg(rounding, .recalc_rounding_choices)
}

# Internal: c(lower, upper) that `value` (reported to `digits` decimals) could
# have been rounded from, via roundwork::unround().
.unround_bounds <- function(value, digits, rounding) {
  if (is.infinite(digits)) {
    return(c(value, value))
  }
  # roundwork counts decimals in text, so the decimal mark has to be a point
  old <- options(OutDec = ".")
  on.exit(options(old))
  b <- tryCatch(
    roundwork::unround(value, rounding = .rw_mode(rounding), digits = digits),
    error = function(e) {
      if (grepl("more decimal places", conditionMessage(e), fixed = TRUE)) {
        stop(
          "A reported value (", format(value), ") has more decimal places ",
          "than its digits argument says (", digits, ").",
          call. = FALSE
        )
      }
      stop(e)
    }
  )
  c(b$lower, b$upper)
}

#' Rounding interval implied by a value reported to `digits` decimal places
#'
#' A thin wrapper around [roundwork::unround()] that returns a plain
#' `c(lower, upper)` vector, treats `digits = Inf` as exact, and can clamp to
#' natural bounds (e.g. `p` values reported to 3 dp near 0 or 1).
#'
#' @param value Numeric. The reported value.
#' @param digits Integer. Number of decimal places it was reported to.
#' @param lo,hi Numeric. Clamping bounds for naturally bounded quantities.
#' @param rounding How the value was rounded; see [recalc_rounding].
#' @return A length-2 numeric vector `c(lower, upper)`.
#' @family helpers
#' @examples
#' # 0.42 reported to 2 decimals could be anything in [0.415, 0.425]
#' interval_from_digits(0.42, 2)
#' # Counts are exact
#' interval_from_digits(120, Inf)
#' # A p-value cannot go below 0
#' interval_from_digits(0, 2, lo = 0)
#' @export
interval_from_digits <- function(
  value,
  digits,
  lo = -Inf,
  hi = Inf,
  rounding = "up_or_down"
) {
  b <- .unround_bounds(value, digits, rounding)
  c(max(b[1], lo), min(b[2], hi))
}

# Internal: interval_from_digits() for each of several values, as a list.
# `digits` is one number for all of them, or one per value.
.intervals <- function(values, digits, lo = -Inf, hi = Inf,
                       rounding = "up_or_down") {
  digits <- .digits_each(digits, length(values))
  lapply(seq_along(values), function(i) {
    interval_from_digits(values[[i]], digits[i], lo, hi, rounding = rounding)
  })
}

# Internal: one number of decimals per value.
.digits_each <- function(digits, n, name = "digits") {
  if (is.null(digits) || length(digits) == n) {
    return(digits)
  }
  if (length(digits) != 1L) {
    stop(
      "`", name, "` must be one number, or one per value (", n, "), not ",
      length(digits), " numbers.",
      call. = FALSE
    )
  }
  rep(digits, n)
}

# Internal: add 0 to a c(lower, upper) interval that has it in its interior.
# For quantities that depend on |x| or x^2, 0 is a turning point, so the corners
# alone would miss the extreme value there. propagate_intervals() accepts any
# number of points per input.
.with_zero <- function(int) {
  if (!anyNA(int) && int[1] < 0 && int[2] > 0) c(int, 0) else int
}

#' Reported interval implied by a value, its digits, and the comparison op
#'
#' Use `op = "lt"` for reports of the form `p < .001`. The `rounding`
#' argument is honored only when `op == "eq"`; for the inequality operators,
#' the threshold is taken at face value.
#'
#' @param value Numeric. The reported value.
#' @param digits Integer. Number of decimal places it was reported to.
#' @param op One of `"eq"`, `"lt"`, `"le"`, `"gt"`, `"ge"`.
#' @param rounding How the value was rounded; see [recalc_rounding].
#' @return A length-2 numeric vector `c(lower, upper)`; `c(NA, NA)` when
#'   `value` is `NULL` or `NA`.
#' @family helpers
#' @examples
#' reported_interval(0.042, 3)
#' reported_interval(0.001, 3, op = "lt")
#' @export
reported_interval <- function(
  value,
  digits,
  op = "eq",
  rounding = "up_or_down"
) {
  if (is.null(value) || is.na(value)) {
    return(c(NA_real_, NA_real_))
  }
  .rw_mode(rounding)
  switch(
    op,
    eq = .unround_bounds(value, digits, rounding),
    lt = c(-Inf, value),
    le = c(-Inf, value),
    gt = c(value, Inf),
    ge = c(value, Inf),
    stop("Unknown op: ", op)
  )
}

#' Round a recalculated bound to reporting precision.
#'
#' The reported value was rounded by the original analyst to `digits`
#' decimals under some convention, so a recalculated `[min, max]` must be
#' rounded the same way before comparing; otherwise values within rounding
#' tolerance of the multiverse produce spurious `FALSE`s. Uses
#' roundwork::reround(). For the two-way modes (`"up_or_down"`,
#' `"ceiling_or_floor"`) the lower end of a range is rounded the lower way and
#' the upper end the higher way, so the range covers both.
#' @param side `"lower"` or `"upper"`: which end of a range `x` is.
#' @noRd
.round_for_report <- function(x, digits, rounding, side = c("lower", "upper")) {
  side <- match.arg(side)
  mode <- .rw_mode(rounding)
  if (mode == "up_or_down") {
    mode <- if (side == "lower") "down" else "up"
  } else if (mode == "ceiling_or_floor") {
    mode <- if (side == "lower") "floor" else "ceiling"
  }
  out <- x
  ok <- !is.na(x) & is.finite(x)
  if (any(ok) && is.finite(digits)) {
    out[ok] <- roundwork::reround(x[ok], digits = digits, rounding = mode)
  }
  out
}

# Truncation as a second-tier choice --------------------------------------------

.truncated <- "truncated, not rounded"

# Internal: run the calling check with ordinary rounding, and give each value
# that is inconsistent a second look with every number in its check truncated.
#
# Checks have `rounding = NULL` by default and start with this. A user who sets
# `rounding` gets that form of rounding only, as a first-tier choice. A value
# that fits only when truncated is a niche choice, also when it needs another
# niche choice as well.
#' @noRd
.or_truncated <- function(name, env = parent.frame()) {
  args <- list()
  for (nm in setdiff(names(formals(name, envir = asNamespace("recalc"))), "rounding")) {
    if (!eval(call("missing", as.name(nm)), env)) {
      args[nm] <- list(get(nm, envir = env))
    }
  }
  run <- function(rounding) {
    do.call(name, c(args, rounding = rounding), envir = asNamespace("recalc"))
  }
  rows <- run("up_or_down")
  if (!any(rows$consistent %in% FALSE | rows$verdict %in% .not_judged)) {
    return(rows)
  }
  again <- tryCatch(
    suppressMessages(suppressWarnings(run("trunc"))),
    error = function(e) NULL
  )
  if (is.null(again)) rows else .take_truncated(rows, again)
}

# Internal: which value of a check each row is about, to find it in another run.
.value_key <- function(x) {
  k <- paste(x$check, x[["predictor"]], x[["label"]])
  paste(k, stats::ave(seq_along(k), k, FUN = seq_along))
}

# Internal: `rows` with each inconsistent value replaced by its row in
# `truncated` where that is consistent.
#' @noRd
.take_truncated <- function(rows, truncated) {
  # A meta-analysis is one analysis with several results, so either all its numbers
  # were truncated or none.
  if (any(startsWith(rows$check, .meta_prefix))) {
    if (!all(truncated$consistent %in% TRUE)) {
      return(rows)
    }
    truncated$verdict[truncated$verdict %in% "consistent"] <- .niche_verdict
    truncated$matched_by <- ifelse(
      is.na(truncated$matched_by), .truncated,
      paste0(.truncated, ", ", truncated$matched_by)
    )
    return(truncated)
  }
  at <- match(.value_key(rows), .value_key(truncated))
  # an inconsistent value is also not judged if truncated numbers leave that open
  open <- rows$consistent %in% FALSE & truncated$verdict[at] %in% .not_judged
  fits <- (rows$consistent %in% FALSE | rows$verdict %in% .not_judged) &
    truncated$consistent[at] %in% TRUE | open
  if (!any(fits)) {
    return(rows)
  }
  detail <- attr(rows, "multiverse")
  new <- truncated[at[fits], ]
  new$verdict[new$verdict %in% "consistent"] <- .niche_verdict
  new$matched_by <- ifelse(
    is.na(new$matched_by), .truncated,
    paste0(.truncated, ifelse(new$verdict %in% .not_judged, "; ", ", "), new$matched_by)
  )
  # A value elsewhere in the same check can rule truncation out for itself. That
  # does not change either verdict, but one form of rounding then does not explain
  # both.
  others <- rows$check[rows$consistent %in% TRUE & truncated$consistent[at] %in% FALSE &
                         !rows$check %in% .one_set_check]
  if (length(others) > 0L) {
    new$matched_by <- paste0(
      new$matched_by, " (but ",
      if (length(others) == 1L) {
        paste0("\"", others, "\" fits")
      } else {
        paste(length(others), "other values fit")
      },
      " only if rounded)"
    )
  }
  rows[fits, ] <- new[names(rows)]
  # whether p, t and d fit together is asked only once each fits by itself
  extra <- truncated[truncated$check %in% .one_set_check, ]
  if (nrow(extra) > 0L && !any(rows$check %in% .one_set_check)) {
    rows <- dplyr::bind_rows(rows, extra[names(rows)])
  }
  .attach_multiverse(rows, detail)
}
