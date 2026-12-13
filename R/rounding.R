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
#' * `"either"` (default): the value was rounded half up or half to even.
#'   Both give the closed interval `[value - ULP/2, value + ULP/2]`
#'   (roundwork's `"up_or_down"`).
#' * `"half_up"`: round half up (roundwork's `"up"`). Same interval.
#' * `"bankers"`: round half to even (roundwork's `"even"`). Same interval.
#' * `"truncate"`: truncated toward zero (roundwork's `"trunc"`). The
#'   interval is asymmetric: `[value, value + ULP]` for `value > 0`,
#'   `[value - ULP, value]` for `value < 0`, and `[-ULP, ULP]` for 0.
#'
#' `ULP = 10^(-digits)` is the unit of least precision implied by the digit
#' count. Values with `digits = Inf` (exact counts) have no interval.
#' @name recalc_rounding
#' @family helpers
NULL

# Internal: valid rounding modes, and the roundwork mode each one maps to.
.recalc_rounding_map <- c(
  either = "up_or_down",
  half_up = "up",
  bankers = "even",
  truncate = "trunc"
)
.recalc_rounding_choices <- names(.recalc_rounding_map)

# Internal: roundwork's name for a recalc rounding mode.
.rw_mode <- function(rounding) {
  rounding <- match.arg(rounding, .recalc_rounding_choices)
  unname(.recalc_rounding_map[[rounding]])
}

# Internal: c(lower, upper) that `value` (reported to `digits` decimals) could
# have been rounded from, via roundwork::unround().
.unround_bounds <- function(value, digits, rounding) {
  if (is.infinite(digits)) {
    return(c(value, value))
  }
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
#' @param rounding One of `"either"`, `"half_up"`, `"bankers"`, `"truncate"`.
#'   See [recalc_rounding].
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
  rounding = "either"
) {
  b <- .unround_bounds(value, digits, rounding)
  c(max(b[1], lo), min(b[2], hi))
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
#' @param rounding One of `"either"`, `"half_up"`, `"bankers"`, `"truncate"`.
#'   See [recalc_rounding].
#' @return A length-2 numeric vector `c(lower, upper)`; `c(NA, NA)` when
#'   `value` is `NULL` or `NA`.
#' @family helpers
#' @examples
#' reported_interval(0.042, 3)
#' reported_interval(0.001, 3, op = "lt")
#' @export
reported_interval <- function(value, digits, op = "eq", rounding = "either") {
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
#' roundwork::reround(). For `"either"`, the lower bound is rounded half down
#' and the upper bound half up, so a tie can go whichever way widens the range.
#' @param side `"lower"` or `"upper"`: which end of a range `x` is.
#' @noRd
.round_for_report <- function(x, digits, rounding, side = c("lower", "upper")) {
  side <- match.arg(side)
  mode <- .rw_mode(rounding)
  if (mode == "up_or_down") {
    mode <- if (side == "lower") "down" else "up"
  }
  out <- x
  ok <- !is.na(x) & is.finite(x)
  if (any(ok) && is.finite(digits)) {
    out[ok] <- roundwork::reround(x[ok], digits = digits, rounding = mode)
  }
  out
}
