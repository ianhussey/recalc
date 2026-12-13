# Shared argument handling ------------------------------------------------------

# p_op values -> the long names still used inside the t-test and chi-squared
# multiverse code.
#' @noRd
.op_to_p_operator <- function(op) {
  map <- c(
    eq = "equals",
    lt = "less_than",
    gt = "greater_than",
    le = "less_than_or_equal_to",
    ge = "greater_than_or_equal_to"
  )
  unname(map[op])
}

#' @noRd
.p_op_choices <- c("eq", "lt", "le", "gt", "ge")

# alternative = "two.sided" / "one.sided" for checks that work from |t| or |z|.
#' @noRd
.match_tails <- function(alternative) {
  alternative <- match.arg(alternative, c("two.sided", "one.sided"))
  alternative == "two.sided"
}

#' @noRd
.validate_conf_level <- function(conf_level) {
  if (
    !is.numeric(conf_level) || length(conf_level) != 1L ||
      is.na(conf_level) || conf_level <= 0 || conf_level >= 1
  ) {
    stop("`conf_level` must be a single number between 0 and 1.", call. = FALSE)
  }
  invisible(conf_level)
}

# Multiverse results ----------------------------------------------------------------

#' Detailed multiverse behind a recalculation
#'
#' The multiverse checks ([recalc_independent_t()], [recalc_independent_t_p()],
#' [recalc_independent_t_d()], [recalc_chisq()] and [recalc_oddsratio()])
#' return the same standard tibble as every other check, with one row per
#' reported quantity. The full multiverse behind it (every combination of
#' analytic choices and its recalculated value) is attached to that tibble,
#' and `multiverse()` returns it.
#'
#' @param x A result returned by one of the multiverse checks.
#' @return A list. Its elements depend on the check:
#'   * `reproduced`: a one-row data frame with every verdict and interval in
#'     wide form, including the hull-based verdicts and covered fractions.
#'   * `p_results`, `d_results`, `or_results`: one row per combination of
#'     analytic choices and rounding corner.
#'   * `method_intervals`, `p_method_intervals`, `d_method_intervals`,
#'     `ci_method_intervals`, `or_method_intervals`: one row per combination
#'     of discrete analytic choices, with its recalculated interval.
#' @family helpers
#' @examples
#' res <- recalc_independent_t_p(
#'   m1 = 10.3, m2 = 8.7, sd1 = 3.1, sd2 = 2.8, n1 = 50, n2 = 48,
#'   m_digits = 1, sd_digits = 1,
#'   p = 0.012, p_digits = 3
#' )
#' names(multiverse(res))
#' head(multiverse(res)$p_results)
#' @export
multiverse <- function(x) {
  out <- attr(x, "multiverse", exact = TRUE)
  if (is.null(out)) {
    stop(
      "`x` has no multiverse attached. multiverse() works on results of ",
      "recalc_independent_t(), recalc_independent_t_p(), ",
      "recalc_independent_t_d(), recalc_chisq() and recalc_oddsratio(). ",
      "dplyr verbs drop the attachment, so call it on the result itself.",
      call. = FALSE
    )
  }
  out
}

# Build one standard row from a recalculated interval and a verdict that the
# multiverse code has already computed.
#' @noRd
.standard_row <- function(
  check,
  reported,
  reported_int,
  lower,
  upper,
  consistent
) {
  tibble::tibble(
    check = check,
    reported = if (is.null(reported)) NA_real_ else as.numeric(reported),
    reported_lower = as.numeric(reported_int[1]),
    reported_upper = as.numeric(reported_int[2]),
    recalculated_lower = as.numeric(lower),
    recalculated_upper = as.numeric(upper),
    consistent = if (is.null(reported) || length(consistent) == 0) {
      NA
    } else {
      as.logical(consistent)
    }
  )
}

#' @noRd
.attach_multiverse <- function(result, detail) {
  attr(result, "multiverse") <- detail
  result
}

# Digits are required for every value that is supplied. `values` and `digits`
# are parallel lists; `digits` is named by the digits arguments.
#' @noRd
.need_digits <- function(values, digits) {
  missing <- character(0)
  for (i in seq_along(digits)) {
    if (!is.null(values[[i]]) && is.null(digits[[i]])) {
      missing <- c(missing, names(digits)[i])
    }
  }
  if (length(missing) > 0) {
    stop(
      "Missing required digits argument(s): ",
      paste(missing, collapse = ", "),
      ". Specify the number of decimal places each value was reported to.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}
