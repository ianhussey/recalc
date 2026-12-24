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
#' [recalc_independent_t_d()], [recalc_chisq()], [recalc_oddsratio()] and
#' [recalc_meta_smd()])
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
#'   * `strategies`: for a meta-analysis, one row per full set of choices, with the
#'     software known to make it, the range of each value and whether each fits.
#'   * `other_tau2`: for a meta-analysis that no strategy fits, the range of
#'     variances between studies that would explain every value, or `NULL`.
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
      "recalc_independent_t_d(), recalc_chisq(), recalc_oddsratio() and ",
      "recalc_meta_smd(). ",
      "dplyr verbs drop the attachment, so call it on the result itself.",
      call. = FALSE
    )
  }
  out
}

# Build one standard row from a recalculated interval and a verdict that the
# multiverse code has already computed.
# Internal: does the recalculated p fall on the same side of .05 as the reported
# one? "same" or "reversed" when the whole recalculated range is on one side,
# "depends" when it straddles .05, NA when nothing was reported or the reported
# p does not say which side it is on (p = .05, p < .10).
#' @noRd
.with_significance <- function(row) {
  alpha <- 0.05
  tol <- 1e-9
  side <- function(low, high) {
    ifelse(high < alpha + tol, "below", ifelse(low > alpha - tol, "above", NA))
  }
  reported <- side(row$reported_lower, row$reported_upper)
  # a rounded p whose interval contains .05 is read at face value
  point <- is.na(reported) & row$reported > row$reported_lower + tol &
    row$reported < row$reported_upper - tol
  point <- point %in% TRUE & abs(row$reported - alpha) > tol
  reported[point] <- ifelse(row$reported[point] < alpha, "below", "above")
  recalculated <- side(row$recalculated_lower, row$recalculated_upper)
  row$significance <- ifelse(
    is.na(reported) | is.na(row$recalculated_lower), NA_character_,
    ifelse(is.na(recalculated), "depends",
           ifelse(recalculated == reported, "same", "reversed"))
  )
  row
}

#' @noRd
.standard_row <- function(
  check,
  reported,
  reported_int,
  lower,
  upper,
  consistent
) {
  .new_recalc_tbl(tibble::tibble(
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
  ))
}

#' @noRd
# Replace the decision on a one-row result whose rule is not plain overlap.
.set_consistent <- function(row, consistent) {
  row$consistent <- consistent
  row$verdict <- NA_character_
  .new_recalc_tbl(row)
}

.attach_multiverse <- function(result, detail) {
  result <- .new_recalc_tbl(result)
  attr(result, "multiverse") <- detail
  result
}

# Digits are required for every value that is supplied. `values` and `digits`
# are parallel lists; `digits` is named by the digits arguments.
#' @noRd
.need_digits <- function(values, digits) {
  missing <- character(0)
  for (i in seq_along(digits)) {
    known <- !is.na(values[[i]])
    if (is.null(values[[i]]) || !any(known)) next
    each <- .digits_each(digits[[i]], length(known), names(digits)[i])
    # a value that was not reported needs no digits
    if (is.null(each) || anyNA(each[known])) {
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

# Input checks ------------------------------------------------------------------

# Range rules, chosen by argument name, so every check validates the same
# quantity the same way.
#' @noRd
.input_rule <- function(nm) {
  if (grepl("_digits$", nm)) return("digits")
  if (nm %in% c("p", "p_model")) return("prob")
  if (nm %in% c("r2", "r2_full", "r2_reduced", "sr2", "delta_r2",
                "delta_r2_blocks", "partial_eta2", "eta2", "prop1", "prop2")) {
    return("prob")
  }
  if (nm %in% c("r", "r_y", "r_y1", "r_y2", "r_12", "cor_mat", "v", "kappa")) return("cor")
  if (nm %in% c("n", "n1", "n2", "overall_n", "k", "k_full", "delta_k",
                "fisher_B")) {
    return("positive")
  }
  if (nm %in% c("df", "df1", "df2", "df_effect", "df_error")) {
    return("df")
  }
  if (grepl("^(sd|se)(_|[0-9]|$)", nm) || nm %in% c("overall_sd", "chi2")) {
    return("nonneg")
  }
  if (nm %in% c("percent", "sensitivity", "specificity", "ppv", "npv", "rr")) return("nonneg")
  if (nm %in% c("counts", "n_rows", "n_cols", "count", "events1", "events2",
                "tp", "fn", "fp", "tn")) {
    return("count")
  }
  "any"
}

# Require digit arguments to be supplied explicitly. NULL is the documented
# default and forces the caller to state the reporting precision rather than
# silently inheriting a guess.
require_digits <- function(...) {
  args <- list(...)
  missing <- vapply(args, is.null, logical(1))
  if (any(missing)) {
    stop(
      "Missing required digits argument(s): ",
      paste(names(args)[missing], collapse = ", "),
      ". Specify the number of decimal places each value was reported to.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Check the numeric arguments of the calling function: each must be a single
# finite number (unless listed in `vector_ok`), inside the range its name
# implies. NULL and NA mean "not reported" and are skipped.
#' @noRd
.validate_inputs <- function(vector_ok = character(), env = parent.frame()) {
  fn <- sys.function(sys.parent())
  fn_name <- deparse(sys.call(sys.parent())[[1]])
  for (nm in setdiff(names(formals(fn)), c("...", "rounding"))) {
    if (eval(call("missing", as.name(nm)), env)) next
    x <- get(nm, envir = env)
    if ((is.character(x) || is.factor(x)) && .is_number_arg(nm, formals(fn))) {
      stop(
        "`", nm, "` must be a number, not text (\"", as.character(x)[1], "\"). ",
        "Give an inequality such as \"< .05\" as `p = 0.05, p_op = \"lt\"`.",
        call. = FALSE
      )
    }
    if (is.null(x) || !(is.numeric(x) || is.logical(x) && all(is.na(x)))) next
    if (!is.numeric(x)) next
    rule <- .input_rule(nm)
    base <- sub("_digits$", "", nm)
    vec_allowed <- nm %in% vector_ok || (rule == "digits" && base %in% vector_ok)
    if (!vec_allowed && length(x) > 1L) {
      stop(
        "`", nm, "` must be a single value, not ", length(x), " values. ",
        fn_name, "() checks one reported result per call; use recalc_batch() ",
        "to check several.",
        call. = FALSE
      )
    }
    v <- if (is.matrix(x)) as.vector(x) else x
    v <- v[!is.na(v)]
    if (length(v) == 0L) next
    # a mean of 1530 rounded to tens has -1 decimals; a p or r has none of these
    tens <- rule == "digits" && .input_rule(base) %in% c("any", "nonneg")
    bad <- switch(rule,
      digits = any(v < 0 & !tens | v == -Inf | (is.finite(v) & v != round(v))),
      prob = any(!is.finite(v) | v < 0 | v > 1),
      cor = any(!is.finite(v) | v < -1 | v > 1),
      positive = any(!is.finite(v) | v <= 0),
      df = any(is.nan(v) | v <= 0),
      nonneg = any(!is.finite(v) | v < 0),
      count = any(!is.finite(v) | v < 0 | v != round(v)),
      any = any(is.nan(v) | is.infinite(v))
    )
    if (bad) {
      what <- switch(rule,
        digits = if (tens) {
          paste("a whole number (Inf for an exact value, or -1 for one rounded",
                "to tens)")
        } else {
          "a whole number of 0 or more (or Inf for an exact value)"
        },
        prob = "between 0 and 1",
        cor = "between -1 and 1",
        positive = "greater than 0",
        df = "greater than 0",
        nonneg = "0 or more",
        count = "whole numbers of 0 or more",
        any = "finite"
      )
      stop("`", nm, "` must be ", what, ".", call. = FALSE)
    }
  }
  invisible(NULL)
}

# Is this argument a number? Those that come with a `_digits` argument, or that
# have a range rule of their own, are.
.is_number_arg <- function(nm, args) {
  !grepl("_formulas$", nm) && (
    paste0(nm, "_digits") %in% names(args) || .input_rule(nm) != "any" ||
      nm %in% c("m1", "m2", "d", "m", "overall_m", "odds_ratio", "r_range")
  )
}

# Vectors that describe the same items (subgroups, predictors) must match in
# length. Pass them named, e.g. .same_length(n = n, m = m).
#' @noRd
.same_length <- function(...) {
  x <- list(...)
  x <- x[!vapply(x, is.null, logical(1))]
  lens <- lengths(x)
  if (length(unique(lens)) > 1L) {
    stop(
      paste0("`", names(x), "`", collapse = ", "),
      " must have the same length (one value per item); got lengths ",
      paste(lens, collapse = ", "), ".",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' @noRd
.need_at_least <- function(k, min, what) {
  if (k < min) {
    stop("At least ", min, " ", what, " are needed; got ", k, ".",
         call. = FALSE)
  }
  invisible(NULL)
}

# Set the RNG seed for the rest of the calling function, and restore the
# previous random-number state when it exits.
#' @noRd
.local_seed <- function(seed, env = parent.frame()) {
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed)) {
    stop("`fisher_seed` must be a single number.", call. = FALSE)
  }
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had_seed) get(".Random.seed", envir = globalenv()) else NULL
  set.seed(seed)
  do.call(on.exit, list(substitute({
    if (HAD) {
      assign(".Random.seed", OLD, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, list(HAD = had_seed, OLD = old)), add = TRUE), envir = env)
  invisible(NULL)
}

#' @noRd
.new_recalc_tbl <- function(x) {
  if (!inherits(x, "recalc_tbl")) {
    class(x) <- c("recalc_tbl", class(x))
  }
  # Every result has a verdict. Checks with no analytic choice to make have no
  # tier, so theirs follows from `consistent` alone.
  if ("consistent" %in% names(x)) {
    if (!"verdict" %in% names(x)) {
      x$verdict <- rep(NA_character_, nrow(x))
      x$matched_by <- rep(NA_character_, nrow(x))
    }
    plain <- is.na(x$verdict) & !is.na(x$consistent)
    x$verdict[plain] <- ifelse(
      x$consistent[plain], "consistent", "inconsistent"
    )
    if (all(c("reported", "reported_lower", "recalculated_lower") %in% names(x))) {
      x <- .with_distance(x)
    }
  }
  x
}

# Internal: how far each inconsistent value is from the nearest value that would
# fit, in steps of its last printed digit. `lower` and `upper` are the ranges of
# the separate methods, for a value that lies in a gap between them.
#
# NA for a value that is not inconsistent, for an inequality, and where the
# distance is not known.
#' @noRd
.with_distance <- function(x, lower = NULL, upper = NULL) {
  bad <- x$consistent %in% FALSE & !is.na(x$reported)
  # p < .05 is a threshold, not a number with a last digit
  inequality <- x$reported > 0 &
    (x$reported == x$reported_upper & x$reported_lower == 0 |
       x$reported == x$reported_lower & x$reported_upper %in% c(1, Inf))
  bad <- bad & !inequality %in% TRUE
  if (is.null(x[["last_digits_off"]])) {
    x$last_digits_off <- rep(NA_real_, nrow(x))
  }
  x$last_digits_off[!bad] <- NA_real_
  for (i in which(bad)) {
    if (is.null(lower) && !is.na(x$last_digits_off[i])) next
    from <- if (is.null(lower)) x$recalculated_lower[i] else lower
    to <- if (is.null(lower)) x$recalculated_upper[i] else upper
    # half the usual width where a p or SD of 0 is cut off at 0
    unit <- 10^round(log10(x$reported_upper[i] - x$reported_lower[i]))
    gap <- pmax(from - x$reported_upper[i], x$reported_lower[i] - to)
    gap <- gap[is.finite(gap)]
    if (length(gap) == 0L || !is.finite(unit) || unit <= 0 || min(gap) < 0) {
      x$last_digits_off[i] <- NA_real_
    } else {
      x$last_digits_off[i] <- max(1, ceiling(min(gap) / unit - 1e-6))
    }
  }
  x
}

# Internal: stop with an install hint when 'strait' (in Suggests) is needed.
.has_strait <- function() requireNamespace("strait", quietly = TRUE)

.need_strait <- function() {
  if (!.has_strait()) {
    stop(
      "Checking an SD against `scale_min` and `scale_max` needs the 'strait' ",
      "package. Install it with remotes::install_github(\"ianhussey/strait\").",
      call. = FALSE
    )
  }
  invisible(TRUE)
}
