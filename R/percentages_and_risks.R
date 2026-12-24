# Results that follow from counts: percentages, risks, diagnostic accuracy and kappa.

#' Recalculate a percentage from a count and its denominator
#'
#' For entries such as "23 (45.1%)" in a table of participants.
#'
#' @details
#' \deqn{percentage = 100 \times count / n}{percentage = 100 count / n}
#'
#' **Missing data.** Give the number of people that the percentage is based on. In many tables
#' that is not the size of the group, because some people did not answer. If the percentage
#' does not fit `n`, `matched_by` names the denominators that would fit. The value stays
#' inconsistent, because some denominator fits many wrong percentages too.
#'
#' **Not for** weighted or adjusted percentages, or percentages adjusted to add up to 100.
#'
#' For a proportion, move the decimal point: .451 is a `percent` of 45.1 with
#' `percent_digits = 1`.
#'
#' @param count Number of people or events. Exact.
#' @param n The denominator: the number of people that the percentage is based on. Exact.
#' @param percent Reported percentage (optional).
#' @param percent_digits Decimal places of `percent`. Required if it is given.
#' @param rounding See [recalc_rounding].
#' @return One-row tibble with the standard columns (see [recalc]).
#' @family results from counts
#' @examples
#' recalc_percentage(count = 23, n = 51, percent = 45.1, percent_digits = 1)
#' # 23 of 51 is not 46.9%, but 23 of 49 is
#' recalc_percentage(count = 23, n = 51, percent = 46.9, percent_digits = 1)
#' @export
recalc_percentage <- function(
  count,
  n,
  percent = NULL,
  percent_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_percentage"))
  .validate_inputs()
  .check_events(count, n, "count", "n")
  .need_digits(list(percent), list(percent_digits = percent_digits))
  value <- 100 * count / n
  interval <- reported_interval(percent, percent_digits, rounding = rounding)
  row <- recalc_result("percentage = count / n", percent, interval,
                       c(lower = value, upper = value))
  if (row$consistent %in% FALSE) {
    others <- .fitting_denominators(count, n, interval)
    if (!is.null(others)) row$matched_by <- paste("if n were", others)
  }
  row
}

# Internal: the other denominators that give a percentage inside `interval`, in words.
.fitting_denominators <- function(count, n, interval) {
  if (count == 0 || interval[2] <= 0) return(NULL)
  lowest <- max(count, floor(100 * count / interval[2]))
  highest <- if (interval[1] > 0) ceiling(100 * count / interval[1]) else Inf
  fits <- function(n) {
    value <- 100 * count / n
    .at_least(value, interval[1]) && .at_least(interval[2], value)
  }
  if (!fits(lowest)) lowest <- lowest + 1
  if (is.finite(highest) && !fits(highest)) highest <- highest - 1
  if (lowest > highest || !fits(lowest)) return(NULL)
  if (is.infinite(highest)) return(paste(lowest, "or more"))
  if (lowest == highest) as.character(lowest) else paste(lowest, "to", highest)
}

# Internal: `count` must be a whole number from 0 to `n`, and `n` 1 or more.
.check_events <- function(count, n, count_name, n_name) {
  known <- function(x) length(x) == 1L && !is.na(x)
  if (!known(count) || !known(n) || n < 1 || any(c(count, n) != round(c(count, n))) ||
        count > n) {
    stop("`", count_name, "` and `", n_name, "` must be whole numbers, with `",
         count_name, "` no larger than `", n_name, "`.", call. = FALSE)
  }
  invisible(NULL)
}

# Internal: "percent" or "proportion", which only the article can tell.
.match_unit <- function(unit, needed) {
  if (is.null(unit) || anyNA(unit)) {
    if (needed) {
      stop("Set `unit` to \"percent\" or \"proportion\", as printed in the article.",
           call. = FALSE)
    }
    return("percent")
  }
  match.arg(unit, c("percent", "proportion"))
}

#' Recalculate a risk ratio, risk difference and number needed to treat
#'
#' For two independent groups, from the number of events and people in each, or from the
#' percentages and group sizes.
#'
#' @details
#' With \eqn{p_1} and \eqn{p_2} the shares of people with the event in each group:
#' \deqn{RR = p_1 / p_2, \quad RD = p_1 - p_2, \quad NNT = 1 / |RD|}{RR = p1 / p2, RD = p1 - p2, NNT = 1 / |RD|}
#'
#' **Rounded percentages.** Authors often calculate these results by hand from the percentages
#' they print, which can change them: 13.4% minus 8.6% is 4.8 points, but 13% minus 9% is 4. From
#' counts, results calculated from percentages with 0, 1 or 2 decimals are niche choices. Set
#' `percent_digits` to the decimals of the percentages in the article, and a value that follows
#' from them is "consistent". If you give `prop1` and `prop2`, results from those numbers as
#' printed are always tried.
#'
#' **Rounding of the NNT.** Guidelines advise rounding an NNT up to the next whole
#' number, so a whole NNT may be rounded up or to the nearest number. The sign is ignored,
#' so a number needed to harm can be checked too.
#'
#' **No events in one group.** The risk ratio is then 0 or does not exist, and some programs add 0.5
#' to each cell of the table. Both are tried, for the risk difference as well.
#'
#' **Not for** results that are adjusted for covariates, strata or clusters, for hazard
#' ratios, or for an NNT based on another baseline risk or on survival curves. The confidence intervals
#' are not checked from the counts; that is left for a later version. [recalc_estimate_ci_p()]
#' checks whether a risk ratio, its CI and its *p* agree.
#'
#' If a value does not fit, `matched_by` says if it would fit another result from the same counts, such
#' as the odds ratio reported as a risk ratio. The value stays inconsistent.
#'
#' @param events1,events2 Number of people with the event in each group. Exact.
#' @param n1,n2 Group sizes. Exact.
#' @param prop1,prop2 Instead of `events1` and `events2`: the proportion of each group with the
#'   event. Divide percentages by 100.
#' @param prop_digits Decimal places of `prop1` and `prop2`: one number, or one for each. A
#'   percentage without decimals is a proportion with 2.
#' @param rr Reported risk ratio (optional).
#' @param rd Reported risk difference (optional).
#' @param nnt Reported number needed to treat or harm (optional).
#' @param unit `"percent"` if `rd` is in percentage points, or `"proportion"`. Required if `rd`
#'   is given.
#' @param rr_digits,rd_digits,nnt_digits Decimal places of each. Required for each value given.
#' @param orientation `"both"` (default) also allows group 2 compared with group 1. `"as_is"`
#'   allows only group 1 compared with group 2.
#' @param percent_digits Optional: decimal places of the percentages in the article, if you give
#'   `events1` and `events2`.
#' @param nnt_rounding `"nearest"`, `"up"`, or `NULL` (default) for both. Used only for an NNT
#'   without decimals.
#' @param zero_cells What to do with a group in which nobody or everybody has the event:
#'   `"none"`, `"add_half"`, or `NULL` (default) for both.
#' @param rounding See [recalc_rounding].
#' @return A tibble with the standard columns (see [recalc]): one row per reported value, or all
#'   three if none is given. If percentages allow several tables of counts and two or more
#'   values are given, a last row says whether one table gives them all.
#' @references
#' Cook, R. J., & Sackett, D. L. (1995). The number needed to treat: a clinically useful
#' measure of treatment effect. *BMJ, 310*(6977), 452-454. \doi{10.1136/bmj.310.6977.452}
#' @family results from counts
#' @examples
#' recalc_risks(events1 = 15, n1 = 112, events2 = 29, n2 = 108,
#'              rr = 0.50, rr_digits = 2, rd = -13.5, rd_digits = 1, unit = "percent",
#'              nnt = 8, nnt_digits = 0)
#' # from percentages
#' recalc_risks(prop1 = 0.13, prop2 = 0.27, n1 = 112, n2 = 108, prop_digits = 2,
#'              rr = 0.50, rr_digits = 2)
#' @export
recalc_risks <- function(
  events1 = NULL,
  n1,
  events2 = NULL,
  n2,
  prop1 = NULL,
  prop2 = NULL,
  prop_digits = NULL,
  rr = NULL,
  rd = NULL,
  nnt = NULL,
  unit = NULL,
  rr_digits = NULL,
  rd_digits = NULL,
  nnt_digits = NULL,
  orientation = c("both", "as_is"),
  percent_digits = NULL,
  nnt_rounding = NULL,
  zero_cells = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_risks"))
  .validate_inputs(vector_ok = "prop")
  orientation <- match.arg(orientation)
  known <- function(x) !is.null(x) && !anyNA(x)
  .need_digits(list(rr, rd, nnt), list(rr_digits = rr_digits, rd_digits = rd_digits,
                                       nnt_digits = nnt_digits))
  if (known(rr) && rr < 0) stop("`rr` must be 0 or more.", call. = FALSE)
  if (known(nnt) && nnt == 0) stop("`nnt` cannot be 0.", call. = FALSE)
  scale <- if (.match_unit(unit, known(rd)) == "percent") 100 else 1
  rounding <- .rw_mode(rounding)
  set <- .set_by_user(
    list(percent_digits = percent_digits, nnt_rounding = nnt_rounding,
         zero_cells = zero_cells),
    c("percent_digits", "nnt_rounding", "zero_cells")
  )
  tables <- .risk_tables(events1, n1, events2, n2, prop1, prop2, prop_digits,
                         percent_digits, rounding)
  from_props <- known(prop1)
  sources <- .risk_sources(
    tables, n1, n2, if (from_props) list(prop1, prop2),
    if (from_props) NULL else if (is.null(percent_digits)) 0:2 else percent_digits,
    .all_or(zero_cells, c("none", "add_half")), rounding
  )
  nnt_forms <- if (known(nnt) && nnt_digits == 0) {
    .all_or(nnt_rounding, c("nearest", "up"))
  } else {
    "nearest"
  }
  specs <- list(
    rr = list(check = "risks: risk ratio", value = rr, digits = rr_digits),
    rd = list(check = "risks: risk difference", value = rd, digits = rd_digits),
    nnt = list(check = "risks: number needed to treat",
               value = if (known(nnt)) abs(nnt), digits = nnt_digits)
  )
  given <- vapply(specs, function(x) known(x$value), logical(1))
  results <- lapply(names(specs)[given | !any(given)], function(what) {
    .risk_row(what, specs[[what]], sources, scale, orientation, nnt_forms, rounding, set)
  })
  rows <- lapply(results, `[[`, "row")
  for (i in which(vapply(rows, function(x) x$consistent %in% FALSE, logical(1)))) {
    rows[[i]]$matched_by <- .other_risk_result(rows[[i]], tables, n1, n2, scale)
  }
  rows <- dplyr::bind_rows(rows)
  if (from_props && nrow(tables) > 1L && sum(given) >= 2L && all(rows$consistent)) {
    together <- any(Reduce(`&`, lapply(results, `[[`, "by_table")))
    rows <- dplyr::bind_rows(rows, .standard_row(
      .one_set_check[6], NA_real_, c(NA_real_, NA_real_), NA_real_, NA_real_, together
    ) |> .set_consistent(together))
  }
  .new_recalc_tbl(rows)
}

# Internal: every pair of event counts that the input allows, one per row.
.risk_tables <- function(events1, n1, events2, n2, prop1, prop2, prop_digits,
                         percent_digits, rounding) {
  given <- function(...) !vapply(list(...), function(x) is.null(x) || is.na(x), logical(1))
  events <- given(events1, events2)
  props <- given(prop1, prop2)
  if (!(all(events) && !any(props) || all(props) && !any(events))) {
    stop("Give `events1` and `events2`, or `prop1` and `prop2`.", call. = FALSE)
  }
  if (all(events)) {
    .check_events(events1, n1, "events1", "n1")
    .check_events(events2, n2, "events2", "n2")
    if (!is.null(prop_digits)) {
      stop("`prop_digits` is only for `prop1` and `prop2`.", call. = FALSE)
    }
    return(data.frame(e1 = events1, e2 = events2))
  }
  if (!is.null(percent_digits)) {
    stop("`percent_digits` is only for `events1` and `events2`.", call. = FALSE)
  }
  .need_digits(list(c(prop1, prop2)), list(prop_digits = prop_digits))
  .check_events(0, n1, "events1", "n1")
  .check_events(0, n2, "events2", "n2")
  digits <- .digits_each(prop_digits, 2L, "prop_digits")
  e1 <- .feasible_events(prop1, n1, digits[1], rounding)
  e2 <- .feasible_events(prop2, n2, digits[2], rounding)
  if (length(e1) == 0L || length(e2) == 0L) {
    stop("No whole number of events gives ",
         if (length(e1) == 0L) "`prop1` with `n1`" else "`prop2` with `n2`",
         ". Check the numbers, or set `rounding` if they were not rounded to the nearest value.",
         call. = FALSE)
  }
  expand.grid(e1 = e1, e2 = e2)
}

# Internal: the risks that a result can be calculated from. Each source has the choices it
# stands for and, per table of counts, the limits of the two risks (`a` and `b`). `round_rd` is
# a number of decimals (in percentage points) that the risk difference is rounded to before
# the NNT is calculated from it.
.risk_sources <- function(tables, n1, n2, printed, percent_digits, zero_cells, rounding) {
  source <- function(a, b, risks = "none", zero = "none", round_rd = NULL) {
    list(risks = risks, zero = zero, a = a, b = b, round_rd = round_rd)
  }
  same <- function(x) list(lower = x, upper = x)
  p1 <- tables$e1 / n1
  p2 <- tables$e2 / n2
  empty <- p1 %in% c(0, 1) | p2 %in% c(0, 1)
  out <- list()
  # tables without an empty cell have nothing to correct
  if ("none" %in% zero_cells || !any(empty)) out <- list(source(same(p1), same(p2)))
  if ("add_half" %in% zero_cells && any(empty)) {
    add <- ifelse(empty, 0.5, 0)
    out <- c(out, list(source(same((tables$e1 + add) / (n1 + 2 * add)),
                              same((tables$e2 + add) / (n2 + 2 * add)),
                              zero = "add_half")))
  }
  if (!is.null(printed)) {
    k <- nrow(tables)
    out <- c(out, list(source(same(rep(printed[[1]], k)), same(rep(printed[[2]], k)),
                              risks = "printed")))
  }
  for (digits in percent_digits) {
    rounded <- function(p) .round_both(100 * p, digits, rounding, 100)
    out <- c(out, list(
      source(rounded(p1), rounded(p2), risks = as.character(digits)),
      source(same(p1), same(p2), risks = paste0("rd_", digits), round_rd = digits)
    ))
  }
  out
}

# Internal: the lowest and highest value that `x` can be rounded to, divided by `by`.
.round_both <- function(x, digits, rounding, by = 1) {
  list(lower = .round_for_report(x, digits, rounding) / by,
       upper = .round_for_report(x, digits, rounding, "upper") / by)
}

# Internal: limits of one result (`what`) from one source, as a matrix with a row per
# table. NA where it does not exist.
.risk_limits <- function(what, source, scale, rounding) {
  a <- source$a
  b <- source$b
  if (what == "rr") {
    out <- cbind(a$lower / b$upper, a$upper / b$lower)
    out[!is.finite(out)] <- NA_real_
    return(out)
  }
  rd <- list(lower = a$lower - b$upper, upper = a$upper - b$lower)
  if (what == "rd") return(cbind(rd$lower, rd$upper) * scale)
  if (!is.null(source$round_rd)) {
    # digits can leave a trace such as 0.13 - 0.03 = 0.1000...01
    rd <- .round_both(signif(100 * rd$lower, 12), source$round_rd, rounding, 100)
  }
  size <- cbind(pmin(abs(rd$lower), abs(rd$upper)), pmax(abs(rd$lower), abs(rd$upper)))
  size[rd$lower * rd$upper < 0, 1L] <- 0
  size[size < 1e-12] <- 0
  cbind(1 / size[, 2L], 1 / size[, 1L])
}

# Internal: the row for one reported result, and which tables of counts give it.
.risk_row <- function(what, spec, sources, scale, orientation, nnt_forms, rounding, set) {
  if (what != "nnt") sources <- Filter(function(s) is.null(s$round_rd), sources)
  if (what == "nnt") sources <- Filter(function(s) s$zero == "none", sources)
  limits <- lapply(sources, function(s) .risk_limits(what, s, scale, rounding))
  forms <- if (what == "nnt") nnt_forms else "nearest"
  combos <- expand.grid(source = seq_along(sources), form = forms, stringsAsFactors = FALSE)
  methods <- paste(vapply(sources, `[[`, "", "risks")[combos$source],
                   vapply(sources, `[[`, "", "zero")[combos$source], combos$form, sep = "|")
  target <- lapply(combos$form, function(form) {
    reported_interval(spec$value, spec$digits,
                      rounding = if (form == "up") "ceiling" else rounding)
  })
  other_way <- function(x) {
    if (what == "rr") {
      x <- 1 / x[, 2:1, drop = FALSE]
      x[!is.finite(x)] <- NA_real_
      x
    } else {
      -x[, 2:1, drop = FALSE]
    }
  }
  quantity <- c(rr = "risk ratio", rd = "risk difference",
                nnt = "number needed to treat")[[what]]
  cols <- c("risks_from", "zero_cells", "nnt_rounding")
  run <- function(limits) {
    all <- unlist(limits)
    hull <- if (all(is.na(all))) c(NA_real_, NA_real_) else range(all, na.rm = TRUE)
    if (is.null(spec$value)) {
      return(list(row = .standard_row(spec$check, NULL, c(NA, NA), hull[1], hull[2], NA)))
    }
    # one row per table of counts, one column per combination of choices
    reached <- vapply(seq_len(nrow(combos)), function(i) {
      x <- limits[[combos$source[i]]]
      (.at_least(x[, 2L], target[[i]][1]) & .at_least(target[[i]][2], x[, 1L])) %in% TRUE
    }, logical(nrow(limits[[1L]])))
    reached <- matrix(reached, ncol = nrow(combos))
    if (all(is.na(all))) {
      row <- .standard_row(spec$check, spec$value, target[[1L]], NA, NA, NA)
      row$verdict <- .not_judged
      row$matched_by <- paste("the", quantity, "does not exist with no events")
      return(list(row = row, by_table = rowSums(reached) > 0))
    }
    fits <- colSums(reached) > 0
    shown <- range(unlist(target))
    row <- .standard_row(spec$check, spec$value, shown, hull[1], hull[2], any(fits))
    row <- .with_verdict(row, .judge(methods, cols, quantity, fits, any(fits), set = set))
    row$last_digits_off <- NA_real_
    if (!any(fits)) {
      x <- do.call(rbind, limits)
      x <- x[!is.na(x[, 1L]) & !is.na(x[, 2L]), , drop = FALSE]
      row <- .with_distance(row, lower = x[, 1L], upper = x[, 2L])
    }
    list(row = row, by_table = rowSums(reached) > 0)
  }
  out <- run(limits)
  if (what != "nnt" && orientation == "both" && !is.null(spec$value)) {
    other <- run(lapply(limits, other_way))
    if (out$row$consistent %in% FALSE && other$row$consistent %in% TRUE) {
      note <- if (what == "rd") "opposite sign (group 2 - group 1)" else "group 2 / group 1"
      now <- other$row$matched_by
      other$row$matched_by <- if (is.na(now)) note else paste0(note, ", ", now)
      out <- other
    } else if (out$row$consistent %in% FALSE) {
      out$row$last_digits_off <- pmin(out$row$last_digits_off, other$row$last_digits_off,
                                      na.rm = TRUE)
    }
  }
  out
}

# Internal: which other result from the same counts an inconsistent value would fit. It is
# mentioned, but does not clear the value.
.other_risk_result <- function(row, tables, n1, n2, scale) {
  p1 <- tables$e1 / n1
  p2 <- tables$e2 / n2
  odds <- p1 * (1 - p2) / (p2 * (1 - p1))
  others <- if (row$check == "risks: risk ratio") {
    list("the odds ratio" = c(odds, 1 / odds),
         "the ratio of people without the event" = c((1 - p1) / (1 - p2),
                                                     (1 - p2) / (1 - p1)))
  } else if (row$check == "risks: risk difference") {
    list("the relative risk reduction" = scale * c(p1 / p2 - 1, p2 / p1 - 1,
                                                   1 - p1 / p2, 1 - p2 / p1))
  }
  .other_result(row, others)
}

# Internal: "fits ..." for the first of several named results inside the reported range.
.other_result <- function(row, others) {
  for (nm in names(others)) {
    x <- others[[nm]]
    x <- x[is.finite(x)]
    if (any(.at_least(x, row$reported_lower) & .at_least(row$reported_upper, x))) {
      return(paste("would fit", nm))
    }
  }
  NA_character_
}

#' Recalculate sensitivity, specificity and predictive values
#'
#' For a test with two outcomes, compared with a reference standard.
#'
#' @details
#' \deqn{sensitivity = \frac{TP}{TP + FN}, \quad specificity = \frac{TN}{TN + FP}}{sensitivity = TP / (TP + FN), specificity = TN / (TN + FP)}
#' \deqn{PPV = \frac{TP}{TP + FP}, \quad NPV = \frac{TN}{TN + FN}}{PPV = TP / (TP + FP), NPV = TN / (TN + FN)}
#'
#' **Predictive values** depend on how common the condition is. If the paper calculated them
#' for another prevalence than the one in the table, as case-control studies should, they
#' cannot be checked here.
#'
#' If a value does not fit, `matched_by` says if it would fit another of the four measures, for
#' example because the rows and columns of the table were read the wrong way round. The value
#' stays inconsistent.
#'
#' The confidence intervals are not checked; that is left for a later version.
#'
#' @param tp,fn People with the condition who tested positive (`tp`) and negative (`fn`).
#' @param fp,tn People without the condition who tested positive (`fp`) and negative (`tn`).
#' @param sensitivity,specificity,ppv,npv Reported values (each optional).
#' @param unit `"percent"` or `"proportion"`: how the values are printed. Required if any is given.
#' @param sensitivity_digits,specificity_digits,ppv_digits,npv_digits Decimal places of each.
#'   Required for each value given.
#' @param rounding See [recalc_rounding].
#' @return A tibble with the standard columns (see [recalc]): one row per reported value, or
#'   all four if none is given.
#' @family results from counts
#' @examples
#' recalc_diagnostic_accuracy(
#'   tp = 45, fn = 7, fp = 12, tn = 88, sensitivity = 86.5, specificity = 88.0,
#'   unit = "percent", sensitivity_digits = 1, specificity_digits = 1
#' )
#' @export
recalc_diagnostic_accuracy <- function(
  tp,
  fn,
  fp,
  tn,
  sensitivity = NULL,
  specificity = NULL,
  ppv = NULL,
  npv = NULL,
  unit = NULL,
  sensitivity_digits = NULL,
  specificity_digits = NULL,
  ppv_digits = NULL,
  npv_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_diagnostic_accuracy"))
  .validate_inputs()
  if (anyNA(c(tp, fn, fp, tn)) || length(c(tp, fn, fp, tn)) != 4L) {
    stop("Give all of `tp`, `fn`, `fp` and `tn`.", call. = FALSE)
  }
  reported <- list(sensitivity = sensitivity, specificity = specificity, ppv = ppv,
                   npv = npv)
  digits <- list(sensitivity_digits = sensitivity_digits,
                 specificity_digits = specificity_digits, ppv_digits = ppv_digits,
                 npv_digits = npv_digits)
  .need_digits(reported, digits)
  given <- vapply(reported, function(x) !is.null(x) && !is.na(x), logical(1))
  scale <- if (.match_unit(unit, any(given)) == "percent") 100 else 1
  share <- function(x, of) if (of > 0) scale * x / of else NA_real_
  values <- c(share(tp, tp + fn), share(tn, tn + fp), share(tp, tp + fp),
              share(tn, tn + fn))
  labels <- c("sensitivity", "specificity", "PPV", "NPV")
  rows <- lapply(which(given | !any(given)), function(i) {
    row <- recalc_result(
      paste("diagnostic accuracy:", labels[i]), reported[[i]],
      reported_interval(reported[[i]], digits[[i]], rounding = rounding),
      c(lower = values[i], upper = values[i])
    )
    if (row$consistent %in% FALSE) {
      row$matched_by <- .other_result(row, stats::setNames(as.list(values), labels)[-i])
    }
    row
  })
  .new_recalc_tbl(dplyr::bind_rows(rows))
}

#' Recalculate Cohen's kappa from a table of two raters
#'
#' @details
#' \deqn{\kappa = \frac{p_o - p_e}{1 - p_e}}{kappa = (po - pe) / (1 - pe)}
#' with \eqn{p_o} the observed agreement and \eqn{p_e} the agreement expected from how often
#' each rater uses each category.
#'
#' **Weighted kappa** gives partial credit for categories that are close. The credit falls with
#' the distance (`"linear"`, Cicchetti-Allison weights) or the squared distance (`"quadratic"`,
#' Fleiss-Cohen weights). The categories must be in order and are taken to be equally far
#' apart. Programs print this as weighted kappa, so for a value reported as kappa it is a
#' niche choice. If the paper says that kappa is weighted, set `weights`. With two categories
#' all weights give the same kappa.
#'
#' **Fleiss' kappa** does not distinguish the two raters. It is a niche choice too.
#'
#' Kappa does not exist if both raters put everyone in the same one category. The confidence
#' interval and *p* are not checked.
#'
#' @param counts Square table of counts, with a row for each category of rater 1 and a column for
#'   each category of rater 2, in the same order. A matrix, or a vector that lists the table row
#'   by row.
#' @param kappa Reported kappa (optional).
#' @param kappa_digits Decimal places of `kappa`. Required if it is given.
#' @param weights Kinds of kappa to try: `"unweighted"`, `"linear"`, `"quadratic"`, `"fleiss"`,
#'   or `NULL` (default) for all of them.
#' @param software Optional: the software the paper used; see [recalc_choices()].
#' @param rounding See [recalc_rounding].
#' @return One-row tibble with the standard columns (see [recalc]).
#' @references
#' Cohen, J. (1960). A coefficient of agreement for nominal scales. *Educational and
#' Psychological Measurement, 20*(1), 37-46. \doi{10.1177/001316446002000104}
#' @family results from counts
#' @examples
#' ratings <- matrix(c(20, 5,
#'                     10, 15), nrow = 2, byrow = TRUE)
#' recalc_kappa(ratings, kappa = 0.40, kappa_digits = 2)
#' @export
recalc_kappa <- function(
  counts,
  kappa = NULL,
  kappa_digits = NULL,
  weights = NULL,
  software = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_kappa"))
  .validate_inputs(vector_ok = "counts")
  .need_digits(list(kappa), list(kappa_digits = kappa_digits))
  if (!is.matrix(counts)) {
    k <- sqrt(length(counts))
    if (k == round(k)) counts <- matrix(counts, k, k, byrow = TRUE)
  }
  if (!is.matrix(counts) || nrow(counts) != ncol(counts) || nrow(counts) < 2L ||
        anyNA(counts) || sum(counts) == 0) {
    stop("`counts` must be a square table with 2 or more categories and no missing cells.",
         call. = FALSE)
  }
  set <- .set_by_user(list(weights = weights), "weights")
  software <- .match_software(software)
  kinds <- .all_or(weights, c("unweighted", "linear", "quadratic", "fleiss"))
  values <- vapply(kinds, .kappa_of, numeric(1), tab = counts)
  interval <- reported_interval(kappa, kappa_digits, rounding = rounding)
  check <- "Cohen's kappa"
  if (anyNA(values)) {
    row <- .standard_row(check, kappa, interval, NA_real_, NA_real_, NA)
    if (!anyNA(interval)) {
      row$verdict <- .not_judged
      row$matched_by <- "kappa does not exist: both raters used only one category"
    }
    return(row)
  }
  fits <- .at_least(values, interval[1]) & .at_least(interval[2], values)
  row <- .standard_row(check, kappa, interval, min(values), max(values), any(fits))
  if (anyNA(interval)) return(row)
  row <- .with_verdict(row, .judge(kinds, "kappa_weights", check, fits, any(fits), software,
                                   set))
  .with_distance(row, lower = values, upper = values)
}

# Internal: one kind of kappa from a square table. NA if chance agreement is complete.
.kappa_of <- function(kind, tab) {
  tab <- tab / sum(tab)
  first <- rowSums(tab)
  second <- colSums(tab)
  if (max(first + second) > 2 - 1e-9) return(NA_real_)
  if (kind == "fleiss") first <- second <- (first + second) / 2
  distance <- abs(outer(seq_along(first), seq_along(first), `-`))
  # disagreement: 1 minus the usual weights, up to a constant that cancels out
  cost <- switch(kind, linear = distance, quadratic = distance^2, 1 * (distance > 0))
  1 - sum(cost * tab) / sum(cost * outer(first, second))
}
