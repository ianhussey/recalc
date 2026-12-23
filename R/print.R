# Printing and summarising results ----------------------------------------------

#' @noRd
.recalc_counts <- function(x) {
  consistent <- x[["consistent"]]
  if (is.null(consistent)) {
    consistent <- logical(0)
  }
  # The readings compared by a label diagnostic are not checks of a reported
  # value: at least one of them is meant to fail.
  reading <- if (is.null(x[["check"]])) {
    rep(FALSE, length(consistent))
  } else {
    .is_interpretation(x[["check"]])
  }
  readings <- sum(reading & !is.na(consistent))
  readings_fit <- sum(reading & consistent %in% TRUE)
  consistent <- consistent[!reading]
  verdict <- x[["verdict"]][!reading]
  # only rows that check a p have this column
  significance <- if ("significance" %in% names(x)) {
    x[["significance"]][!reading]
  } else {
    rep(NA_character_, length(consistent))
  }
  errors <- if ("error" %in% names(x)) sum(!is.na(x[["error"]])) else 0L
  c(
    rows = length(consistent) - errors,
    checked = sum(!is.na(consistent)),
    consistent = sum(consistent %in% TRUE),
    inconsistent = sum(consistent %in% FALSE),
    errors = errors,
    niche = sum(verdict %in% .niche_verdict),
    other_software = sum(verdict %in% "other software only"),
    fits_if_se = sum(verdict %in% .fits_if_se),
    fits_if_one_tailed = sum(verdict %in% .fits_if_one_tailed),
    opposite_sign = sum(.is_opposite_sign(consistent, x[["matched_by"]][!reading])),
    reversed = sum(
      consistent %in% FALSE & significance %in% "reversed"
    ),
    not_judged = sum(verdict %in% .not_judged),
    readings = readings,
    readings_fit = readings_fit
  )
}

# Internal: consistent values of d or t that needed the other sign.
.is_opposite_sign <- function(consistent, matched_by) {
  if (is.null(matched_by)) {
    return(rep(FALSE, length(consistent)))
  }
  consistent %in% TRUE & grepl("opposite sign (", matched_by, fixed = TRUE)
}

# Internal: rows of a label diagnostic (diagnose_*()), which come one per
# reading of a value.
.is_interpretation <- function(check) {
  grepl("^E[123] \\(Interp", check)
}

# Internal: how many of the consistent values need a qualification, in words.
.recalc_qualified <- function(n) {
  part <- function(count, text) if (count > 0) paste(count, text) else NULL
  parts <- c(
    part(n[["niche"]], "only with a niche choice"),
    part(n[["other_software"]], "only with other software"),
    part(n[["opposite_sign"]], "with the opposite sign")
  )
  if (length(parts) == 0L) "" else paste0(" (", paste(parts, collapse = ", "), ")")
}

#' @noRd
.recalc_verdict <- function(x) {
  n <- .recalc_counts(x)
  errors <- if (n[["errors"]] > 0) {
    paste0("; ", n[["errors"]], " row", if (n[["errors"]] == 1) "" else "s",
           " failed (see `error`)")
  } else {
    ""
  }
  readings <- if (n[["readings"]] > 0) {
    paste0(n[["readings_fit"]], " of ", n[["readings"]],
           " possible readings of a label fit")
  }
  not_judged <- if (n[["not_judged"]] > 0) {
    paste0("; ", n[["not_judged"]], " not judged (see `matched_by`)")
  } else {
    ""
  }
  errors <- paste0(not_judged, errors)
  if (n[["checked"]] == 0) {
    if (!is.null(readings)) {
      return(paste0(readings, errors))
    }
    return(paste0(
      if (n[["not_judged"]] > 0) "no verdict" else "no reported value to check", errors
    ))
  }
  out <- paste0(
    n[["consistent"]], " of ", n[["checked"]], " reported value",
    if (n[["checked"]] == 1) "" else "s", " consistent", .recalc_qualified(n)
  )
  if (n[["inconsistent"]] > 0) {
    out <- paste0(
      out, ", ", n[["inconsistent"]], " inconsistent",
      .recalc_inconsistent_notes(n)
    )
  }
  unchecked <- n[["rows"]] - n[["checked"]] - n[["not_judged"]]
  if (unchecked > 0) {
    out <- paste0(
      out, "; ", unchecked, " row", if (unchecked == 1) "" else "s",
      " with no reported value"
    )
  }
  if (!is.null(readings)) {
    out <- paste0(out, "; ", readings)
  }
  paste0(out, errors)
}

# Internal: what else is known about the inconsistent values, in words.
.recalc_inconsistent_notes <- function(n) {
  notes <- c(
    if (n[["fits_if_se"]] > 0) {
      paste(n[["fits_if_se"]], "would be consistent if the SDs were SEs")
    },
    if (n[["fits_if_one_tailed"]] > 0) {
      paste(n[["fits_if_one_tailed"]],
            "would be consistent if the test were one-tailed")
    },
    if (n[["reversed"]] > 0) {
      paste(n[["reversed"]], "on the other side of p = .05")
    }
  )
  if (length(notes) > 0L) paste0(" (", paste(notes, collapse = ", "), ")")
}

#' Print and summarise recalc results
#'
#' Every check returns a tibble with one row per reported value (see
#' [recalc]). When printed, its header says how many reported values were
#' consistent with the recalculation. `summary()` lists only the
#' inconsistent rows, with the reported value next to the range that could
#' be recalculated and whether it would be consistent if the reported SDs were
#' SEs (which does not show that they are), and the
#' rows that are consistent only with a niche choice or with other software than
#' you stated (see [recalc_choices()]).
#'
#' The result stays an ordinary tibble: dplyr verbs, `$` and `[` work as
#' usual.
#'
#' @param object A result returned by a `recalc_*()`, `audit_*()` or
#'   `diagnose_*()` function.
#' @param x A summary returned by `summary()`.
#' @param ... Ignored.
#' @return `summary()` returns a list of class `summary_recalc_tbl` with the
#'   counts (`rows`, `checked`, `consistent`, `inconsistent`, `errors`, how
#'   many of the consistent ones are `niche`, `other_software` or
#'   `opposite_sign`, and how many of the inconsistent ones are `fits_if_se`:
#'   consistent if the SDs were SEs, `fits_if_one_tailed`, or
#'   `reversed`: on the other side of p = .05), those `not_judged`, the readings compared by a `diagnose_*()` function, which
#'   are not counted as checks (`readings`), the inconsistent rows (`inconsistent_rows`), the rows that
#'   are consistent with a qualification (`qualified_rows`) and, for [recalc_batch()]
#'   results, the rows that failed (`failed_rows`) and the comparison within each
#'   source (`sources`, see [recalc_sources()]). `print()` returns its input
#'   invisibly.
#' @examples
#' res <- recalc_independent_t(
#'   m1 = 10.30, m2 = 8.71, sd1 = 3.12, sd2 = 2.80, n1 = 50, n2 = 48,
#'   m_digits = 2, sd_digits = 2,
#'   d = 0.53, d_ci_lower = 0.20, d_ci_upper = 0.90, d_digits = 2
#' )
#' res
#' summary(res)
#' @family helpers
#' @name recalc_summary
#' @export
summary.recalc_tbl <- function(object, ...) {
  counts <- .recalc_counts(object)
  reading <- if (is.null(object[["check"]])) {
    rep(FALSE, nrow(object))
  } else {
    .is_interpretation(object[["check"]])
  }
  bad <- object[object[["consistent"]] %in% FALSE & !reading, , drop = FALSE]
  qualified <- object[
    object[["consistent"]] %in% TRUE & !reading &
      (!object[["verdict"]] %in% c("consistent", NA) |
         .is_opposite_sign(object[["consistent"]], object[["matched_by"]])), ,
    drop = FALSE
  ]
  failed <- if (!"error" %in% names(object)) {
    NULL
  } else {
    tibble::as_tibble(object[!is.na(object$error), , drop = FALSE])
  }
  structure(
    list(
      counts = counts,
      verdict = .recalc_verdict(object),
      inconsistent_rows = tibble::as_tibble(bad),
      qualified_rows = tibble::as_tibble(qualified),
      readings = tibble::as_tibble(object[reading, , drop = FALSE]),
      failed_rows = failed,
      sources = .sources_of(object)
    ),
    class = "summary_recalc_tbl"
  )
}

#' @rdname recalc_summary
#' @export
print.summary_recalc_tbl <- function(x, ...) {
  cat("recalc: ", x$verdict, "\n", sep = "")
  bad <- x$inconsistent_rows
  if (nrow(bad) > 0) {
    cat("\nInconsistent:\n")
    label <- .row_label(bad)
    rep_txt <- .row_reported(bad)
    recalc_txt <- ifelse(
      is.na(bad$recalculated_lower) & is.na(bad$recalculated_upper),
      "not reproducible by any single combination",
      paste0(
        "recalculated [", .fmt_bound(bad$recalculated_lower, bad$reported), ", ",
        .fmt_bound(bad$recalculated_upper, bad$reported), "]"
      )
    )
    if_se <- ifelse(
      bad$verdict %in% c(.fits_if_se, .fits_if_one_tailed),
      sub("with if ", "if ", paste0("; would be consistent with ", bad$matched_by),
          fixed = TRUE),
      ifelse(is.na(bad$matched_by), "", paste0("; ", bad$matched_by))
    )
    steps <- if (is.null(bad[["last_digits_off"]])) NA else bad$last_digits_off
    off <- ifelse(is.na(steps), "", paste0(
      "; off by ", format(steps, trim = TRUE, big.mark = ","), " in the last digit"
    ))
    reversed <- if ("significance" %in% names(bad)) {
      ifelse(bad$significance %in% "reversed",
             "; on the other side of p = .05", "")
    } else {
      ""
    }
    cat(
      ifelse(
        bad$check %in% .one_set_check,
        paste0("  ", label, ": each is possible, but not all together",
               ifelse(is.na(bad$matched_by), "", paste0(" (", bad$matched_by, ")")),
               "\n"),
        paste0("  ", label, ": reported ", rep_txt, ", ", recalc_txt, off, reversed,
               if_se, "\n")
      ),
      sep = ""
    )
  }
  if (nrow(bad) > 0) {
    cat(
      "\nBefore reading these as errors in the paper, check the values you",
      "entered, and\nwhether the paper used a smaller n, covariates, weights,",
      "corrected p-values or\nanother analysis that recalc does not try.\n"
    )
  }
  qualified <- x$qualified_rows
  if (!is.null(qualified) && nrow(qualified) > 0) {
    cat("\nConsistent, with a qualification:\n")
    cat(paste0("  ", .row_label(qualified), ": reported ",
               .row_reported(qualified), ", ", qualified$verdict, ": ",
               qualified$matched_by, "\n"),
        sep = "")
  }
  readings <- x$readings
  if (!is.null(readings) && nrow(readings) > 0) {
    cat("\nPossible readings of a label:\n")
    fits <- ifelse(is.na(readings$consistent), "cannot be checked",
                   ifelse(readings$consistent, "fits", "does not fit"))
    cat(paste0("  ", .row_label(readings), ": ", fits, "\n"), sep = "")
  }
  failed <- x$failed_rows
  if (!is.null(failed) && nrow(failed) > 0) {
    cat("\nFailed:\n")
    cat(paste0("  row ", failed$row, ": ", failed$error, "\n"), sep = "")
  }
  if (!is.null(x$sources) && nrow(x$sources$by_source) > 0) {
    .print_sources(x$sources)
  }
  invisible(x)
}

.row_label <- function(rows) {
  label <- rows$check
  if ("predictor" %in% names(rows)) {
    label <- paste0(label, " [", rows$predictor, "]")
  }
  label
}

.row_reported <- function(rows) {
  ifelse(
    is.na(rows$reported),
    paste0("[", .fmt(rows$reported_lower), ", ", .fmt(rows$reported_upper), "]"),
    .fmt_bound(rows$reported, rows$reported)
  )
}

#' @noRd
.fmt <- function(x) {
  ifelse(is.na(x), "NA", trimws(formatC(signif(x, 4), format = "fg", digits = 4)))
}

# Internal: a recalculated bound with at least two decimals more than the
# reported value, so that a value outside its range never prints as inside it.
.fmt_bound <- function(x, reported) {
  decimals <- vapply(reported, .get_digits, integer(1))
  whole <- floor(log10(pmax(abs(x), 1))) + 1
  digits <- ifelse(is.finite(x) & abs(x) >= 1,
                   pmin(pmax(4, whole + decimals + 2), 15), 4)
  out <- .fmt(x)
  more <- which(digits > 4)
  out[more] <- vapply(more, function(i) {
    format(signif(x[i], digits[i]), digits = 15, scientific = FALSE,
           decimal.mark = ".")
  }, character(1))
  out
}

#' @importFrom pillar tbl_sum
#' @export
tbl_sum.recalc_tbl <- function(x, ...) {
  c(NextMethod(), "recalc" = .recalc_verdict(x))
}
