# Printing and summarising results ----------------------------------------------

#' @noRd
.recalc_counts <- function(x) {
  consistent <- x[["consistent"]]
  if (is.null(consistent)) {
    consistent <- logical(0)
  }
  errors <- if ("error" %in% names(x)) sum(!is.na(x[["error"]])) else 0L
  c(
    rows = length(consistent) - errors,
    checked = sum(!is.na(consistent)),
    consistent = sum(consistent %in% TRUE),
    inconsistent = sum(consistent %in% FALSE),
    errors = errors
  )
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
  if (n[["checked"]] == 0) {
    return(paste0("no reported value to check", errors))
  }
  out <- paste0(
    n[["consistent"]], " of ", n[["checked"]], " reported value",
    if (n[["checked"]] == 1) "" else "s", " consistent"
  )
  if (n[["inconsistent"]] > 0) {
    out <- paste0(out, ", ", n[["inconsistent"]], " inconsistent")
  }
  unchecked <- n[["rows"]] - n[["checked"]]
  if (unchecked > 0) {
    out <- paste0(
      out, "; ", unchecked, " row", if (unchecked == 1) "" else "s",
      " with no reported value"
    )
  }
  paste0(out, errors)
}

#' Print and summarise recalc results
#'
#' Every check returns a tibble with one row per reported value (see
#' [recalc]). When printed, its header says how many reported values were
#' consistent with the recalculation. `summary()` lists only the
#' inconsistent rows, with the reported value next to the range that could
#' be recalculated.
#'
#' The result stays an ordinary tibble: dplyr verbs, `$` and `[` work as
#' usual.
#'
#' @param object A result returned by a `recalc_*()`, `audit_*()` or
#'   `diagnose_*()` function.
#' @param x A summary returned by `summary()`.
#' @param ... Ignored.
#' @return `summary()` returns a list of class `summary_recalc_tbl` with the
#'   counts (`rows`, `checked`, `consistent`, `inconsistent`, `errors`), the
#'   inconsistent rows (`inconsistent_rows`) and, for [recalc_batch()]
#'   results, the rows that failed (`failed_rows`). `print()` returns its input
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
  bad <- object[object[["consistent"]] %in% FALSE, , drop = FALSE]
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
      failed_rows = failed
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
    label <- bad$check
    if ("predictor" %in% names(bad)) {
      label <- paste0(label, " [", bad$predictor, "]")
    }
    rep_txt <- ifelse(
      is.na(bad$reported),
      paste0("[", .fmt(bad$reported_lower), ", ", .fmt(bad$reported_upper), "]"),
      .fmt(bad$reported)
    )
    recalc_txt <- ifelse(
      is.na(bad$recalculated_lower) & is.na(bad$recalculated_upper),
      "not reproducible by any single combination",
      paste0(
        "recalculated [", .fmt(bad$recalculated_lower), ", ",
        .fmt(bad$recalculated_upper), "]"
      )
    )
    cat(paste0("  ", label, ": reported ", rep_txt, ", ", recalc_txt, "\n"),
        sep = "")
  }
  failed <- x$failed_rows
  if (!is.null(failed) && nrow(failed) > 0) {
    cat("\nFailed:\n")
    cat(paste0("  row ", failed$row, ": ", failed$error, "\n"), sep = "")
  }
  invisible(x)
}

#' @noRd
.fmt <- function(x) {
  ifelse(is.na(x), "NA", trimws(formatC(signif(x, 4), format = "fg", digits = 4)))
}

#' @importFrom pillar tbl_sum
#' @export
tbl_sum.recalc_tbl <- function(x, ...) {
  c(NextMethod(), "recalc" = .recalc_verdict(x))
}
