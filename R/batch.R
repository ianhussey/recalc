# Batch checking ------------------------------------------------------------------

#' Run a check on every row of a data frame
#'
#' Forensic work usually checks many reported results at once: every t-test
#' in a paper, or the same test across many papers. `recalc_batch()` runs one
#' check on each row of a data frame whose columns are named after the
#' check's arguments, and stacks the results into one tibble.
#'
#' @param data A data frame with one row per reported result. Columns whose
#'   names match arguments of `check` are passed to it; a list-column passes
#'   a vector per row (e.g. subgroup `n`, `m`, `sd`, or a matrix of `counts`).
#'   `NA` means "not reported": that argument is left out for that row, so
#'   the check's default applies. Other columns (paper or study ids, notes)
#'   are copied to the output to identify each row.
#' @param check The check to run: a function such as
#'   [recalc_independent_t] or its name as a string.
#' @param ... Arguments passed to every call, for values that are the same
#'   in every row (e.g. `m_digits = 2` or `rounding = "up"`). A column
#'   of `data` with the same name takes precedence.
#' @param source Optional. The name of the column of `data` that says which rows
#'   come from the same source, such as a table in a paper; or several names, such
#'   as `c("paper", "table")`. The rows of each source are then compared: can one
#'   form of rounding, one test, one formula and one sign convention explain all of
#'   them? The answer is in `summary()` and [recalc_sources()], and does not change
#'   the verdict on any value. Rows where a source column is `NA` are not compared.
#'   A table is usually a better source than a whole paper. This about doubles the
#'   running time.
#' @param stop_on_error If `FALSE` (default), a row whose check fails (for
#'   example, an input out of range) gives one output row with the error
#'   message in the `error` column, and the other rows still run. If `TRUE`,
#'   the first error stops the batch.
#' @return A tibble of class `recalc_tbl`: the identifying columns of `data`,
#'   `row` (the row of `data` each result came from), the check's own
#'   columns, and `error` (`NA` when the row ran). A check that returns
#'   several rows (e.g. p and d for a t-test) gives several output rows per
#'   input row. Printing it, or calling `summary()`, gives the verdict across
#'   the whole batch (see [recalc_summary]). The multiverse of each row is
#'   not kept; rerun that row's check and use [multiverse()] to see it.
#' @family helpers
#' @examples
#' studies <- data.frame(
#'   study = c("Study 1", "Study 2", "Study 3"),
#'   m1 = c(10.3, 5.2, 3.10), m2 = c(8.7, 4.9, 2.60),
#'   sd1 = c(3.1, 1.1, 0.90), sd2 = c(2.8, 1.3, 0.80),
#'   n1 = c(50, 30, 24), n2 = c(48, 30, 25),
#'   p = c(0.012, 0.34, 0.04)
#' )
#' res <- recalc_batch(
#'   studies, recalc_independent_t_p,
#'   m_digits = 1, sd_digits = 1, p_digits = 3
#' )
#' res
#' summary(res)
#'
#' # do the rows of one table share a form of rounding, a test and a formula?
#' studies$table <- "Table 1"
#' recalc_sources(recalc_batch(
#'   studies, recalc_independent_t_p, source = "table",
#'   m_digits = 1, sd_digits = 1, p_digits = 3
#' ))
#' @export
recalc_batch <- function(data, check, ..., source = NULL, stop_on_error = FALSE) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame with one row per reported result.",
         call. = FALSE)
  }
  check_name <- if (is.character(check)) check else deparse(substitute(check))
  if (is.character(check)) {
    check <- get(check, envir = asNamespace("recalc"), mode = "function")
  }
  if (!is.function(check)) {
    stop("`check` must be a recalc check function or its name.",
         call. = FALSE)
  }
  if (!is.null(source) &&
        (!is.character(source) || length(source) == 0L ||
           !all(source %in% names(data)))) {
    stop("`source` must be the name of one or more columns of `data`.",
         call. = FALSE)
  }
  run <- if (is.null(source)) do.call else .run_for_source
  arg_names <- setdiff(names(formals(check)), "...")
  constants <- list(...)
  unknown <- setdiff(names(constants), arg_names)
  if (length(unknown) > 0) {
    stop(
      "Argument(s) passed in `...` are not arguments of ", check_name,
      "(): ", paste(unknown, collapse = ", "), ".",
      call. = FALSE
    )
  }
  arg_cols <- intersect(names(data), arg_names)
  if (length(arg_cols) == 0) {
    stop(
      "No column of `data` is named after an argument of ", check_name,
      "(). Its arguments are: ", paste(arg_names, collapse = ", "), ".",
      call. = FALSE
    )
  }
  id_cols <- setdiff(names(data), arg_cols)
  constants <- constants[setdiff(names(constants), arg_cols)]

  out <- vector("list", nrow(data))
  for (i in seq_len(nrow(data))) {
    args <- constants
    for (col in arg_cols) {
      value <- data[[col]][[i]]
      if (is.factor(value)) value <- as.character(value)
      if (length(value) == 1L && is.atomic(value) && is.na(value)) next
      if (is.character(value) && .is_number_arg(col, formals(check))) {
        # numbers read as text; anything else is left for the check to refuse
        text <- trimws(gsub("\u2212", "-", value))
        if (all(text %in% c("", "NA"))) next
        number <- suppressWarnings(as.numeric(text))
        if (!anyNA(number)) value <- number
      }
      args[[col]] <- value
    }
    res <- tryCatch(
      run(check, args),
      error = function(e) {
        if (stop_on_error) {
          stop("Row ", i, " of `data`: ", conditionMessage(e), call. = FALSE)
        }
        e
      }
    )
    if (inherits(res, "error")) {
      res <- tibble::tibble(check = NA_character_, consistent = NA,
                            error = conditionMessage(res))
    } else {
      res <- tibble::as_tibble(res)
      attr(res, "multiverse") <- NULL
      res$error <- NA_character_
    }
    ids <- tibble::as_tibble(data[rep(i, nrow(res)), id_cols, drop = FALSE])
    out[[i]] <- dplyr::bind_cols(ids, tibble::tibble(row = i), res)
  }
  out <- dplyr::bind_rows(out)
  first <- c(id_cols, "row")
  out <- out[, c(first, setdiff(names(out), c(first, "error")), "error")]
  if (is.null(source)) {
    return(.new_recalc_tbl(out))
  }
  if (!".fits" %in% names(out)) out$.fits <- vector("list", nrow(out))
  ids <- tibble::as_tibble(data)[out$row, source]
  label <- do.call(paste, c(unname(lapply(ids, as.character)), sep = "\r"))
  label[!stats::complete.cases(ids)] <- NA
  sources <- .judge_sources(out, label, ids)
  out <- .new_recalc_tbl(out[setdiff(names(out), ".fits")])
  attr(out, "sources") <- sources
  out
}
