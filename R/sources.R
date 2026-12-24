# Comparing choices across the rows of a batch that share a source ----------------
#
# Each value gets its own verdict from its check. A table, though, is usually made
# in one go, so its rows should share a form of rounding, a test, a formula and a
# sign convention. This file asks whether they can. It never changes a verdict.
#
# The comparison is between sets: every value keeps all the choices that fit it,
# and a source is mixed only if some kind of choice has no member in all the sets.

# Checks note the choices that fit each value in a `.fits` column while this is on.
# Only recalc_batch() turns it on, and it removes the column again.
.recording <- new.env(parent = emptyenv())
.recording$on <- FALSE

# The kinds of choice compared, and the columns of a method that define each.
# A formula and its correction are one kind: "pooled SD, Hedges' correction" is
# what a program is set to.
.choice_kinds <- list(
  test = c("p_method", "method"),
  formula = c("d_formula", "hedges_correction"),
  "CI method" = c("ci_method", "se_formula"),
  "odds ratio" = "estimator",
  "sums of squares" = "ss_type",
  "eta-squared" = "eta2_type",
  "Cramer's V" = "v_formula",
  "rounding of the NNT" = "nnt_rounding",
  "kind of kappa" = "kappa_weights"
)

# Internal: the choices that fit one value, as a list with one data frame per kind
# (`id`, `tier`, `label`). `methods` are the combinations that fit it. A kind of
# choice that the user set is left out: it is not in question.
.fitting_choices <- function(methods, cols, quantity, software, set) {
  methods <- methods[!grepl("se_converted", methods, fixed = TRUE)]
  if (length(methods) == 0L) {
    return(NULL)
  }
  parts <- .method_choices(methods, cols)
  table <- .choices_table()
  table <- table[table$quantity %in% quantity, ]
  key <- paste(table$argument, table$choice)
  out <- list()
  for (kind in names(.choice_kinds)) {
    # the formula in the middle of a CI is compared where d itself is checked
    if (kind == "formula" && "ci_method" %in% cols) next
    use <- intersect(.choice_kinds[[kind]], cols)
    arguments <- .choice_columns[use]
    if (identical(quantity, "odds ratio CI")) arguments[] <- "or_ci_methods"
    if (length(use) == 0L || all(arguments %in% set)) next
    choices <- unique(parts[use])
    tier <- rep(1L, nrow(choices))
    label <- rep("", nrow(choices))
    for (j in seq_along(use)) {
      row <- match(paste(arguments[[j]], choices[[j]]), key)
      known <- !is.na(row)
      show <- known & choices[[j]] != "none"
      label[show] <- paste0(label[show], ifelse(label[show] == "", "", ", "),
                            table$description[row[show]])
      if (arguments[[j]] %in% set) next
      now <- match(table$tier[row[known]], .tier_names)
      if (!is.null(software)) {
        made <- rowSums(table[row[known], software, drop = FALSE] == "yes") > 0
        now[made] <- 1L
      }
      tier[known] <- pmax(tier[known], now)
    }
    out[[kind]] <- data.frame(
      id = do.call(paste, c(unname(as.list(choices)), sep = "|")),
      tier = tier, label = label, stringsAsFactors = FALSE
    )
  }
  out
}

# Internal: tables larger than 2x2 have no Yates' correction. A program set to use
# it gives the plain chi-squared there, so such a row does not rule it out.
.yates_if_larger <- function(fits) {
  test <- fits$test
  if (!is.null(test) && "pearson" %in% test$id && !"yates" %in% test$id) {
    table <- .choices_table()
    fits$test <- rbind(test, data.frame(
      id = "yates", tier = 1L,
      label = table$description[table$argument == "p_methods" &
                                  table$choice == "yates"],
      stringsAsFactors = FALSE
    ))
  }
  fits
}

.rounding_forms <- data.frame(
  id = c("up_or_down", "trunc"), tier = 1:2, label = c("rounded", "truncated"),
  stringsAsFactors = FALSE
)

# Internal: one row of a batch, for recalc_batch() with a `source`. Returns the
# same result as the plain call, with a list-column `.fits`.
#
# Both forms of rounding are always tried here. A plain call tries truncation only
# for a value that ordinary rounding does not fit, which leaves open whether
# truncation would have fitted the others.
.run_for_source <- function(check, args) {
  .recording$on <- TRUE
  on.exit(.recording$on <- FALSE)
  known <- formals(check)
  open <- "rounding" %in% names(known) && is.null(known$rounding) &&
    is.null(args$rounding)
  rows <- do.call(check, if (open) c(args, rounding = "up_or_down") else args)
  runs <- list(up_or_down = rows)
  if (open) {
    runs$trunc <- tryCatch(
      suppressMessages(suppressWarnings(
        do.call(check, c(args, rounding = "trunc"))
      )),
      error = function(e) NULL
    )
    if (!is.null(runs$trunc) &&
          any(rows$consistent %in% FALSE | rows$verdict %in% .not_judged)) {
      rows <- .take_truncated(rows, runs$trunc)
    }
  }
  key <- .value_key(rows)
  rows$.fits <- lapply(seq_len(nrow(rows)), function(i) {
    .merge_fits(lapply(runs, function(run) {
      at <- match(key[i], .value_key(run))
      if (is.na(at) || !run$consistent[at] %in% TRUE) {
        return(NULL)
      }
      list(choices = run[[".fits"]][[at]])
    }), rows[i, ], open, is.null(args$direction))
  })
  rows
}

# Internal: all choices that fit one value, over the forms of rounding that fit it.
.merge_fits <- function(runs, row, open, any_sign) {
  runs <- runs[!vapply(runs, is.null, logical(1))]
  if (length(runs) == 0L || row$check %in% .one_set_check) {
    return(list())
  }
  out <- list()
  # A kind missing from one of the runs is not known there, so it says nothing.
  kinds <- Reduce(intersect, lapply(runs, function(r) names(r$choices)))
  for (kind in kinds) {
    all <- do.call(rbind, unname(lapply(runs, function(r) r$choices[[kind]])))
    out[[kind]] <- all[!duplicated(all$id), ]
  }
  if (open) {
    out$rounding <- .rounding_forms[.rounding_forms$id %in% names(runs), ]
  }
  if (any_sign) {
    out$sign <- .fitting_signs(row)
  }
  out
}

# Internal: the sign conventions that a reported t or d fits. NULL if the
# difference could have either sign, or the value was not compared with it.
.fitting_signs <- function(row) {
  if (!row$check %in% c("t-test: t", "t-test: d", "paired t-test: t",
                        "one-sample t-test: t", "one-sample t-test: d") ||
        row$reported %in% c(0, NA) ||
        row$matched_by %in% .from_t ||
        !isTRUE(row$recalculated_lower * row$recalculated_upper > 0)) {
    return(NULL)
  }
  opposite <- .is_opposite_sign(TRUE, row$matched_by)
  signs <- data.frame(
    id = c("m1_minus_m2", "m2_minus_m1", "unsigned"), tier = 1L,
    label = c(
      if (startsWith(row$check, "paired")) {
        c("time 1 minus time 2", "time 2 minus time 1")
      } else if (startsWith(row$check, "one-sample")) {
        c("mean minus test value", "test value minus mean")
      } else {
        c("group 1 minus group 2", "group 2 minus group 1")
      },
      "printed without a sign"
    ),
    stringsAsFactors = FALSE
  )
  signs[c(!opposite, opposite, row$reported > 0), ]
}

# Internal: can one choice explain all rows? `items` has one data frame of fitting
# choices per value, and `rows` the row of the batch each value is in.
.compare_choices <- function(items, rows) {
  out <- list(uniformity = "not compared", choice = NA_character_,
              rows_compared = length(unique(rows)), rows_informative = 0L,
              rows_differ = list(integer(0)), note = NA_character_)
  if (out$rows_compared < 2L) {
    return(out)
  }
  all <- do.call(rbind, items)
  all <- all[order(all$tier), ]
  all <- all[!duplicated(all$id), ]
  covers <- vapply(items, function(x) all$id %in% x$id, logical(nrow(all)))
  covers <- matrix(covers, nrow = nrow(all))
  out$rows_informative <- length(unique(rows[colSums(covers) < nrow(all)]))
  in_all <- rowSums(!covers) == 0
  each_standard <- all(vapply(items, function(x) any(x$tier == 1L), logical(1)))
  out$uniformity <- if (any(in_all & all$tier == 1L) ||
                          any(in_all) && !each_standard) "uniform" else "mixed"
  # The choice to describe: the one that leaves the fewest rows out. Every value
  # with a standard choice, but no standard one in common, is described by the
  # standard choices, and a niche one that fits all rows goes in the note.
  differ <- apply(covers, 1L, function(x) length(unique(rows[!x])))
  if (out$uniformity == "mixed" && each_standard) {
    if (any(in_all)) {
      out$note <- paste0("one niche choice fits all rows: ",
                         all$label[which(in_all)[1L]])
    }
    differ[all$tier > 1L] <- Inf
  }
  best <- order(differ, all$tier, nchar(all$label))[1L]
  out$choice <- all$label[best]
  left <- sort(unique(rows[!covers[best, ]]))
  out$rows_differ <- list(as.integer(left))
  if (length(left) > 0L) {
    needs <- vapply(left, function(r) {
      x <- items[[which(rows == r & !covers[best, ])[1L]]]
      x <- x[order(x$tier, nchar(x$label)), ]
      paste0("row ", r, ": ", x$label[1L])
    }, character(1))
    needs <- paste0(
      paste(utils::head(needs, 3L), collapse = "; "),
      if (length(needs) > 3L) paste0("; and ", length(needs) - 3L, " more")
    )
    out$note <- if (is.na(out$note)) needs else paste0(needs, "; ", out$note)
  }
  out
}

# Internal: the two tables of a batch with a source, from its rows with `.fits`.
.judge_sources <- function(out, source, ids) {
  known <- !is.na(source) & !.is_interpretation(out$check) %in% TRUE
  by_source <- list()
  by_choice <- list()
  for (s in unique(source[known])) {
    rows <- out[known & source == s, ]
    id <- ids[which(known & source == s)[1L], , drop = FALSE]
    kinds <- list()
    for (i in seq_len(nrow(rows))) {
      for (kind in names(rows$.fits[[i]])) {
        # rounding and signs are compared within one kind of value
        name <- if (kind %in% c("rounding", "sign")) {
          paste0(kind, " (", rows$check[i], ")")
        } else {
          kind
        }
        kinds[[name]]$items <- c(kinds[[name]]$items, list(rows$.fits[[i]][[kind]]))
        kinds[[name]]$rows <- c(kinds[[name]]$rows, rows$row[i])
      }
    }
    names(kinds) <- as.character(names(kinds))
    kinds <- kinds[order(sub(" .*", "", names(kinds)))]
    found <- lapply(kinds, function(k) .compare_choices(k$items, k$rows))
    uniformity <- vapply(found, `[[`, character(1), "uniformity")
    rounding <- kinds[startsWith(names(kinds), "rounding")]
    if (length(rounding) > 1L &&
          !any(uniformity[names(rounding)] == "mixed")) {
      forms <- lapply(unlist(lapply(rounding, `[[`, "items"), recursive = FALSE),
                      `[[`, "id")
      if (length(Reduce(intersect, forms)) == 0L) {
        found[["rounding (between kinds of value)"]] <- list(
          uniformity = NA_character_, choice = NA_character_,
          rows_compared = length(unique(rows$row)), rows_informative = NA_integer_,
          rows_differ = list(integer(0)),
          note = "some kinds of value fit only if rounded and others only if truncated"
        )
      }
    }
    checked <- !is.na(rows$consistent)
    n_rows <- length(unique(rows$row))
    n_bad <- sum(rows$consistent %in% FALSE)
    # "other software only" needs a choice that the stated software does not offer
    level <- if (!any(checked)) {
      NA_integer_
    } else if (n_bad > 0L) {
      3L
    } else if (any(rows$verdict %in% c(.niche_verdict, "other software only"))) {
      2L
    } else {
      1L
    }
    mixed <- names(found)[uniformity == "mixed"]
    by_source[[s]] <- dplyr::bind_cols(id, tibble::tibble(
      rows = n_rows,
      values = sum(checked),
      inconsistent = n_bad,
      verdict = c("consistent", .niche_verdict, "inconsistent")[level],
      uniformity = if (length(mixed) > 0L) {
        "mixed"
      } else if (any(uniformity == "uniform")) {
        "uniform"
      } else {
        "not compared"
      },
      mixed_in = if (length(mixed) > 0L) paste(mixed, collapse = ", ") else NA_character_
    ))
    if (length(found) > 0L) {
      by_choice[[s]] <- dplyr::bind_cols(
        id[rep(1L, length(found)), , drop = FALSE],
        tibble::tibble(kind = names(found)),
        dplyr::bind_rows(lapply(found, tibble::as_tibble))
      )
    }
  }
  list(
    row = out$row, check = out$check, labels = names(by_source),
    by_source = dplyr::bind_rows(by_source),
    by_choice = dplyr::bind_rows(by_choice)
  )
}

# Internal: the source tables of a result, or NULL if there are none or if rows
# were added or removed since, so that they no longer describe it.
.sources_of <- function(x) {
  found <- attr(x, "sources", exact = TRUE)
  if (is.null(found) || !identical(found$row, x[["row"]]) ||
        !identical(found$check, x[["check"]])) {
    return(NULL)
  }
  found
}

#' Do the results from one source share their analytic choices?
#'
#' A table in a paper is usually made in one go, by one person with one program.
#' It is less plausible that one row was rounded and the next truncated, or that
#' the formula for *d* changes halfway. [recalc_batch()] with a `source` compares
#' the rows of each source, and `recalc_sources()` returns what it found.
#'
#' @section Two separate answers:
#' `verdict` says whether the values can be reproduced. It is the verdict of the
#' worst value:
#' \describe{
#'   \item{consistent}{A standard choice reproduces every value.}
#'   \item{consistent but niche choices}{Every value can be reproduced, but at least one
#'     only with a niche choice, or with one that the stated software does not
#'     offer.}
#'   \item{inconsistent}{At least one value cannot be reproduced.}
#' }
#' `uniformity` says whether one choice explains all rows:
#' \describe{
#'   \item{uniform}{For each kind of choice, at least one choice fits every row.}
#'   \item{mixed}{For at least one kind of choice, none does.}
#'   \item{not compared}{No kind of choice could be compared in two or more rows.}
#' }
#' With the same `verdict`, mixed is weaker than uniform. Otherwise the two are not
#' ranked: recalc takes no position on whether "consistent, mixed" is better or
#' worse than "consistent but niche choices, uniform".
#'
#' Uniformity never changes a verdict. A mixed source is a reason to look again,
#' not an error. One wrong row is enough to cause it, and authors can have a good
#' reason, such as Welch's test after a test of equal variances, or Fisher's test
#' for small counts. "Uniform" is not evidence that a source is right either: most
#' rows fit several choices. `rows_informative` says how many rule one out.
#'
#' @section What is compared:
#' Rounding or truncation, and the sign of *t* and *d*, are compared within one
#' kind of value: *p* with *p*, *d* with *d*. The test, the formula for *d* with its
#' correction, the CI method and the odds ratio estimator are compared over all
#' values. Values that are inconsistent fit no choice and are left out. So is a
#' choice that you set yourself. "Printed without a sign" counts as a
#' sign convention.
#'
#' @param x A result of [recalc_batch()] with a `source`. Filtering its rows
#'   removes the comparison, because it no longer describes them.
#' @param by_choice If `TRUE`, one row for each kind of choice within each source.
#' @return A tibble with the source columns and, by default, `rows` (rows of the
#'   data), `values` (reported values checked), `inconsistent` (how many of them
#'   are), `verdict`, `uniformity` and `mixed_in` (the kinds of choice that are
#'   mixed).
#'
#'   With `by_choice = TRUE`: `kind`, `uniformity`, `choice` (a choice that fits the
#'   most rows), `rows_compared`, `rows_informative` (rows that rule out at least one
#'   choice that fits another row), `rows_differ` (a list: the rows that `choice`
#'   does not fit) and `note` (what those rows fit instead).
#'   `uniformity` is `NA` for "rounding (between kinds of value)", which
#'   is mentioned but does not make a source mixed.
#' @family helpers
#' @examples
#' coefficients <- data.frame(
#'   table = "Table 2",
#'   b = c(1.0213, 2.1342, 1), se = c(0.3207, 0.7126, 0.32),
#'   b_digits = c(4, 4, 2), se_digits = c(4, 4, 2),
#'   t = c(3.19, 3.00, 3.05), t_digits = 2
#' )
#' res <- recalc_batch(coefficients, recalc_t_from_b_se, source = "table")
#' recalc_sources(res)
#' recalc_sources(res, by_choice = TRUE)
#' @export
recalc_sources <- function(x, by_choice = FALSE) {
  found <- .sources_of(x)
  if (is.null(found)) {
    stop(
      "`x` has no comparison of sources. Use the result of recalc_batch() with ",
      "`source`, before removing or adding rows.",
      call. = FALSE
    )
  }
  if (isTRUE(by_choice)) found$by_choice else found$by_source
}

# Internal: the part of a printed summary about sources.
.print_sources <- function(found) {
  most <- 20L
  cat("\nBy source:\n")
  table <- found$by_source
  id <- names(table)[seq_len(match("rows", names(table)) - 1L)]
  label <- function(x) do.call(paste, c(unname(as.list(x[id])), sep = ", "))
  choices <- found$by_choice
  for (i in seq_len(min(nrow(table), most))) {
    verdict <- table$verdict[i]
    if (is.na(verdict)) verdict <- "no reported value to check"
    if (verdict == "inconsistent") {
      verdict <- paste0(table$inconsistent[i], " of ", table$values[i],
                        " values inconsistent")
    }
    cat("  ", label(table[i, ]), ": ", verdict, "; ",
        if (table$uniformity[i] == "not compared") "choices not compared" else
          paste("choices", table$uniformity[i]), "\n", sep = "")
    if (nrow(choices) == 0L) next
    here <- choices[label(choices) == label(table[i, ]), ]
    here <- here[is.na(here$uniformity) | here$uniformity == "mixed", ]
    for (j in seq_len(nrow(here))) {
      cat("    ", here$kind[j], ": ", sep = "")
      if (!is.na(here$choice[j])) {
        cat(here$choice[j], " fits ",
            here$rows_compared[j] - length(here$rows_differ[[j]]), " of ",
            here$rows_compared[j], " rows; ", sep = "")
      }
      cat(here$note[j], "\n", sep = "")
    }
  }
  if (nrow(table) > most) {
    cat("  and ", nrow(table) - most, " more: see recalc_sources()\n", sep = "")
  }
  if (any(table$uniformity == "mixed")) {
    cat(
      "\nMixed means that no one choice fits all rows of a source. It is not an error:",
      "\nauthors can have a reason to switch, and one wrong row is enough to cause it.\n"
    )
  }
}
