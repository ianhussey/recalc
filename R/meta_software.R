# Which program can make which meta-analysis ------------------------------------
#
# A meta-analysis is one model fitted to one set of studies, so what a program can
# make is a combination of choices and not a list of separate ones: metafor and meta
# both use REML by default, but define I-squared differently. This file describes the
# programs, and `recalc_meta_smd()` asks each of them about every combination.
#
# Entries come from the program's documentation or source code. For each kind of
# choice, `yes` are the choices the program is known to offer. The others count as
# "no" if the kind is in `complete`, and as "unknown" if it is not.

.tau2_methods <- c("common", "DL", "REML", "ML", "PM", "HE", "HS", "SJ")
.meta_ci_methods <- c("wald", "hk", "hk_trunc", "t")
.i2_methods <- c("q", "tau2")
.prediction_methods <- c("normal", "t_k1", "t_k2", "t_k1_hk", "t_k2_hk")

.meta_program <- function(program, family, versions, tau2, ci, i2, prediction,
                          complete, defaults = list(), pairs = NULL, source) {
  list(program = program, family = family, versions = versions,
       offers = list(tau2_method = tau2, ci_method = ci, i2_method = i2,
                     prediction_method = prediction),
       complete = complete, defaults = defaults, pairs = pairs, source = source)
}

.meta_default <- function(tau2, ci, i2, prediction = NA_character_) {
  c(tau2_method = tau2, ci_method = ci, i2_method = i2, prediction_method = prediction)
}

.meta_programs <- function() {
  kinds <- c("tau2_method", "ci_method", "i2_method", "prediction_method")
  stata <- "Stata manual, meta summarize, Methods and formulas"
  list(
    # rma.uni() and predict.rma() in metafor 4.4: the interval for prediction uses
    # the same SE and distribution as the CI, unless pi.type is set
    .meta_program(
      "metafor", "R", "4.4", .tau2_methods, .meta_ci_methods, "tau2",
      .prediction_methods, kinds,
      list(.meta_default("REML", "wald", "tau2", "normal")),
      pairs = list(wald = c("normal", "t_k1", "t_k2"), t = c("t_k1", "t_k2"),
                   hk = c("t_k1_hk", "t_k2_hk"), hk_trunc = c("t_k1_hk", "t_k2_hk")),
      source = "source code of rma.uni() and predict.rma()"
    ),
    # meta: DL until 4, REML from 5.0; prediction df k - 2 until 7, k - 1 from 8.0
    .meta_program(
      "meta", "R", "up to 8", .tau2_methods, c("wald", "hk", "hk_trunc"),
      .i2_methods, .prediction_methods, c("tau2_method", "i2_method"),
      list(.meta_default("DL", "wald", "q", "t_k2"),
           .meta_default("REML", "wald", "q", "t_k2"),
           .meta_default("REML", "wald", "q", "t_k1")),
      source = "help page and NEWS of the package"
    ),
    .meta_program(
      "Stata meta", "Stata", "16 and later", .tau2_methods, .meta_ci_methods,
      "tau2", "t_k2", kinds, list(.meta_default("REML", "wald", "tau2", "t_k2")),
      source = stata
    ),
    # metan 4 (2020) added many models, so what is not listed is unknown
    .meta_program(
      "Stata metan", "Stata", "all", c("common", "DL", "REML"), "wald", .i2_methods,
      "t_k2", character(),
      list(.meta_default("common", "wald", "q"),
           .meta_default("DL", "wald", "q", "t_k2")),
      source = "help file of metan 9, and the authors' announcement of version 4"
    ),
    .meta_program(
      "RevMan 5", "RevMan", "5", c("common", "DL"), "wald", "q", character(),
      c("tau2_method", "ci_method", "i2_method"),
      list(.meta_default("common", "wald", "q"), .meta_default("DL", "wald", "q")),
      source = "Statistical algorithms in Review Manager 5"
    ),
    .meta_program(
      "RevMan Web", "RevMan", "current", c("common", "DL", "REML"), c("wald", "hk"),
      "tau2", c("normal", "t_k1_hk"), kinds,
      list(.meta_default("REML", "wald", "tau2", "normal")),
      pairs = list(wald = "normal", hk = "t_k1_hk"),
      source = "Cochrane Handbook, technical supplement to chapter 10"
    ),
    .meta_program(
      "CMA", "CMA", "3", c("common", "DL"), c("wald", "t"), character(),
      character(), character(), source = "Suurmond et al. (2017), Table B1"
    ),
    .meta_program(
      "SPSS", "SPSS", "28 and later", setdiff(.tau2_methods, "common"),
      c("hk", "hk_trunc"), character(), character(), character(),
      source = "Sen and Yildirim (2022)"
    ),
    # JASP runs metafor
    .meta_program(
      "JASP", "JASP", "0.19 and later", "REML", "hk", "tau2", "t_k1_hk", character(),
      list(.meta_default("REML", "hk", "tau2", "t_k1_hk")),
      source = "Bartos et al. (2025), arXiv:2509.09845"
    ),
    .meta_program(
      "Meta-Essentials", "Meta-Essentials", "1", c("common", "DL"), "hk", character(),
      character(), "tau2_method", list(.meta_default("DL", "hk", "q")),
      source = "Suurmond et al. (2017)"
    )
  )
}

#' Which software can make which kind of meta-analysis
#'
#' \ifelse{html}{\href{https://lifecycle.r-lib.org/articles/stages.html#experimental}{\figure{lifecycle-experimental.svg}{options: alt='[Experimental]'}}}{\strong{[Experimental]}}
#'
#' What [recalc_meta_smd()] knows about each program: the estimators of the variance
#' between studies, the confidence and prediction intervals and the definitions of
#' I-squared that it offers, and which of them are its defaults.
#'
#' @details
#' `family` is the wider program, so that `software = "R"` stands for metafor and
#' meta, `"Stata"` for its `meta` and `metan` commands, and `"RevMan"` for both
#' versions. A choice that is not listed is one that the program does not offer if its
#' kind is in `complete`. Otherwise it is unknown, and an unknown never counts against a
#' reported value.
#'
#' The entries come from documentation and source code. Only metafor was run to
#' confirm them.
#'
#' @return A tibble with one row per program: `program`, `family`, `versions`,
#'   `tau2_methods`, `ci_methods`, `i2_methods`, `prediction_methods` (each a list of
#'   names used by [recalc_meta_smd()]), `complete`, `defaults` and `source`.
#' @family meta-analysis
#' @examples
#' recalc_meta_software()
#' @export
recalc_meta_software <- function() {
  programs <- .meta_programs()
  one <- function(field) vapply(programs, `[[`, character(1), field)
  offers <- function(kind) {
    vapply(programs, function(x) paste(x$offers[[kind]], collapse = ", "), character(1))
  }
  tibble::tibble(
    program = one("program"), family = one("family"), versions = one("versions"),
    tau2_methods = offers("tau2_method"), ci_methods = offers("ci_method"),
    i2_methods = offers("i2_method"), prediction_methods = offers("prediction_method"),
    complete = vapply(programs, function(x) paste(x$complete, collapse = ", "),
                      character(1)),
    defaults = vapply(programs, function(x) {
      paste(vapply(x$defaults, function(d) {
        paste(d[!is.na(d)], collapse = " + ")
      }, character(1)), collapse = "; ")
    }, character(1)),
    source = one("source")
  )
}

# Internal: the programs meant by `software`, by program or family.
.match_meta_software <- function(software) {
  if (is.null(software) || all(is.na(software))) {
    return(NULL)
  }
  programs <- recalc_meta_software()
  known <- tolower(c(programs$program, programs$family))
  asked <- tolower(trimws(as.character(software)))
  asked[asked %in% "comprehensive meta-analysis"] <- "cma"
  asked[asked %in% "metan"] <- "stata metan"
  if (!is.character(software) || anyNA(asked) || !all(asked %in% known)) {
    stop(
      "`software` must be one of: ",
      paste(unique(c(programs$family, programs$program)), collapse = ", "),
      ". Leave it out for any other program.",
      call. = FALSE
    )
  }
  programs$program[tolower(programs$program) %in% asked |
                     tolower(programs$family) %in% asked]
}

# Internal: can each program make each strategy? A matrix of "yes", "no" and
# "unknown", one row per strategy. A choice that is NA does not matter for the values
# reported, so it rules nothing out.
.meta_status <- function(strategies) {
  programs <- .meta_programs()
  names <- vapply(programs, `[[`, character(1), "program")
  out <- vapply(programs, function(x) {
    status <- rep("yes", nrow(strategies))
    for (kind in names(x$offers)) {
      value <- strategies[[kind]]
      # with DL the two definitions of I-squared are the same, and without a
      # variance between studies there is only the one from Q
      same <- kind == "i2_method" & strategies$tau2_method %in% c("DL", "common")
      offered <- is.na(value) | same | value %in% x$offers[[kind]]
      if (kind == "prediction_method" && !is.null(x$pairs)) {
        paired <- vapply(seq_along(value), function(i) {
          is.na(value[i]) || is.na(strategies$ci_method[i]) ||
            value[i] %in% x$pairs[[strategies$ci_method[i]]]
        }, logical(1))
        offered <- offered & paired
      }
      if (kind %in% x$complete) {
        status[!offered] <- "no"
      } else {
        status[!offered & status != "no"] <- "unknown"
      }
    }
    status
  }, character(nrow(strategies)))
  matrix(out, nrow = nrow(strategies), dimnames = list(NULL, names))
}

# Internal: the programs of which each strategy is the default setting.
.meta_default_of <- function(strategies) {
  programs <- .meta_programs()
  kinds <- c("tau2_method", "ci_method", "i2_method", "prediction_method")
  vapply(seq_len(nrow(strategies)), function(i) {
    s <- unlist(strategies[i, kinds])
    is_default <- vapply(programs, function(x) {
      any(vapply(x$defaults, function(d) {
        skip <- is.na(s)
        if (s[["tau2_method"]] %in% c("DL", "common")) skip[["i2_method"]] <- TRUE
        all(skip | (s == d) %in% TRUE)
      }, logical(1)))
    }, logical(1))
    paste(vapply(programs[is_default], `[[`, character(1), "program"), collapse = ", ")
  }, character(1))
}
