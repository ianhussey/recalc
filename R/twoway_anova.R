#' Recalculate a two-way between-groups ANOVA from cell means, SDs and Ns
#'
#' Recalculates F, *p* and eta-squared of both main effects and the interaction
#' from the mean, SD and n of each cell, and compares them with the reported
#' values. If the cells differ in size, the main effects depend on the type of sums
#' of squares, which papers rarely state, so types I, II and III are all tried.
#'
#' @details
#' Every mean and SD can lie anywhere in its rounding interval. With up to 12 cells the
#' recalculated range of F is exact. With more cells it can be slightly wider than the
#' exact range, never narrower.
#'
#' With equal cell sizes all types of sums of squares are the same. Otherwise:
#' * Type I takes the factors in order, so there is one version with the row factor
#'   first and one with the column factor first. It is the default of `aov()` in R.
#' * Type II adjusts each main effect for the other.
#' * Type III also adjusts them for the interaction. It is the default of SPSS, SAS,
#'   Stata, jamovi, JASP and Prism.
#'
#' The sum of squares of the interaction, its F and its *p* are the same in all of them. Its share of
#' all sums of squares in the ANOVA table is not, because the main effects differ.
#'
#' A value called eta-squared may be partial eta-squared, the share of the corrected
#' total sum of squares, or the share of the sum of all rows in the ANOVA table. The last two
#' differ only for unequal cells. A *p* or partial eta-squared that is exactly
#' what the reported, rounded F gives is consistent.
#'
#' If two or more of the values are reported and each is consistent, a last row asks whether
#' one type of sums of squares, with one F per effect, gives them all.
#'
#' The check follows Nick Brown's (2018) `f_range()`, which did this for one-way and two-way
#' designs and was built on the rpsychi package (Okumura). `f_range()` treats unequal cells
#' approximately. This check uses the sums of squares that statistics programs report.
#'
#' @section When a correct result does not fit:
#' The model is a between-groups ANOVA with both main effects and their interaction.
#' The check does not apply to a model without the interaction, with covariates or a
#' third factor, with repeated measures or with weighted data, or if the cell
#' statistics and the test are from different people, for example because of missing
#' data. An F reported as "F < 1" is not F = 1: leave it out (`NA`).
#'
#' @param m,sd Matrices of the cell means and SDs, with one row per level of the
#'   first factor and one column per level of the second. If the dimnames are named, the
#'   names of the factors are used in the results.
#' @param n Matrix of the cell sizes, or one number if they are all equal. Exact.
#' @param m_digits,sd_digits Decimal places the means and SDs were reported to: one
#'   number, or a matrix with one per cell. Required.
#' @param f,p,eta2 Reported F, *p* and (partial) eta-squared: three values each, for the
#'   row factor, the column factor and the interaction, with `NA` for any that was
#'   not reported (all optional).
#' @param df2 Reported error (denominator) df (optional).
#' @param f_digits,p_digits,eta2_digits,df2_digits Decimal places of each: one
#'   number, or one per effect. Required for each value given, except a *p* reported as an
#'   inequality.
#' @param p_op How *p* was reported: `"eq"`, `"lt"`, `"le"`, `"gt"` or `"ge"`; one for all
#'   effects or one for each.
#' @param ss_types Types of sums of squares to consider: `"type1_rows"` (row factor
#'   first), `"type1_columns"`, `"type2"` and `"type3"`. `NULL` (default) tries all.
#' @param eta2_types What `eta2` can be: `"partial"`, `"listed"` (share of all rows in the ANOVA
#'   table) or `"total"` (share of the corrected total). `NULL` (default) tries all.
#' @param software Optional name of the program the paper used; see
#'   [recalc_choices()].
#' @param rounding See [recalc_rounding].
#' @return A tibble with the standard columns (see [recalc]): for each effect one row
#'   for F and one for *p*, and one for eta-squared if it was given. Without reported
#'   values the rows show the recalculated ranges.
#' @references
#' Brown, N. J. L. (2018). *Some quick and dirty R code for checking between-subjects F (and
#' t) statistics*. <https://steamtraen.blogspot.com/2018/01/some-quick-and-dirty-r-code-for.html>
#'
#' Okumura, Y. *rpsychi: Statistics for psychiatric research* (version 0.8). R package, no
#' longer on CRAN.
#' @family t-tests and ANOVA
#' @examples
#' # 2 x 2 design: treatment in rows, sex in columns
#' recalc_twoway_anova(
#'   m = rbind(c(5.21, 4.87), c(6.02, 6.55)),
#'   sd = rbind(c(1.32, 1.18), c(1.41, 1.25)),
#'   n = rbind(c(30, 24), c(29, 35)),
#'   m_digits = 2, sd_digits = 2,
#'   f = c(26.75, 0.15, 3.18), f_digits = 2,
#'   p = c(0.001, 0.70, 0.077), p_op = c("lt", "eq", "eq"), p_digits = c(3, 2, 3)
#' )
#' @export
recalc_twoway_anova <- function(
  m,
  sd,
  n,
  m_digits = NULL,
  sd_digits = NULL,
  f = NULL,
  f_digits = NULL,
  df2 = NULL,
  df2_digits = NULL,
  p = NULL,
  p_digits = NULL,
  p_op = "eq",
  eta2 = NULL,
  eta2_digits = NULL,
  ss_types = NULL,
  eta2_types = NULL,
  software = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_twoway_anova"))
  .validate_inputs(vector_ok = c("m", "sd", "n", "f", "p", "eta2"))
  if (!is.matrix(m) || !is.matrix(sd) || !identical(dim(m), dim(sd)) ||
        any(dim(m) < 2L)) {
    stop("`m` and `sd` must be matrices of the same size, with at least 2 rows and ",
         "2 columns: one row per level of the first factor and one column per level ",
         "of the second.", call. = FALSE)
  }
  if (length(n) == 1L) n <- matrix(n, nrow(m), ncol(m))
  if (!is.matrix(n) || !identical(dim(n), dim(m))) {
    stop("`n` must be a matrix like `m`, or one number if all cells are equal.",
         call. = FALSE)
  }
  if (anyNA(m) || anyNA(sd) || anyNA(n)) {
    stop("Every cell needs a mean, an SD and an n.", call. = FALSE)
  }
  if (any(n < 2 | n != round(n))) {
    stop("`n` must be whole numbers of 2 or more.", call. = FALSE)
  }
  three <- function(x, name) {
    if (is.null(x)) return(rep(NA_real_, 3L))
    if (length(x) != 3L) {
      stop("`", name, "` must have three values: row factor, column factor and ",
           "interaction. Use NA for one that was not reported.", call. = FALSE)
    }
    as.numeric(x)
  }
  f <- three(f, "f")
  p <- three(p, "p")
  eta2 <- three(eta2, "eta2")
  if (any(f < 0, na.rm = TRUE)) {
    stop("`f` must be 0 or more.", call. = FALSE)
  }
  p_op <- vapply(p_op, match.arg, character(1), choices = .p_op_choices,
                 USE.NAMES = FALSE)
  p_op <- .digits_each(p_op, 3L, "p_op")
  .need_digits(
    list(m, sd, f, df2, ifelse(p_op == "eq", p, NA), eta2),
    list(m_digits = m_digits, sd_digits = sd_digits, f_digits = f_digits,
         df2_digits = df2_digits, p_digits = p_digits, eta2_digits = eta2_digits)
  )
  each <- function(digits, name) {
    if (is.null(digits)) rep(NA_real_, 3L) else .digits_each(digits, 3L, name)
  }
  f_digits <- each(f_digits, "f_digits")
  p_digits <- each(p_digits, "p_digits")
  eta2_digits <- each(eta2_digits, "eta2_digits")
  rounding <- .rw_mode(rounding)
  software <- .match_software(software)
  set <- c("ss_types", "eta2_types")[c(!is.null(ss_types), !is.null(eta2_types))]
  types <- .validate_methods(ss_types, .ss_types, "ss_types")
  etas <- .validate_methods(eta2_types, .eta2_types, "eta2_types")

  m_int <- .intervals(as.vector(m), as.vector(m_digits), rounding = rounding)
  sd_int <- .intervals(as.vector(sd), as.vector(sd_digits), lo = 0,
                       rounding = rounding)
  by_type <- .twoway_by_type(m_int, sd_int, n, types)
  se_int <- Map(function(s, n) s * sqrt(n), sd_int, as.vector(n))
  if_se <- .twoway_by_type(m_int, se_int, n, types)
  df1 <- c(nrow(m) - 1, ncol(m) - 1, (nrow(m) - 1) * (ncol(m) - 1))
  df_error <- sum(n) - length(n)
  effects <- names(dimnames(m))
  if (is.null(effects) || anyNA(effects) || any(effects == "") ||
        effects[1] == effects[2]) {
    effects <- c("rows", "columns")
  }
  effects <- c(effects, "interaction")
  touches <- function(range, interval) {
    .at_least(range[2], interval[1]) && .at_least(interval[2], range[1])
  }

  # one row: `ranges` and `se_ranges` have one recalculated range per method
  row_for <- function(check, value, interval, ranges, se_ranges, cols, quantity) {
    lo <- vapply(ranges, `[`, numeric(1), 1)
    hi <- vapply(ranges, `[`, numeric(1), 2)
    reached <- vapply(ranges, touches, logical(1), interval = interval)
    row <- .standard_row(check, if (is.na(value)) NULL else value, interval,
                         min(lo), max(hi), any(reached))
    if (is.na(value)) return(row)
    if (length(cols) > 0L) {
      row <- .with_verdict(
        row, .judge(names(ranges), cols, quantity, reached, any(reached), software, set)
      )
    }
    row <- .with_distance(row, lo, hi)
    if (!any(reached) &&
          any(vapply(se_ranges, touches, logical(1), interval = interval))) {
      row$verdict <- .fits_if_se
      row$matched_by <- "if the SDs were SEs"
    }
    row
  }
  partial <- function(f, df1) ifelse(is.infinite(f), 1, f * df1 / (f * df1 + df_error))

  rows <- list()
  if (!is.null(df2) && !is.na(df2)) {
    rows$df2 <- recalc_result("two-way ANOVA: df2", df2,
                              reported_interval(df2, df2_digits, rounding = rounding),
                              c(lower = df_error, upper = df_error))
  }
  # which types of sums of squares give all values of an effect with one F
  together <- rep(TRUE, length(types))
  for (e in 1:3) {
    # equal cells, and F of the interaction, do not depend on the type
    unequal <- length(unique(as.vector(n))) > 1L
    typed <- e < 3L && unequal
    ss_col <- if (typed) "ss_type"
    label <- function(what) paste0("two-way ANOVA: ", what, " (", effects[e], ")")
    f_int <- reported_interval(f[e], f_digits[e], rounding = rounding)
    p_int <- reported_interval(p[e], p_digits[e], p_op[e], rounding)
    eta2_int <- reported_interval(eta2[e], eta2_digits[e], rounding = rounding)
    f_ranges <- lapply(by_type, function(x) x$f[[e]])
    to_p <- function(ranges) {
      lapply(ranges, function(r) {
        rev(stats::pf(r, df1[e], df_error, lower.tail = FALSE))
      })
    }
    se_f <- lapply(if_se, function(x) x$f[[e]])
    f_row <- row_for(label("F"), f[e], f_int, f_ranges, se_f, ss_col,
                     "two-way ANOVA")
    rows <- c(rows, list(f_row))

    # p and partial eta-squared may have been looked up from the F in the paper
    from_f <- !is.na(f[e]) && f_row$consistent %in% TRUE
    given <- function(value, int) {
      from_f && .at_least(value, int[1]) && .at_least(int[2], value)
    }
    p_row <- row_for(label("p"), p[e], p_int, to_p(f_ranges), to_p(se_f), ss_col,
                     "two-way ANOVA")
    p_given <- stats::pf(f[e], df1[e], df_error, lower.tail = FALSE)
    if (from_f && p_op[e] == "eq" && p_row$consistent %in% FALSE) {
      p_row <- .from_reported_t(p_row, p_given, .from_f)
    }
    rows <- c(rows, list(.with_significance(p_row)))

    eta2_fits <- rep(TRUE, length(types))
    if (!is.na(eta2[e])) {
      to_eta2 <- function(by) {
        out <- lapply(by, function(x) {
          x <- list(partial = partial(x$f[[e]], df1[e]), listed = x$listed[[e]],
                    total = x$total[[e]])
          x[etas]
        })
        out <- unlist(out, recursive = FALSE, use.names = FALSE)
        names(out) <- paste(rep(names(by), each = length(etas)), etas, sep = "|")
        out
      }
      ranges <- shown <- to_eta2(by_type)
      # the share of the listed effects depends on the type for the interaction too
      typed_eta2 <- typed || unequal && "listed" %in% etas
      if (!typed_eta2) {
        shown <- ranges[seq_along(etas)]
        names(shown) <- etas
      }
      eta2_row <- row_for(label("eta-squared"), eta2[e], eta2_int, shown,
                          to_eta2(if_se),
                          c(if (typed_eta2) "ss_type", "eta2_type"),
                          c("two-way ANOVA", "two-way eta-squared"))
      same <- if (typed_eta2 && !typed) setdiff(etas, "listed")
      if (length(same) > 0L && eta2_row$consistent %in% TRUE) {
        # one that is the same for all types needs no type in `matched_by`
        no_type <- stats::setNames(ranges[paste(types[1], same, sep = "|")], same)
        no_type <- row_for(label("eta-squared"), eta2[e], eta2_int, no_type, list(),
                           "eta2_type", "two-way eta-squared")
        if (no_type$verdict %in% "consistent") {
          eta2_row$matched_by <- no_type$matched_by
        }
      }
      eta2_given <- partial(f[e], df1[e])
      if (from_f && "partial" %in% etas && eta2_row$consistent %in% FALSE) {
        eta2_row <- .from_reported_t(eta2_row, eta2_given, .from_f)
      }
      rows <- c(rows, list(eta2_row))
    }

    together <- together & vapply(seq_along(types), function(i) {
      fits <- list(f_ranges[[i]])
      if (!is.na(f[e])) fits <- c(fits, list(f_int))
      if (!is.na(p[e]) && !(p_op[e] == "eq" && given(p_given, p_int))) {
        bounds <- pmin(pmax(p_int, 0), 1)
        fits <- c(fits, list(
          rev(stats::qf(bounds, df1[e], df_error, lower.tail = FALSE))
        ))
      }
      one_f <- .at_least(min(vapply(fits, max, numeric(1))),
                         max(vapply(fits, min, numeric(1))))
      if (!one_f || is.na(eta2[e])) return(one_f)
      if ("partial" %in% etas) {
        if (given(eta2_given, eta2_int)) return(TRUE)
        bounds <- pmin(pmax(eta2_int, 0), 1)
        with_eta2 <- c(fits, list(bounds / (1 - bounds) * df_error / df1[e]))
        if (.at_least(min(vapply(with_eta2, max, numeric(1))),
                      max(vapply(with_eta2, min, numeric(1))))) {
          return(TRUE)
        }
      }
      whole <- ranges[paste(types[i], setdiff(etas, "partial"), sep = "|")]
      length(setdiff(etas, "partial")) > 0L &&
        any(vapply(whole, touches, logical(1), interval = eta2_int))
    }, logical(1))
  }
  rows <- dplyr::bind_rows(rows)

  if (sum(!is.na(c(f, p, eta2))) >= 2L && !any(rows$consistent %in% FALSE)) {
    rows <- dplyr::bind_rows(rows, .standard_row(
      .one_set_check[4], NA_real_, c(NA_real_, NA_real_), NA_real_, NA_real_,
      any(together)
    ) |> .set_consistent(any(together)))
  }
  .new_recalc_tbl(rows)
}

.ss_types <- c("type1_rows", "type1_columns", "type2", "type3")
.eta2_types <- c("partial", "listed", "total")

# Internal: for each type of sums of squares, the ranges of F and of the shares of the
# sums of squares, over the rounding intervals. Lists of three: rows, columns, interaction.
.twoway_by_type <- function(m_int, sd_int, n, types) {
  m_lo <- vapply(m_int, `[`, numeric(1), 1)
  m_hi <- vapply(m_int, `[`, numeric(1), 2)
  # an SD that rounds to 0 is not taken as exactly 0
  s_lo <- pmax(vapply(sd_int, `[`, numeric(1), 1), 1e-8)
  s_hi <- pmax(vapply(sd_int, `[`, numeric(1), 2), 1e-8)
  w <- as.vector(n)
  df_error <- sum(w) - length(w)
  error <- c(sum((w - 1) * s_lo^2), sum((w - 1) * s_hi^2))
  forms <- .twoway_forms(n)
  df1 <- c(nrow(n) - 1, ncol(n) - 1, (nrow(n) - 1) * (ncol(n) - 1))
  # equal cells give the same matrix several times
  done <- list()
  range_of <- function(q) {
    for (d in done) {
      if (max(abs(d$q - q)) < 1e-9 * max(w)) return(d$range)
    }
    range <- .quadratic_range(q, m_lo, m_hi)
    done[[length(done) + 1L]] <<- list(q = q, range = range)
    range
  }
  share <- function(part, others) {
    c(part[1] / (part[1] + others[2] + error[2]),
      part[2] / (part[2] + others[1] + error[1]))
  }
  out <- lapply(types, function(type) {
    q <- list(forms[[type]]$rows, forms[[type]]$columns, forms$interaction)
    ss <- lapply(q, range_of)
    list(
      f = lapply(1:3, function(e) ss[[e]] / df1[e] / (rev(error) / df_error)),
      listed = lapply(1:3, function(e) {
        share(ss[[e]], Reduce(`+`, ss[-e]))
      }),
      total = lapply(1:3, function(e) {
        share(ss[[e]], range_of(forms$model - q[[e]]))
      })
    )
  })
  names(out) <- types
  out
}

# Internal: every sum of squares of a two-way ANOVA is m'Qm for the vector m of cell
# means, with a matrix Q that depends only on the cell sizes. Returns these matrices.
.twoway_forms <- function(n) {
  a <- nrow(n)
  b <- ncol(n)
  root <- sqrt(as.vector(n))
  # effect coding, which type III needs
  code <- function(k) rbind(diag(k - 1), -1)
  row <- code(a)[rep(seq_len(a), b), , drop = FALSE]
  col <- code(b)[rep(seq_len(b), each = a), , drop = FALSE]
  both <- do.call(cbind, lapply(seq_len(b - 1), function(j) row * col[, j]))
  one <- rep(1, a * b)
  # the sum of squares explained by a model
  fit <- function(...) {
    u <- qr.Q(qr(root * cbind(...)))
    tcrossprod(root * u)
  }
  full <- fit(one, row, col, both)
  main <- fit(one, row, col)
  type2 <- list(rows = main - fit(one, col), columns = main - fit(one, row))
  list(
    interaction = full - main,
    model = full - fit(one),
    type1_rows = list(rows = fit(one, row) - fit(one), columns = type2$columns),
    type1_columns = list(rows = type2$rows, columns = fit(one, col) - fit(one)),
    type2 = type2,
    type3 = list(rows = full - fit(one, col, both), columns = full - fit(one, row, both))
  )
}

# Internal: smallest and largest x'Qx for x between `lo` and `hi`, where Q is positive
# semi-definite and ignores a constant added to x. The limits may be slightly too
# wide, never too narrow.
.quadratic_range <- function(q, lo, hi) {
  centre <- mean(c(lo, hi))
  lo <- lo - centre
  hi <- hi - centre
  value <- function(x) sum(x * (q %*% x))
  # smallest: one coordinate at a time
  x <- (lo + hi) / 2
  moves <- diag(q) > 1e-12 * max(diag(q))
  for (step in 1:500) {
    before <- x
    for (i in which(moves)) {
      x[i] <- min(max(x[i] - sum(q[i, ] * x) / q[i, i], lo[i]), hi[i])
    }
    if (max(abs(x - before)) <= 1e-12 * max(hi - lo, 1e-300)) break
  }
  # x'Qx is convex, so it lies above its tangent at x. The lowest point of the
  # tangent is a limit that holds even if the search stopped early.
  slope <- 2 * drop(q %*% x)
  smallest <- max(0, value(x) + sum(pmin(slope * (lo - x), slope * (hi - x))))
  # largest: a convex function, so it is at a corner
  if (length(lo) <= 12L) {
    ends <- as.matrix(expand.grid(Map(c, lo, hi)))
    largest <- max(rowSums((ends %*% q) * ends))
  } else {
    # too many corners: an upper limit, from the size of each term
    mid <- (lo + hi) / 2
    half <- (hi - lo) / 2
    largest <- value(mid) + 2 * sum(half * abs(q %*% mid)) + sum(half * (abs(q) %*% half))
  }
  c(smallest, max(largest, smallest))
}
