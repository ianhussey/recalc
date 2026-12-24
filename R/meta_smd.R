#' Recalculate a meta-analysis of standardised mean differences
#'
#' \ifelse{html}{\href{https://lifecycle.r-lib.org/articles/stages.html#experimental}{\figure{lifecycle-experimental.svg}{options: alt='[Experimental]'}}}{\strong{[Experimental]}}
#'
#' Pools the effect size of each study, and asks which method, and which software, gives
#' all the reported results together: the pooled effect, its confidence interval and
#' *p*, the heterogeneity statistics, the prediction interval and the study weights.
#'
#' @details
#' **One strategy for everything.** A meta-analysis is one model fitted to one set of
#' studies. A strategy is one full set of choices: how the variance between studies
#' is estimated, how the CI is made, how I-squared is defined and which distribution
#' the prediction interval uses. A mix, such as a pooled effect from DL with a CI from
#' REML, does not count as consistent. If each value is possible, but no strategy gives all
#' of them, the last row is inconsistent and names the nearest miss.
#'
#' **The answer is often several strategies.** Different estimators can give the
#' same result, above all if the estimated variance is 0, and different programs can
#' use the same formulas. `matched_by` lists what fits. It does not show which
#' program was used. `multiverse(x)$strategies` has the full table.
#'
#' **Setting constraints.** Use what the article says. `software = "R"` keeps the
#' strategies of metafor and meta, and `software = "metafor"` those of one package.
#' `tau2_methods = "DL"` keeps DL in any program. Constraints combine. See
#' [recalc_meta_software()] for what is known about each program. A result that needs a
#' strategy that the software is known not to offer has the verdict "other software only".
#'
#' **Strategies considered.**
#' * `tau2_methods`: `"common"` (a common-effect model, often called fixed-effect), and
#'   random-effects models with the estimators `"DL"` (DerSimonian-Laird), `"REML"`,
#'   `"ML"`, `"PM"` (Paule-Mandel, the same as empirical Bayes), `"HE"` (Hedges),
#'   `"HS"` (Hunter-Schmidt) and `"SJ"` (Sidik-Jonkman).
#' * `ci_methods`: `"wald"` (normal distribution), `"hk"` (Hartung-Knapp, also called
#'   Knapp-Hartung or Sidik-Jonkman), `"hk_trunc"` (Hartung-Knapp, never with a smaller
#'   SE than Wald) and `"t"` (*t* distribution without that adjustment).
#' * `i2_methods`: `"q"` (from Cochran's Q) and `"tau2"` (from the estimated variance
#'   between studies).
#' * `prediction_methods`: `"normal"`, `"t_k1"` and `"t_k2"` (*t* with k - 1 or k - 2
#'   df), and `"t_k1_hk"` and `"t_k2_hk"` (the same with the Hartung-Knapp SE).
#'
#' The common-effect model, DL and REML, with a Wald or Hartung-Knapp interval, are first
#' tier because they are the defaults of some program. The other choices are
#' "niche" unless you set them.
#'
#' **Rounding.** Studies are usually printed to two decimals, although the software used
#' all of them. Every study is therefore allowed its rounding range. Use
#' `d_digits = Inf` and so on for values that were typed in as printed. Within a strategy,
#' each value is compared with its own range, so two values can fit although no single
#' set of unrounded studies gives both. Ordinary rounding or truncation has to hold for
#' the whole meta-analysis.
#'
#' **"Not judged".** If no strategy fits, but some other value of the variance between
#' studies would explain everything, an estimator that is not tried here could be behind the
#' result. That is "not judged", unless you set `tau2_methods`.
#'
#' **What it assumes.** One effect size per study, independent of the others, and
#' inverse-variance weights. Multilevel models, robust variance estimation, Bayesian models,
#' meta-regression and corrections for publication bias will often come out as
#' inconsistent, so do not use the check for them. It pools the values as given, and does not ask
#' whether the effect size of a study is right; see [recalc_independent_t_d()]
#' for that. It works for any effect size with a symmetric interval, such as a mean difference.
#'
#' @param d Effect size of each study (*d* or *g*), at least two.
#' @param se,variance,d_ci_lower,d_ci_upper The precision of each study, in one of three
#'   forms: its standard error, its sampling variance, or both limits of its CI. The limits
#'   are read as d +/- z x SE, as in a forest plot.
#' @param estimate Reported pooled effect.
#' @param ci,prediction `c(lower, upper)`. Reported CI and prediction interval of the
#'   pooled effect.
#' @param p Reported *p* of the pooled effect.
#' @param q,q_p Reported Cochran's Q, and the *p* of the test for heterogeneity.
#' @param i2 Reported I-squared, in percent (0 to 100).
#' @param tau2,tau Reported variance between studies, or its square root.
#' @param weights Reported weight of each study, in percent. `NA` for one that is not
#'   given.
#' @param d_digits,se_digits,variance_digits,d_ci_digits Decimal places of the values of
#'   the studies: one number, or one per study.
#' @param estimate_digits,ci_digits,prediction_digits,p_digits,q_digits,q_p_digits,i2_digits,tau2_digits,tau_digits,weights_digits
#'   Decimal places of each reported result. Required for each value given, except a
#'   *p* reported as an inequality.
#' @param p_op,q_p_op How each *p* was reported: `"eq"`, `"lt"`, `"le"`, `"gt"` or
#'   `"ge"`.
#' @param conf_level Confidence level of the reported CI and prediction interval.
#' @param d_conf_level Confidence level of the CIs of the studies.
#' @param tau2_methods,ci_methods,i2_methods,prediction_methods Choices to allow; see
#'   Details. `NULL` (default) allows all of them. Choices that you set are first tier.
#' @param software The software that the article names; see
#'   [recalc_meta_software()].
#' @param rounding See [recalc_rounding].
#' @return A tibble with the standard columns (see [recalc]), one row per reported value,
#'   and a last row for one strategy that gives all of them.
#'   [multiverse()] returns a list with `strategies`: one row per strategy, with the
#'   software known to make it, its tier, the recalculated range of each value, and
#'   whether each fits.
#' @family meta-analysis
#' @references
#' Viechtbauer, W. (2010). Conducting meta-analyses in R with the metafor package.
#' *Journal of Statistical Software, 36*(3), 1-48. \doi{10.18637/jss.v036.i03}
#' @examples
#' res <- recalc_meta_smd(
#'   d = c(0.42, 0.15, 0.61, 0.08, 0.33),
#'   d_ci_lower = c(0.02, -0.21, 0.13, -0.24, -0.15),
#'   d_ci_upper = c(0.82, 0.51, 1.09, 0.40, 0.81),
#'   d_digits = 2, d_ci_digits = 2,
#'   estimate = 0.27, estimate_digits = 2, ci = c(0.09, 0.45), ci_digits = 2,
#'   i2 = 8, i2_digits = 0
#' )
#' res
#' # which strategies give all the values?
#' strategies <- multiverse(res)$strategies
#' strategies[strategies$fits_all, c("tau2_method", "ci_method", "i2_method", "software")]
#' @export
recalc_meta_smd <- function(
  d,
  se = NULL,
  variance = NULL,
  d_ci_lower = NULL,
  d_ci_upper = NULL,
  estimate = NULL,
  ci = NULL,
  p = NULL,
  q = NULL,
  q_p = NULL,
  i2 = NULL,
  tau2 = NULL,
  tau = NULL,
  prediction = NULL,
  weights = NULL,
  d_digits = NULL,
  se_digits = NULL,
  variance_digits = NULL,
  d_ci_digits = NULL,
  estimate_digits = NULL,
  ci_digits = NULL,
  p_digits = NULL,
  q_digits = NULL,
  q_p_digits = NULL,
  i2_digits = NULL,
  tau2_digits = NULL,
  tau_digits = NULL,
  prediction_digits = NULL,
  weights_digits = NULL,
  p_op = "eq",
  q_p_op = "eq",
  conf_level = 0.95,
  d_conf_level = 0.95,
  tau2_methods = NULL,
  ci_methods = NULL,
  i2_methods = NULL,
  prediction_methods = NULL,
  software = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_meta_smd"))
  .validate_inputs(vector_ok = c("d", "se", "variance", "d_ci_lower", "d_ci_upper",
                                 "d_ci", "ci", "prediction", "weights"))
  .validate_conf_level(conf_level)
  .validate_conf_level(d_conf_level)
  p_op <- match.arg(p_op, .p_op_choices)
  q_p_op <- match.arg(q_p_op, .p_op_choices)
  rounding <- .rw_mode(rounding)
  k <- length(d)
  .need_at_least(k, 2L, "studies")
  given <- function(x) !is.null(x) && !all(is.na(x))
  limits <- function(x, name) {
    if (!given(x)) return(NULL)
    if (length(x) != 2L || anyNA(x) || x[1] > x[2]) {
      stop("`", name, "` must be c(lower, upper), with the lower limit first.",
           call. = FALSE)
    }
    x
  }
  ci <- limits(ci, "ci")
  prediction <- limits(prediction, "prediction")
  in_range <- function(x, name, high, what) {
    if (given(x) && any(x < 0 | x > high, na.rm = TRUE)) {
      stop("`", name, "` must be ", what, ".", call. = FALSE)
    }
  }
  in_range(q, "q", Inf, "0 or more")
  in_range(q_p, "q_p", 1, "between 0 and 1")
  in_range(i2, "i2", 100, "a percentage from 0 to 100")
  in_range(tau2, "tau2", Inf, "0 or more")
  in_range(tau, "tau", Inf, "0 or more")
  in_range(weights, "weights", 100, "percentages from 0 to 100")
  if (given(weights) && length(weights) != k) {
    stop("`weights` must have one value per study (NA for one that is not given).",
         call. = FALSE)
  }
  .need_digits(
    list(estimate, ci, if (p_op == "eq") p, q, if (q_p_op == "eq") q_p, i2, tau2, tau,
         prediction, weights),
    list(estimate_digits = estimate_digits, ci_digits = ci_digits, p_digits = p_digits,
         q_digits = q_digits, q_p_digits = q_p_digits, i2_digits = i2_digits,
         tau2_digits = tau2_digits, tau_digits = tau_digits,
         prediction_digits = prediction_digits, weights_digits = weights_digits)
  )
  box <- .meta_box(d, se, variance, d_ci_lower, d_ci_upper, d_digits, se_digits,
                   variance_digits, d_ci_digits, d_conf_level, rounding)

  # what was reported: one interval per number
  one <- function(value, digits, op = "eq", lo = -Inf, hi = Inf) {
    if (!given(value)) return(NULL)
    x <- reported_interval(value, digits, op, rounding)
    list(c(max(x[1], lo), min(x[2], hi)))
  }
  two <- function(value, digits) {
    if (is.null(value)) NULL else .intervals(value, digits, rounding = rounding)
  }
  weight_at <- which(!is.na(weights))
  reported <- list(
    estimate = one(estimate, estimate_digits),
    ci = two(ci, ci_digits),
    p = one(p, p_digits, p_op, 0, 1),
    q = one(q, q_digits, lo = 0),
    q_p = one(q_p, q_p_digits, q_p_op, 0, 1),
    i2 = one(i2, i2_digits, lo = 0, hi = 100),
    tau2 = one(tau2, tau2_digits, lo = 0),
    tau = one(tau, tau_digits, lo = 0),
    prediction = two(prediction, prediction_digits),
    weights = if (length(weight_at) > 0L) {
      .intervals(weights[weight_at], .digits_each(weights_digits, k)[weight_at],
                 lo = 0, hi = 100, rounding = rounding)
    }
  )
  reported <- reported[!vapply(reported, is.null, logical(1))]
  if (length(reported) == 0L) {
    stop("Give at least one reported result, such as `estimate`, `ci` or `i2`.",
         call. = FALSE)
  }

  chosen <- list(
    tau2_method = .validate_methods(tau2_methods, .tau2_methods, "tau2_methods"),
    ci_method = .validate_methods(ci_methods, .meta_ci_methods, "ci_methods"),
    i2_method = .validate_methods(i2_methods, .i2_methods, "i2_methods"),
    prediction_method = .validate_methods(prediction_methods, .prediction_methods,
                                          "prediction_methods")
  )
  set <- .set_by_user(
    list(tau2_method = tau2_methods, ci_method = ci_methods, i2_method = i2_methods,
         prediction_method = prediction_methods), names(chosen)
  )
  software <- .match_meta_software(software)
  strategies <- .meta_strategies(chosen, names(reported))
  if (nrow(strategies) == 0L) {
    stop("No strategy combines the choices you set. A common-effect model has no ",
         "Hartung-Knapp or prediction interval.", call. = FALSE)
  }
  z <- list(k = k, level = conf_level, weights = weight_at)
  ranges <- .meta_ranges(box, strategies, reported, z)
  strategies <- .meta_judge(strategies, ranges, reported, software, set)

  other_tau2 <- NULL
  if (!any(strategies$fits_all) && !"tau2_method" %in% set) {
    other_tau2 <- .meta_other_tau2(box, chosen, reported, z)
  }
  shown <- list(estimate = estimate, p = p, q = q, q_p = q_p, i2 = i2, tau2 = tau2,
                tau = tau, ci = ci, prediction = prediction)
  rows <- .meta_rows(strategies, ranges, reported, shown, !is.null(other_tau2))
  if ("tau2" %in% names(reported)) rows <- .meta_tau_as_tau2(rows, ranges, reported)
  if (length(reported) > 1L && !any(rows$consistent %in% FALSE)) {
    rows <- dplyr::bind_rows(rows, .meta_together(strategies, ranges, reported, other_tau2))
  }
  strategies$.key <- NULL
  .attach_multiverse(rows, list(
    strategies = tibble::as_tibble(strategies), other_tau2 = other_tau2
  ))
}

.meta_labels <- c(
  estimate = "pooled effect", ci = "CI", p = "p", q = "Q", q_p = "p of heterogeneity",
  i2 = "I-squared", tau2 = "tau-squared", tau = "tau", prediction = "prediction interval",
  weights = "study weights"
)
.meta_prefix <- "meta-analysis: "

# Input -------------------------------------------------------------------------

# Internal: the ranges of the effect sizes and sampling variances, from any of the three
# forms of precision. Returns `y` and `v`, matrices with one row per study.
.meta_box <- function(d, se, variance, d_ci_lower, d_ci_upper, d_digits, se_digits,
                      variance_digits, d_ci_digits, d_conf_level, rounding) {
  k <- length(d)
  has_ci <- !is.null(d_ci_lower) || !is.null(d_ci_upper)
  if (has_ci && (is.null(d_ci_lower) || is.null(d_ci_upper))) {
    stop("Give both `d_ci_lower` and `d_ci_upper`.", call. = FALSE)
  }
  if (sum(!is.null(se), !is.null(variance), has_ci) != 1L) {
    stop("Give the precision of the studies in one form: `se`, `variance`, or ",
         "`d_ci_lower` and `d_ci_upper`.", call. = FALSE)
  }
  .same_length(d = d, se = se, variance = variance, d_ci_lower = d_ci_lower,
               d_ci_upper = d_ci_upper)
  if (anyNA(c(d, se, variance, d_ci_lower, d_ci_upper))) {
    stop("Every study needs an effect size and its precision. Leave out studies that ",
         "were not pooled.", call. = FALSE)
  }
  limit <- if (has_ci) c(d_ci_lower, d_ci_upper)
  .need_digits(
    list(d, se, variance, d_ci_lower),
    list(d_digits = d_digits, se_digits = se_digits, variance_digits = variance_digits,
         d_ci_digits = d_ci_digits)
  )
  as_matrix <- function(x) do.call(rbind, x)
  ranges <- function(x, digits, lo = -Inf) {
    as_matrix(.intervals(x, digits, lo = lo, rounding = rounding))
  }
  y <- ranges(d, d_digits)
  if (has_ci) {
    if (any(d_ci_lower >= d_ci_upper)) {
      stop("`d_ci_lower` must be below `d_ci_upper` for every study.", call. = FALSE)
    }
    digits <- .digits_each(d_ci_digits, k, "d_ci_digits")
    low <- ranges(d_ci_lower, digits)
    high <- ranges(d_ci_upper, digits)
    crit <- 2 * stats::qnorm(1 - (1 - d_conf_level) / 2)
    s <- cbind(high[, 1] - low[, 2], high[, 2] - low[, 1]) / crit
    middle <- (low + high) / 2
    off <- which(!(.at_least(y[, 2], middle[, 1]) & .at_least(middle[, 2], y[, 1])))
    if (length(off) > 0L) {
      warning(
        "The CI of ", if (length(off) == 1L) "study " else "studies ",
        paste(off, collapse = ", "), " is not centred on `d`. Check the values you ",
        "entered. The SE is calculated from the width of the CI.",
        call. = FALSE
      )
    }
  } else if (!is.null(se)) {
    s <- ranges(se, se_digits, lo = 0)
  } else {
    if (any(variance < 0)) {
      stop("`variance` must be 0 or more.", call. = FALSE)
    }
    s <- sqrt(ranges(variance, variance_digits, lo = 0))
  }
  if (any(s[, 2] <= 0)) {
    stop("The precision of every study must be greater than 0.", call. = FALSE)
  }
  # a precision that rounds to 0 is not taken as exactly 0
  s[, 1] <- pmax(s[, 1], s[, 2] / 100)
  list(y = y, v = s^2)
}

# Strategies --------------------------------------------------------------------

# Internal: every combination of choices that can be told apart by what was reported.
# A choice that none of the reported values depends on is NA.
.meta_strategies <- function(chosen, reported) {
  has <- function(...) any(c(...) %in% reported)
  use_ci <- has("ci", "p", "prediction")
  use_i2 <- has("i2")
  use_prediction <- has("prediction")
  use_tau2 <- use_ci || use_i2 || has("estimate", "tau2", "tau", "weights")
  if (!use_tau2) {
    chosen$tau2_method <- NA_character_
  }
  out <- expand.grid(
    prediction_method = if (use_prediction) chosen$prediction_method else NA_character_,
    i2_method = if (use_i2) chosen$i2_method else NA_character_,
    ci_method = if (use_ci) chosen$ci_method else NA_character_,
    tau2_method = chosen$tau2_method,
    # which estimator gives tau-squared beside a common-effect estimate
    heterogeneity = NA_character_,
    stringsAsFactors = FALSE
  )
  common <- out$tau2_method %in% "common"
  if (any(common)) {
    keep <- !common | (is.na(out$ci_method) | out$ci_method %in% c("wald", "t")) &
      is.na(out$prediction_method)
    out <- out[keep, ]
    common <- out$tau2_method %in% "common"
    if (has("tau2", "tau")) {
      # some programs print the estimated variance beside a common-effect result
      extra <- out[common, ]
      out <- rbind(out[!common, ], do.call(rbind, lapply(
        setdiff(.tau2_methods, "common"), function(m) {
          extra$heterogeneity <- rep(m, nrow(extra))
          extra
        }
      )))
      common <- out$tau2_method %in% "common"
    }
  }
  # with DL and a common effect, both definitions of I-squared are the same
  same <- common | out$tau2_method %in% "DL"
  if (use_i2) out$i2_method[same] <- chosen$i2_method[1]
  # the Hartung-Knapp SE needs a Hartung-Knapp interval
  bad <- grepl("_hk$", out$prediction_method) & !grepl("^hk", out$ci_method)
  out <- unique(out[!bad, ])
  out <- out[c("tau2_method", "ci_method", "i2_method", "prediction_method",
               "heterogeneity")]
  rownames(out) <- NULL
  out
}

# Internal: the column of the calculated results that belongs to each reported number.
.meta_columns <- function(strategy, reported, weights) {
  ci <- strategy$ci_method
  i2 <- if (strategy$tau2_method %in% c("DL", "common")) "q" else strategy$i2_method
  prediction <- strategy$prediction_method
  se <- if (grepl("_hk$", prediction)) ci else "wald"
  df <- sub("_hk$", "", prediction)
  all <- list(
    estimate = "estimate",
    ci = paste0(c("lower_", "upper_"), ci),
    p = paste0("p_", ci),
    q = "q", q_p = "q_p",
    i2 = paste0("i2_", i2),
    tau2 = "tau2", tau = "tau",
    prediction = paste("prediction", c("lower", "upper"), se, df, sep = "_"),
    weights = paste0("weight_", weights)
  )
  all[reported]
}

# Internal: how a strategy is described in the output.
.meta_describe <- function(strategies) {
  tau2 <- c(common = "common effect", DL = "DL", REML = "REML", ML = "ML",
            PM = "Paule-Mandel", HE = "Hedges", HS = "Hunter-Schmidt",
            SJ = "Sidik-Jonkman")
  ci <- c(wald = "Wald CI", hk = "Hartung-Knapp CI",
          hk_trunc = "truncated Hartung-Knapp CI", t = "t-based CI")
  i2 <- c(q = "I-squared from Q", tau2 = "I-squared from tau-squared")
  prediction <- c(normal = "normal prediction interval", t_k1 = "prediction df k - 1",
                  t_k2 = "prediction df k - 2",
                  t_k1_hk = "prediction df k - 1 with Hartung-Knapp SE",
                  t_k2_hk = "prediction df k - 2 with Hartung-Knapp SE")
  same <- strategies$tau2_method %in% c("DL", "common")
  parts <- cbind(
    tau2[strategies$tau2_method],
    ifelse(is.na(strategies$heterogeneity), NA,
           paste("tau-squared by", tau2[strategies$heterogeneity])),
    ci[strategies$ci_method],
    ifelse(same, NA, i2[strategies$i2_method]),
    prediction[strategies$prediction_method]
  )
  apply(parts, 1L, function(x) paste(x[!is.na(x)], collapse = ", "))
}

# Calculation -------------------------------------------------------------------

# Internal: the variance between studies. `y` and `v` are matrices with one set of studies
# per row, and the result has one value per row.
.tau2_estimate <- function(y, v, method) {
  k <- ncol(y)
  centre <- function(w) rowSums(w * y) / rowSums(w)
  if (method == "common") {
    return(rep(0, nrow(y)))
  }
  w <- 1 / v
  spread <- rowSums((y - rowMeans(y))^2)
  q_at <- function(tau2) {
    w <- 1 / (v + tau2)
    rowSums(w * (y - centre(w))^2)
  }
  switch(
    method,
    DL = pmax(0, (q_at(0) - (k - 1)) / (rowSums(w) - rowSums(w^2) / rowSums(w))),
    HS = pmax(0, (q_at(0) - k) / rowSums(w)),
    HE = pmax(0, spread / (k - 1) - rowMeans(v)),
    SJ = {
      start <- spread / k
      ifelse(start > 0, start * q_at(start) / (k - 1), 0)
    },
    PM = {
      # Q falls as tau-squared rises, so the root can be bracketed
      low <- numeric(nrow(y))
      high <- spread + max(v)
      for (step in 1:60) {
        middle <- (low + high) / 2
        above <- q_at(middle) > k - 1
        low[above] <- middle[above]
        high[!above] <- middle[!above]
      }
      ifelse(q_at(0) <= k - 1, 0, (low + high) / 2)
    },
    .tau2_likelihood(y, v, method == "REML", pmax(0, spread / (k - 1) - rowMeans(v)))
  )
}

# Internal: ML and REML by Fisher scoring, started at the Hedges estimate as in metafor.
# Rows that do not settle are searched with a grid.
.tau2_likelihood <- function(y, v, reml, start) {
  step_from <- function(tau2, y, v) {
    w <- 1 / (v + tau2)
    s1 <- rowSums(w)
    s2 <- rowSums(w^2)
    mu <- rowSums(w * y) / s1
    score <- rowSums(w^2 * (y - mu)^2) - s1
    info <- s2
    if (reml) {
      score <- score + s2 / s1
      info <- s2 - 2 * rowSums(w^3) / s1 + (s2 / s1)^2
    }
    score / info
  }
  tau2 <- start
  open <- seq_along(tau2)
  for (step in 1:200) {
    new <- pmax(0, tau2[open] + step_from(tau2[open], y[open, , drop = FALSE],
                                          v[open, , drop = FALSE]))
    done <- abs(new - tau2[open]) <= 1e-10 + 1e-9 * new
    tau2[open] <- new
    open <- open[!done %in% TRUE]
    if (length(open) == 0L) break
  }
  for (i in open) {
    minus_ll <- function(t) {
      w <- 1 / (v[i, ] + t)
      mu <- sum(w * y[i, ]) / sum(w)
      sum(w * (y[i, ] - mu)^2) - sum(log(w)) + if (reml) log(sum(w)) else 0
    }
    top <- sum((y[i, ] - mean(y[i, ]))^2) + max(v[i, ])
    grid <- c(0, top * 10^seq(-6, 0, length.out = 60))
    at <- which.min(vapply(grid, minus_ll, numeric(1)))
    around <- grid[c(max(1, at - 1), min(length(grid), at + 1))]
    tau2[i] <- stats::optimize(minus_ll, around, tol = 1e-10)$minimum
  }
  tau2
}

# Programs stop their search for tau-squared at different points. metafor accepts
# a change of 1e-5 for ML and REML, and its Paule-Mandel root was up to 5e-4 off in
# tests. The recalculated range is widened by this much, which can only clear a value.
.tau2_slack <- c(REML = 2e-5, ML = 2e-5, PM = 6e-4)

# Internal: all results of one model, as a matrix with one row per set of studies.
# `heterogeneity` is the variance that is reported, if it is not the one in the weights.
.meta_results <- function(y, v, tau2, z, heterogeneity = tau2) {
  k <- z$k
  w <- 1 / (v + tau2)
  total <- rowSums(w)
  mu <- rowSums(w * y) / total
  se <- sqrt(1 / total)
  # the Hartung-Knapp factor
  factor <- rowSums(w * (y - mu)^2) / (k - 1)
  w0 <- 1 / v
  q <- rowSums(w0 * (y - rowSums(w0 * y) / rowSums(w0))^2)
  typical <- (k - 1) / (rowSums(w0) - rowSums(w0^2) / rowSums(w0))
  upper <- 1 - (1 - z$level) / 2
  ses <- list(wald = se, hk = se * sqrt(factor), hk_trunc = se * sqrt(pmax(1, factor)),
              t = se)
  dfs <- c(wald = Inf, hk = k - 1, hk_trunc = k - 1, t = k - 1)
  out <- list(
    estimate = mu, q = q, q_p = stats::pchisq(q, k - 1, lower.tail = FALSE),
    i2_q = 100 * pmax(0, (q - (k - 1)) / pmax(q, 1e-300)),
    i2_tau2 = 100 * tau2 / (tau2 + typical),
    tau2 = heterogeneity, tau = sqrt(heterogeneity)
  )
  for (m in names(ses)) {
    half <- stats::qt(upper, dfs[[m]]) * ses[[m]]
    out[[paste0("lower_", m)]] <- mu - half
    out[[paste0("upper_", m)]] <- mu + half
    out[[paste0("p_", m)]] <- 2 * stats::pt(-abs(mu) / pmax(ses[[m]], 1e-300), dfs[[m]])
  }
  pred_df <- c(normal = Inf, t_k1 = k - 1, t_k2 = k - 2)
  for (s in c("wald", "hk", "hk_trunc")) {
    for (m in names(pred_df)) {
      half <- if (pred_df[[m]] < 1) {
        rep(NA_real_, length(mu))
      } else {
        stats::qt(upper, pred_df[[m]]) * sqrt(tau2 + ses[[s]]^2)
      }
      out[[paste("prediction_lower", s, m, sep = "_")]] <- mu - half
      out[[paste("prediction_upper", s, m, sep = "_")]] <- mu + half
    }
  }
  for (i in z$weights) {
    out[[paste0("weight_", i)]] <- 100 * w[, i] / total
  }
  do.call(cbind, out)
}

# Internal: the range of every result over the rounding ranges of the studies.
#
# With 2k inputs the corners cannot all be tried. The ranges are narrow, so each result
# is close to linear in them: its highest value is where every input is at the end that
# raises it. That corner is found from the effect of each input alone, and then
# improved by moving inputs one at a time. Every value in the range is reached by
# possible inputs. `fn` turns matrices y and v into results. `wanted` are the
# columns to search, and `goal` the reported range of each: the slower second step is
# only for results that miss it.
.meta_search <- function(box, fn, wanted, goal) {
  k <- nrow(box$y)
  low <- c(box$y[, 1], box$v[, 1])
  high <- c(box$y[, 2], box$v[, 2])
  middle <- (low + high) / 2
  at <- function(x) {
    fn(x[, seq_len(k), drop = FALSE], x[, k + seq_len(k), drop = FALSE])
  }
  flips <- function(x) {
    # one input at a time to each end
    n <- length(x)
    up <- down <- matrix(x, n, n, byrow = TRUE)
    diag(up) <- high
    diag(down) <- low
    rbind(up, down)
  }
  first <- at(rbind(middle, flips(middle)))
  range_low <- apply(first, 2L, min)
  range_high <- apply(first, 2L, max)
  if (all(high == low)) {
    return(rbind(range_low, range_high))
  }
  n <- 2L * k
  corners <- function(values) {
    up <- values[1L + seq_len(n), wanted, drop = FALSE]
    down <- values[1L + n + seq_len(n), wanted, drop = FALSE]
    best <- matrix((up >= down) %in% TRUE, n, length(wanted))
    top <- t(ifelse(best, high, low))
    bottom <- t(ifelse(best, low, high))
    rbind(top, bottom)
  }
  widen <- function(values) {
    range_low <<- pmin(range_low, apply(values, 2L, min), na.rm = TRUE)
    range_high <<- pmax(range_high, apply(values, 2L, max), na.rm = TRUE)
  }
  points <- corners(first)
  values <- at(points)
  widen(values)
  # where the middle gives a variance of 0, no single input may change it, although
  # all of them together do: start again from the corners with the most and least Q
  for (i in c(which.max(values[, "q"]), which.min(values[, "q"]))) {
    again <- corners(at(rbind(points[i, ], flips(points[i, ]))))
    widen(at(again))
  }
  for (column in wanted) {
    side <- if (anyNA(c(range_low[[column]], range_high[[column]]))) {
      0
    } else if (range_high[[column]] < goal[[column]][1]) {
      1
    } else if (range_low[[column]] > goal[[column]][2]) {
      -1
    } else {
      0
    }
    width <- range_high[[column]] - range_low[[column]]
    gap <- max(goal[[column]][1] - range_high[[column]],
               range_low[[column]] - goal[[column]][2])
    if (side == 0 || !is.finite(gap) || gap > width) next
    j <- match(column, wanted)
    x <- points[j + if (side == 1) 0L else length(wanted), ]
    best <- side * at(matrix(x, 1L))[, column]
    for (step in 1:5) {
      tried <- flips(x)
      gain <- side * at(tried)[, column] - best
      if (!any(gain > 1e-12)) break
      together <- x
      for (i in which(gain > 1e-12)) {
        input <- (i - 1L) %% n + 1L
        together[input] <- tried[i, input]
      }
      options <- rbind(together, tried[which.max(gain), ])
      values <- at(options)
      widen(values)
      x <- options[which.max(side * values[, column]), ]
      best <- max(side * values[, column])
    }
  }
  # |effect| is lowest inside the ranges if they include an effect of 0
  if (range_low[["estimate"]] <= 0 && range_high[["estimate"]] >= 0) {
    range_high[grepl("^p_", names(range_high))] <- 1
  }
  rbind(range_low, range_high)
}

# Internal: which columns any of the strategies needs, with the reported range of each.
.meta_goals <- function(strategies, reported, z) {
  goal <- list()
  for (i in seq_len(nrow(strategies))) {
    columns <- .meta_columns(strategies[i, ], names(reported), z$weights)
    for (value in names(columns)) {
      goal[columns[[value]]] <- reported[[value]]
    }
  }
  goal
}

# Internal: for each strategy, the range of every reported number.
.meta_ranges <- function(box, strategies, reported, z) {
  model <- paste(strategies$tau2_method, strategies$heterogeneity)
  by_model <- lapply(split(seq_len(nrow(strategies)), model), function(rows) {
    first <- strategies[rows[1], ]
    pooled <- if (is.na(first$tau2_method)) "common" else first$tau2_method
    method <- if (is.na(first$heterogeneity)) pooled else first$heterogeneity
    slack <- if (method %in% names(.tau2_slack)) .tau2_slack[[method]] else 0
    fn <- function(y, v) {
      tau2 <- .tau2_estimate(y, v, method)
      results <- function(tau2) {
        .meta_results(y, v, if (pooled == "common") 0 else tau2, z, tau2)
      }
      results(tau2)
    }
    goal <- .meta_goals(strategies[rows, ], reported, z)
    range <- .meta_search(box, fn, names(goal), goal)
    if (slack > 0) range <- .meta_add_slack(range, box, method, pooled, slack, z)
    range
  })
  lapply(seq_len(nrow(strategies)), function(i) {
    columns <- .meta_columns(strategies[i, ], names(reported), z$weights)
    lapply(columns, function(x) by_model[[model[i]]][, x, drop = FALSE])
  })
}

# Internal: widen the ranges by what a slightly different tau-squared would change.
.meta_add_slack <- function(range, box, method, pooled, slack, z) {
  y <- matrix(rowMeans(box$y), 1L)
  v <- matrix(rowMeans(box$v), 1L)
  tau2 <- .tau2_estimate(y, v, method)
  results <- function(tau2) {
    .meta_results(y, v, if (pooled == "common") 0 else tau2, z, tau2)[1L, ]
  }
  here <- results(tau2)
  # a variance of 0 is an exact result of these estimators
  if (tau2 == 0) {
    return(range)
  }
  change <- pmax(abs(results(tau2 + slack) - here),
                 abs(results(max(0, tau2 - slack)) - here))
  range[1L, ] <- range[1L, ] - change
  range[2L, ] <- range[2L, ] + change
  positive <- c("q", "q_p", "i2_q", "i2_tau2", "tau2", "tau")
  range[1L, positive] <- pmax(range[1L, positive], 0)
  range
}

# Judging -----------------------------------------------------------------------

# Internal: do all numbers of one reported value lie in their ranges?
.meta_fits <- function(range, reported) {
  all(vapply(seq_along(reported), function(j) {
    x <- range[, j]
    !anyNA(x) && .at_least(x[[2L]], reported[[j]][1]) &&
      .at_least(reported[[j]][2], x[[1L]])
  }, logical(1)))
}

# Internal: add to each strategy whether it fits each value, its tier and its software.
.meta_judge <- function(strategies, ranges, reported, software, set) {
  table <- .choices_table()
  table <- table[table$quantity == "meta-analysis", ]
  status <- .meta_status(strategies)
  tier <- rep(1L, nrow(strategies))
  for (kind in setdiff(c("tau2_method", "ci_method", "i2_method", "prediction_method"),
                       set)) {
    at <- match(paste(kind, strategies[[kind]]),
                paste(sub("s$", "", table$argument), table$choice))
    tier <- pmax(tier, match(table$tier[at], .tier_names), na.rm = TRUE)
  }
  # choices that no program is known to combine
  made <- rowSums(status == "yes") > 0
  if (length(set) == 0L) tier[!made] <- 2L
  strategies$strategy <- .meta_describe(strategies)
  strategies$software <- apply(status, 1L, function(x) {
    paste(colnames(status)[x == "yes"], collapse = ", ")
  })
  strategies$default_of <- .meta_default_of(strategies)
  strategies$software_status <- if (is.null(software)) {
    NA_character_
  } else {
    apply(status[, software, drop = FALSE], 1L, function(x) {
      if ("yes" %in% x) "yes" else if ("unknown" %in% x) "unknown" else "no"
    })
  }
  tier[strategies$software_status %in% "yes"] <- 1L
  strategies$tier <- .tier_names[tier]
  fits <- vapply(names(reported), function(value) {
    vapply(ranges, function(x) .meta_fits(x[[value]], reported[[value]]), logical(1))
  }, logical(nrow(strategies)))
  fits <- matrix(fits, nrow = nrow(strategies), dimnames = list(NULL, names(reported)))
  strategies$fits_all <- rowSums(!fits) == 0
  strategies$n_fit <- as.integer(rowSums(fits))
  for (value in names(reported)) {
    strategies[[paste0("fits_", value)]] <- fits[, value]
  }
  for (value in setdiff(names(reported), "weights")) {
    range <- lapply(ranges, `[[`, value)
    ends <- if (length(reported[[value]]) == 2L) c("_lower", "_upper") else ""
    for (j in seq_along(ends)) {
      strategies[[paste0(value, ends[j], "_min")]] <- vapply(range, function(x) x[1L, j],
                                                             numeric(1))
      strategies[[paste0(value, ends[j], "_max")]] <- vapply(range, function(x) x[2L, j],
                                                             numeric(1))
    }
  }
  # the most plausible first; `.key` keeps the link to `ranges`
  strategies$.key <- seq_len(nrow(strategies))
  strategies[order(-strategies$n_fit, strategies$software_status %in% "no", tier,
                   strategies$default_of == "", strategies$.key), ]
}

# Internal: the verdict that a set of strategies which fit gives, and the best of them.
.meta_verdict <- function(fitting) {
  possible <- fitting[!fitting$software_status %in% "no", ]
  if (nrow(possible) == 0L) {
    return(list(verdict = "other software only", best = fitting))
  }
  first <- possible$tier == "standard"
  list(
    verdict = if (any(first)) "consistent" else .niche_verdict,
    best = if (any(first)) possible[first, ] else possible
  )
}

# Internal: up to three strategies in words, with the software known to make them.
.meta_list <- function(fitting) {
  by <- ifelse(fitting$software == "", "", paste0(" [", fitting$software, "]"))
  text <- unique(paste0(fitting$strategy, by))
  more <- length(text) - 3L
  paste0(paste(utils::head(text, 3L), collapse = "; "),
         if (more > 0L) paste0("; and ", more, " more"))
}

# Internal: one row per reported value.
.meta_rows <- function(strategies, ranges, reported, shown, other_tau2) {
  uniform <- strategies[strategies$fits_all, ]
  free <- c("q", "q_p")
  rows <- list()
  for (value in names(reported)) {
    fitting <- if (nrow(uniform) > 0L) {
      uniform
    } else {
      strategies[strategies[[paste0("fits_", value)]], ]
    }
    judged <- if (nrow(fitting) > 0L) .meta_verdict(fitting)
    use <- if (is.null(judged)) strategies else judged$best
    range <- lapply(ranges[use$.key], `[[`, value)
    numbers <- if (value == "weights") 1L else seq_along(reported[[value]])
    for (j in numbers) {
      label <- paste0(.meta_prefix, .meta_labels[[value]])
      if (length(numbers) == 2L) label <- paste0(label, c(", lower", ", upper")[j])
      low <- vapply(range, function(x) x[1L, j], numeric(1))
      high <- vapply(range, function(x) x[2L, j], numeric(1))
      known <- !is.na(low)
      if (value == "weights") {
        row <- .standard_row(label, NULL, c(NA, NA), NA, NA, NA) |>
          .set_consistent(!is.null(judged))
      } else {
        row <- .standard_row(
          label, shown[[value]][j], reported[[value]][[j]],
          if (any(known)) min(low[known]) else NA_real_,
          if (any(known)) max(high[known]) else NA_real_, !is.null(judged)
        )
      }
      if (!is.null(judged)) {
        # Q does not depend on the strategy
        row$verdict <- if (value %in% free) "consistent" else judged$verdict
        # with several values, the last row names the strategies
        if (!value %in% free &&
              (length(reported) == 1L || row$verdict != "consistent")) {
          row$matched_by <- .meta_list(judged$best)
        }
      } else if (other_tau2 && !value %in% free) {
        row$consistent <- NA
        row$verdict <- .not_judged
        row$matched_by <- .meta_other_estimator
        row$last_digits_off <- NA_real_
      } else {
        row <- .with_distance(row, low[known], high[known])
        # no strategy gives this value: do some give all the others?
        others <- setdiff(names(reported), value)
        rest <- strategies[strategies$n_fit == length(others), ]
        if (length(others) > 0L && nrow(rest) > 0L && !value %in% free) {
          row$matched_by <- paste0("every other value fits ",
                                   .meta_list(.meta_verdict(rest)$best))
        }
      }
      if (value %in% c("p", "q_p")) row <- .with_significance(row)
      if (value == "p" && row$consistent %in% FALSE) {
        if (any(.meta_one_tailed(ranges, reported))) {
          row$verdict <- .fits_if_one_tailed
          row$matched_by <- "if the test were one-tailed"
        }
      }
      rows[[length(rows) + 1L]] <- row
    }
  }
  dplyr::bind_rows(rows)
}

# Internal: which strategies give the reported p if it was one-tailed.
.meta_one_tailed <- function(ranges, reported) {
  vapply(ranges, function(x) .meta_fits(x[["p"]] / 2, reported[["p"]]), logical(1))
}

.meta_other_estimator <-
  "fits another value of tau-squared, so an estimator not tried here could give it"

# Internal: say so if an impossible tau-squared would be right as tau.
.meta_tau_as_tau2 <- function(rows, ranges, reported) {
  at <- which(rows$check == paste0(.meta_prefix, .meta_labels[["tau2"]]) &
                rows$consistent %in% FALSE)
  fits <- vapply(ranges, function(x) {
    .meta_fits(sqrt(pmax(x[["tau2"]], 0)), reported[["tau2"]])
  }, logical(1))
  if (length(at) == 1L && any(fits)) {
    rows$matched_by[at] <- "would fit if it were tau, not tau-squared"
  }
  rows
}

# Internal: the row that asks for one strategy that gives every value.
.meta_together <- function(strategies, ranges, reported, other_tau2) {
  row <- .standard_row(.one_set_check[7], NA_real_, c(NA_real_, NA_real_), NA_real_,
                       NA_real_, NA)
  uniform <- strategies[strategies$fits_all, ]
  if (nrow(uniform) > 0L) {
    row <- .set_consistent(row, TRUE)
    judged <- .meta_verdict(uniform)
    row$verdict <- judged$verdict
    if (!all(is.na(uniform$tau2_method))) row$matched_by <- .meta_list(judged$best)
    return(row)
  }
  if (!is.null(other_tau2)) {
    row$verdict <- .not_judged
    row$matched_by <- .meta_other_estimator
    return(row)
  }
  row <- .set_consistent(row, FALSE)
  nearest <- strategies[strategies$n_fit == max(strategies$n_fit), ][1L, ]
  missed <- names(reported)[!unlist(nearest[paste0("fits_", names(reported))])]
  if ("p" %in% names(reported)) {
    but_p <- strategies$n_fit == length(reported) - 1L & !strategies$fits_p
    halved <- strategies[but_p & .meta_one_tailed(ranges[strategies$.key], reported), ]
    if (nrow(halved) > 0L) {
      row$verdict <- .fits_if_one_tailed
      row$matched_by <- paste0("if the test were one-tailed: ",
                               .meta_list(.meta_verdict(halved)$best))
      return(row)
    }
  }
  row$matched_by <- paste0("nearest: ", .meta_list(nearest), " fits all except ",
                           paste(.meta_labels[missed], collapse = " and "))
  row
}

# Internal: is there any variance between studies, whatever the estimator, that gives
# every reported value with one CI method, one definition of I-squared and one kind of
# prediction interval? Returns the range of such values, or NULL.
.meta_other_tau2 <- function(box, chosen, reported, z) {
  chosen$tau2_method <- "REML" # stands for any random-effects model
  strategies <- .meta_strategies(chosen, names(reported))
  if (nrow(strategies) == 0L || all(is.na(strategies$tau2_method))) {
    return(NULL)
  }
  # only values that agree with a reported variance need to be tried
  limits <- c(0, 4 * (diff(range(box$y))^2 + max(box$v)))
  if (!is.null(reported[["tau2"]])) limits <- .cut(limits, reported[["tau2"]][[1L]])
  if (!is.null(reported[["tau"]])) limits <- .cut(limits, reported[["tau"]][[1L]]^2)
  if (limits[1] > limits[2]) {
    return(NULL)
  }
  smallest <- max(limits[2] * 1e-5, 1e-12)
  grid <- if (limits[2] <= 0) {
    0
  } else {
    unique(c(limits[1], exp(seq(log(max(limits[1], smallest)), log(limits[2]),
                                length.out = 60L))))
  }
  goal <- .meta_goals(strategies, reported, z)
  by_tau2 <- lapply(grid, function(tau2) {
    .meta_search(box, function(y, v) .meta_results(y, v, tau2, z, rep(tau2, nrow(y))),
                 names(goal), goal)
  })
  columns <- lapply(seq_len(nrow(strategies)), function(i) {
    .meta_columns(strategies[i, ], names(reported), z$weights)
  })
  # neighbouring points together, so that nothing between them is missed
  fits <- vapply(seq_along(grid), function(g) {
    a <- by_tau2[[g]]
    b <- by_tau2[[min(g + 1L, length(grid))]]
    range <- rbind(pmin(a[1L, ], b[1L, ]), pmax(a[2L, ], b[2L, ]))
    colnames(range) <- colnames(a)
    any(vapply(columns, function(cols) {
      all(vapply(names(cols), function(value) {
        .meta_fits(range[, cols[[value]], drop = FALSE], reported[[value]])
      }, logical(1)))
    }, logical(1)))
  }, logical(1))
  if (!any(fits)) {
    return(NULL)
  }
  c(lower = grid[min(which(fits))], upper = grid[min(max(which(fits)) + 1L, length(grid))])
}

# Internal: the part of an interval that lies in another.
.cut <- function(x, by) c(max(x[1], by[1]), min(x[2], by[2]))
