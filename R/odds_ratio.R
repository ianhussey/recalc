# === Odds-ratio multiverse engine (used by recalc_chisq / recalc_oddsratio)
#
# The odds-ratio track is an OPT-IN companion to the chi-square p-value
# multiverse. It reuses the same candidate-table grid (exact counts, or the
# input-rounding reconstruction from reported proportions) built by
# `.build_chisq_grid()` and the same gap-aware per-method union machinery
# (`.method_intervals` / `.apply_union_default` in infrastructure.R).
#
# A 2x2 table has rows = groups, columns = outcome levels:
#        level1  level2
#   g1     a       b
#   g2     c       d
# and the "native" odds ratio is (a * d) / (b * c): the odds of level 1 in
# group 1 relative to group 2.
#
# Design notes (see also the roxygen on `recalc_chisq`):
#   * Score / likelihood-ratio / exact-conditional tests of OR != 1 coincide
#     exactly with the `pearson`, `likelihood_ratio` and `fisher` methods
#     already in the chi-square p track, so the only genuinely new OR p-value
#     here is the Wald test on log(OR).
#   * Continuity correction adds a constant (`or_cc`, default 0.5; set 1 for the
#     less-common +1 variant) to every cell, applied only on zero cells
#     (`or_cc_apply = "on_zero"`), always, or never. By default it is applied on
#     zero cells, and tried on other tables as a niche choice. It changes the
#     Wald estimate / CI / p; the conditional-MLE and the exact (Cornfield /
#     mid-p) CIs are computed on the raw integer table and ignore it.
#   * Orientation "both" additionally carries the reciprocal (1/OR) so that a
#     reported OR expressed against the other reference group is not mistaken
#     for a non-reproducible value.

# --- single-table primitives -------------------------------------------------

#' Finite value or NA (maps +/-Inf and NaN to NA_real_).
#' @noRd
.finite_or_na <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  ifelse(is.finite(x), x, NA_real_)
}

#' Apply the continuity-correction policy to a 2x2 table.
#'
#' Returns a list with the (possibly corrected) table and a label describing
#' what was done.
#' @noRd
.or_apply_cc <- function(tab, cc, cc_apply) {
  has_zero <- any(tab == 0)
  do_cc <- switch(
    cc_apply,
    never = FALSE,
    always = TRUE,
    on_zero = has_zero,
    stop("Unknown cc_apply: ", cc_apply)
  )
  if (do_cc && cc > 0) {
    list(tab = tab + cc, label = paste0("cc:+", cc))
  } else {
    list(tab = tab, label = "cc:none")
  }
}

#' Unconditional-MLE odds ratio = (a d) / (b c).
#' @noRd
.or_uncond <- function(tab) {
  .finite_or_na((tab[1, 1] * tab[2, 2]) / (tab[1, 2] * tab[2, 1]))
}

#' Conditional-MLE odds ratio (noncentral hypergeometric), via fisher.test.
#'
#' Always computed on the raw integer table (fisher.test requires integers).
#' @noRd
.or_cond <- function(tab) {
  est <- tryCatch(
    suppressWarnings(unname(fisher.test(tab)$estimate)),
    error = function(e) NA_real_
  )
  .finite_or_na(est)
}

#' Wald two-sided p for log(OR) != 0.
#' @noRd
.or_wald_p <- function(tab) {
  a <- tab[1, 1]
  b <- tab[1, 2]
  cc <- tab[2, 1]
  d <- tab[2, 2]
  if (any(c(a, b, cc, d) <= 0)) {
    return(NA_real_)
  }
  logor <- log((a * d) / (b * cc))
  se <- sqrt(1 / a + 1 / b + 1 / cc + 1 / d)
  if (!is.finite(se) || se == 0) {
    return(NA_real_)
  }
  2 * pnorm(-abs(logor / se))
}

#' Wald log(OR) confidence interval.
#' @noRd
.or_ci_wald <- function(tab, alpha) {
  a <- tab[1, 1]
  b <- tab[1, 2]
  cc <- tab[2, 1]
  d <- tab[2, 2]
  if (any(c(a, b, cc, d) <= 0)) {
    return(c(NA_real_, NA_real_))
  }
  logor <- log((a * d) / (b * cc))
  se <- sqrt(1 / a + 1 / b + 1 / cc + 1 / d)
  z <- qnorm(1 - alpha / 2)
  c(.finite_or_na(exp(logor - z * se)), .finite_or_na(exp(logor + z * se)))
}

#' Cornfield / exact-conditional CI, via fisher.test on the raw table.
#' @noRd
.or_ci_fisher <- function(tab, alpha) {
  ci <- tryCatch(
    suppressWarnings(
      fisher.test(tab, conf.level = 1 - alpha)$conf.int
    ),
    error = function(e) c(NA_real_, NA_real_)
  )
  c(.finite_or_na(ci[1]), .finite_or_na(ci[2]))
}

#' Fisher noncentral hypergeometric probabilities over the support of `a`.
#'
#' For a 2x2 with row totals r1, r2 and level-1 column total k, under odds
#' ratio `psi`. Returns a named numeric vector (names are the support values).
#' @noRd
.nchg_probs <- function(r1, r2, k, psi) {
  lo <- max(0L, k - r2)
  hi <- min(k, r1)
  x <- lo:hi
  if (!is.finite(psi) || psi <= 0) {
    # Degenerate: psi -> 0 puts all mass at lo, psi -> Inf at hi.
    w <- if (psi <= 0) {
      as.numeric(x == lo)
    } else {
      as.numeric(x == hi)
    }
    return(stats::setNames(w / sum(w), x))
  }
  lw <- lchoose(r1, x) + lchoose(r2, k - x) + x * log(psi)
  w <- exp(lw - max(lw))
  stats::setNames(w / sum(w), x)
}

#' Mid-p exact (equal-tailed) odds-ratio CI.
#'
#' Inverts the mid-p conditional (noncentral hypergeometric) tail functions:
#' the lower limit solves \eqn{P(X \ge a) - 0.5 P(X = a) = \alpha/2} and the
#' upper limit solves \eqn{P(X \le a) - 0.5 P(X = a) = \alpha/2}. Matches the
#' mid-p OR interval reported by StatXact / OpenEpi / epitools.
#' @noRd
.or_ci_midp <- function(tab, alpha) {
  r1 <- sum(tab[1, ])
  r2 <- sum(tab[2, ])
  k <- sum(tab[, 1])
  a <- tab[1, 1]
  lo <- max(0L, k - r2)
  hi <- min(k, r1)
  if (r1 == 0 || r2 == 0 || k == 0 || (r1 + r2 - k) == 0) {
    return(c(NA_real_, NA_real_))
  }

  midp_upper_tail <- function(psi) {
    # P(X >= a) - 0.5 P(X = a)
    pr <- .nchg_probs(r1, r2, k, psi)
    xs <- as.integer(names(pr))
    sum(pr[xs >= a]) - 0.5 * pr[xs == a]
  }
  midp_lower_tail <- function(psi) {
    # P(X <= a) - 0.5 P(X = a)
    pr <- .nchg_probs(r1, r2, k, psi)
    xs <- as.integer(names(pr))
    sum(pr[xs <= a]) - 0.5 * pr[xs == a]
  }

  target <- alpha / 2
  # Solve on the log(psi) scale over a wide bracket.
  solve_limit <- function(fn, lower_limit) {
    g <- function(lp) fn(exp(lp)) - target
    lo_lp <- -50
    hi_lp <- 50
    f_lo <- g(lo_lp)
    f_hi <- g(hi_lp)
    if (!is.finite(f_lo) || !is.finite(f_hi) || f_lo * f_hi > 0) {
      return(if (lower_limit) 0 else Inf)
    }
    exp(stats::uniroot(g, lower = lo_lp, upper = hi_lp)$root)
  }

  lower <- if (a == lo) 0 else solve_limit(midp_upper_tail, TRUE)
  upper <- if (a == hi) Inf else solve_limit(midp_lower_tail, FALSE)
  c(.finite_or_na(lower), .finite_or_na(upper))
}

#' Profile-likelihood odds-ratio CI, via confint() on a logistic glm.
#'
#' This is the default CI returned by \code{confint()} on a binomial
#' \code{glm} in R and by SAS \code{PROC LOGISTIC}'s \code{CLODDS=PL}, so it is
#' the natural CI source for any OR reported out of a logistic model.
#' A table with a zero cell is quasi-completely separated: the logistic fit
#' diverges and \code{confint()} returns \code{NA} for one limit and an
#' arbitrary value for the other. Such tables are passed to
#' \code{.or_ci_profile_lr()}, which inverts the likelihood-ratio test
#' directly and gives the finite limit and an infinite (\code{NA}) one.
#' @noRd
.or_ci_profile <- function(tab, alpha) {
  if (any(tab == 0)) {
    return(.or_ci_profile_lr(tab, alpha))
  }
  succ <- c(tab[1, 1], tab[2, 1])
  fail <- c(tab[1, 2], tab[2, 2])
  grp <- factor(c("g1", "g2"), levels = c("g1", "g2"))
  ci <- tryCatch(
    suppressWarnings(suppressMessages({
      fit <- stats::glm(
        cbind(succ, fail) ~ grp,
        family = stats::binomial()
      )
      stats::confint(fit, parm = "grpg2", level = 1 - alpha)
    })),
    error = function(e) c(NA_real_, NA_real_)
  )
  # The grpg2 coefficient is log-odds(level1 | g2) - log-odds(level1 | g1)
  # = -log(OR_native), so exp(-rev(ci)) maps it back to the native OR scale.
  c(.finite_or_na(exp(-ci[2])), .finite_or_na(exp(-ci[1])))
}

#' Profile-likelihood odds-ratio CI by direct inversion of the LR test.
#'
#' With row 2's log-odds \eqn{\beta_0} and row 1's \eqn{\beta_0 + \theta}
#' (\eqn{\theta} = log of the native OR), each limit solves
#' \eqn{2(\ell_{max} - \max_{\beta_0} \ell(\beta_0, \theta)) =
#' \chi^2_{1, 1 - \alpha}}. Used for tables with a zero cell, where the MLE of
#' \eqn{\theta} is infinite: a zero in \code{b} or \code{c} makes it
#' \eqn{+\infty} (upper limit infinite), a zero in \code{a} or \code{d}
#' \eqn{-\infty} (lower limit 0). An infinite limit is returned as \code{NA},
#' and a zero lower limit as 0, as for the other CI methods.
#' @noRd
.or_ci_profile_lr <- function(tab, alpha) {
  a <- tab[1, 1]
  b <- tab[1, 2]
  cc <- tab[2, 1]
  d <- tab[2, 2]
  n1 <- a + b
  n2 <- cc + d
  if (n1 == 0 || n2 == 0 || a + cc == 0 || b + d == 0) {
    return(c(NA_real_, NA_real_))
  }
  log1pexp <- function(x) ifelse(x > 0, x + log1p(exp(-x)), log1p(exp(x)))
  # binomial log-likelihood at the observed proportion, with 0 log 0 = 0
  ll_sat <- function(x, n) {
    if (x == 0 || x == n) 0 else x * log(x / n) + (n - x) * log(1 - x / n)
  }
  ll_max <- ll_sat(a, n1) + ll_sat(cc, n2)
  ll_profile <- function(theta) {
    ll <- function(b0) {
      a * (b0 + theta) - n1 * log1pexp(b0 + theta) + cc * b0 - n2 * log1pexp(b0)
    }
    stats::optimize(
      ll,
      c(-abs(theta) - 40, abs(theta) + 40),
      maximum = TRUE
    )$objective
  }
  q <- stats::qchisq(1 - alpha, df = 1)
  g <- function(theta) 2 * (ll_max - ll_profile(theta)) - q

  # theta is searched on [-50, 50] (ORs from e^-50 to e^50). The deviance is
  # below q at the MLE and above it far from it, so there is one root on each
  # side of a finite MLE, and one root in all on the finite side of an
  # infinite MLE. A finite MLE only arises when this is called directly (e.g.
  # to check it against confint()), since .or_ci_profile() sends only tables
  # with a zero cell here.
  theta_hat <- if (b == 0 || cc == 0) {
    Inf
  } else if (a == 0 || d == 0) {
    -Inf
  } else {
    log((a * d) / (b * cc))
  }
  root <- function(from, to) {
    f_from <- g(from)
    f_to <- g(to)
    if (!is.finite(f_from) || !is.finite(f_to) || f_from * f_to > 0) {
      return(NA_real_)
    }
    exp(stats::uniroot(g, c(from, to), tol = 1e-10)$root)
  }
  lower <- if (theta_hat == -Inf) 0 else root(-50, min(theta_hat, 50))
  upper <- if (theta_hat == Inf) NA_real_ else root(max(theta_hat, -50), 50)
  c(.finite_or_na(lower), .finite_or_na(upper))
}


#' Baptista-Pike exact odds-ratio CI.
#'
#' Inverts Fisher's two-sided exact test itself, with the p-value summed over
#' tables no more likely than the observed one, instead of two one-sided tests.
#' The limits are the smallest and largest odds ratios that test does not
#' reject. It is the CI that GraphPad Prism recommends.
#' @noRd
.or_ci_baptista_pike <- function(tab, alpha) {
  r1 <- sum(tab[1, ])
  r2 <- sum(tab[2, ])
  k <- sum(tab[, 1])
  a <- tab[1, 1]
  lo <- max(0, k - r2)
  hi <- min(k, r1)
  if (r1 == 0 || r2 == 0 || k == 0 || (r1 + r2 - k) == 0) {
    return(c(NA_real_, NA_real_))
  }
  x <- lo:hi
  base <- lchoose(r1, x) + lchoose(r2, k - x)
  probs <- function(log_or) {
    lw <- base + x * log_or
    w <- exp(lw - max(lw))
    w / sum(w)
  }
  p_at <- function(log_or) {
    w <- probs(log_or)
    sum(w[w <= w[x == a] * (1 + 1e-7)])
  }
  # p jumps as tables enter or leave the sum, so step in from outside the
  # equal-tailed limits and then bisect the first step that is not rejected.
  # fisher.test() is too coarse for this: its lower limit is 0 if the odds ratio
  # is below about .001.
  solve_for <- function(f) stats::uniroot(f, c(-100, 100), tol = 1e-8)$root
  outer <- c(
    if (a == lo) -Inf else solve_for(function(l) sum(probs(l)[x >= a]) - alpha / 2),
    if (a == hi) Inf else solve_for(function(l) sum(probs(l)[x <= a]) - alpha / 2)
  )
  limit <- function(from, to) {
    steps <- seq(from, to, length.out = 400L)
    kept <- which(vapply(steps, p_at, numeric(1)) > alpha)[1]
    if (is.na(kept)) return(NA_real_)
    if (kept == 1L) return(exp(from))
    out <- steps[kept - 1L]
    inside <- steps[kept]
    for (i in seq_len(40L)) {
      mid <- (out + inside) / 2
      if (p_at(mid) > alpha) inside <- mid else out <- mid
    }
    exp(inside)
  }
  # the MLE is never rejected, and is finite unless a is at an end
  mle <- if (a == lo || a == hi) NULL else solve_for(function(l) sum(x * probs(l)) - a)
  margin <- 0.5
  lower <- if (a == lo) {
    0
  } else {
    limit(outer[1] - margin, if (is.null(mle)) outer[1] + 20 else mle)
  }
  upper <- if (a == hi) {
    NA_real_
  } else {
    limit(outer[2] + margin, if (is.null(mle)) outer[2] - 20 else mle)
  }
  c(.finite_or_na(lower), .finite_or_na(upper))
}

# Rows for the chi-squared p results: the Wald test of log(OR) on each table.
.or_wald_p_results <- function(grid, or_cc, or_cc_apply, method = "wald_logor") {
  p <- vapply(grid$tables, function(tab) {
    .or_wald_p(.or_apply_cc(tab, or_cc, or_cc_apply)$tab)
  }, numeric(1))
  out <- data.frame(
    source = "counts",
    method = method,
    input_adj_counts = grid$labels,
    statistic = NA_real_,
    df = NA_real_,
    p_unrounded = p,
    stringsAsFactors = FALSE
  )
  out[!is.na(out$p_unrounded), , drop = FALSE]
}

# --- multiverse assembly ------------------------------------------------------

#' Build the odds-ratio multiverse results frame over the candidate-table grid.
#'
#' One row per (table, estimator, CI method, orientation, cc policy). Carries
#' the OR point estimate for that estimator, the CI bounds for that CI method,
#' and the Wald log(OR) p for the table; orientation "reciprocal" holds 1/OR
#' with swapped-and-inverted CI bounds (the Wald p is symmetric).
#' @noRd
.multiverse_or_results <- function(
  grid,
  or_estimators,
  or_ci_methods,
  or_orientation,
  or_alpha,
  or_cc,
  or_cc_apply,
  or_cc_too = FALSE
) {
  orientations <- if (identical(or_orientation, "both")) {
    c("as_is", "reciprocal")
  } else {
    "as_is"
  }

  rows <- vector("list", 0L)

  add_rows <- function(tab, tab_cc, cc_label, lbl, estimators, ci_methods) {
    est_vals <- list(
      uncond_mle = .or_uncond(tab_cc),
      cond_mle = if ("cond_mle" %in% estimators) .or_cond(tab)
    )
    ci_of <- list(
      wald_logor = function() .or_ci_wald(tab_cc, or_alpha),
      cornfield_exact = function() .or_ci_fisher(tab, or_alpha),
      midp_exact = function() .or_ci_midp(tab, or_alpha),
      profile_likelihood = function() .or_ci_profile(tab, or_alpha),
      baptista_pike = function() .or_ci_baptista_pike(tab, or_alpha)
    )
    ci_vals <- lapply(ci_of[ci_methods], function(f) f())
    p_wald <- .or_wald_p(tab_cc)

    for (estimator in estimators) {
      for (ci_method in ci_methods) {
        for (orient in orientations) {
          or_v <- est_vals[[estimator]]
          ci_v <- ci_vals[[ci_method]]
          if (identical(orient, "reciprocal")) {
            or_v <- .finite_or_na(1 / or_v)
            ci_v <- .finite_or_na(1 / rev(ci_v))
          }
          rows[[length(rows) + 1L]] <<- data.frame(
            source = "odds_ratio",
            estimator = estimator,
            ci_method = ci_method,
            orientation = orient,
            cc_label = cc_label,
            input_adj_counts = lbl,
            or_unrounded = or_v,
            ci_lower_unrounded = ci_v[1],
            ci_upper_unrounded = ci_v[2],
            p_unrounded = p_wald,
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }

  for (ti in seq_along(grid$tables)) {
    tab <- grid$tables[[ti]]
    cc_res <- .or_apply_cc(tab, or_cc, or_cc_apply)
    add_rows(tab, cc_res$tab, cc_res$label, grid$labels[ti], or_estimators,
             or_ci_methods)
    # the correction changes only the cross-product odds ratio and its Wald CI
    if (or_cc_too && !any(tab == 0) && "uncond_mle" %in% or_estimators &&
          "wald_logor" %in% or_ci_methods) {
      add_rows(tab, tab + or_cc, "always", grid$labels[ti], "uncond_mle",
               "wald_logor")
    }
  }

  if (length(rows) == 0L) {
    return(data.frame(
      source = character(),
      estimator = character(),
      ci_method = character(),
      orientation = character(),
      cc_label = character(),
      input_adj_counts = character(),
      or_unrounded = numeric(),
      ci_lower_unrounded = numeric(),
      ci_upper_unrounded = numeric(),
      p_unrounded = numeric(),
      stringsAsFactors = FALSE
    ))
  }

  out <- do.call(rbind, rows)
  out[order(out$or_unrounded), , drop = FALSE]
}


.or_choices <- c("estimator", "orientation", "cc_label")
.or_ci_choices <- c("ci_method", "orientation", "cc_label")

# --- reproduced summary -------------------------------------------------------

#' One-row reproduced summary for the odds-ratio track (hull decisions).
#'
#' The gap-aware union decision for the OR point estimate is applied on top of
#' this by `.apply_union_default`. The reported CI is judged per method by
#' `.ci_consistency()` in `.run_or_track()`.
#' @noRd
.reproduced_or_summary <- function(
  or_results,
  or_num,
  or_digits,
  rounding
) {
  fin <- function(x) x[is.finite(x)]

  est <- if (
    !is.null(or_results) &&
      nrow(or_results) > 0 &&
      "or_unrounded" %in% names(or_results)
  ) {
    fin(or_results$or_unrounded)
  } else {
    numeric(0)
  }

  min_or <- if (length(est)) min(est) else NA_real_
  max_or <- if (length(est)) max(est) else NA_real_

  out <- tibble::tibble(
    odds_ratio = or_num,
    min_or = min_or,
    max_or = max_or,
    min_or_rounded = .round_for_report(min_or, or_digits, rounding),
    max_or_rounded = .round_for_report(max_or, or_digits, rounding, "upper")
  )

  out$or_inbounds <- if (is.na(or_num)) {
    NA
  } else {
    dplyr::between(or_num, out$min_or_rounded, out$max_or_rounded)
  }
  out
}


#' Run the full odds-ratio track and return the pieces that `recalc_chisq`
#' folds into its result list.
#'
#' Returns a list with `reproduced` (one row, OR-prefixed columns incl. the
#' gap-aware union decision and the OR-Wald p union), `or_results` (long),
#' `or_method_intervals` (per-method OR-estimate intervals), and
#' `or_ci_method_intervals` (per-method range and verdict of each CI bound).
#' @noRd
.run_or_track <- function(
  grid,
  odds_ratio,
  or_ci_lower,
  or_ci_upper,
  or_digits,
  or_ci_digits,
  or_estimators,
  or_ci_methods,
  or_orientation,
  or_alpha,
  or_cc,
  or_cc_apply,
  or_cc_too,
  p_num,
  p_operator,
  p_digits,
  rounding
) {
  or_results <- .multiverse_or_results(
    grid,
    or_estimators,
    or_ci_methods,
    or_orientation,
    or_alpha,
    or_cc,
    or_cc_apply,
    or_cc_too
  )

  or_num <- if (!is.null(odds_ratio)) as.numeric(odds_ratio) else NA_real_
  or_ci_lower_num <- if (!is.null(or_ci_lower)) {
    as.numeric(or_ci_lower)
  } else {
    NA_real_
  }
  or_ci_upper_num <- if (!is.null(or_ci_upper)) {
    as.numeric(or_ci_upper)
  } else {
    NA_real_
  }

  reproduced <- .reproduced_or_summary(
    or_results,
    or_num,
    or_digits,
    rounding
  )
  # A CI "method" is a CI method, an orientation and a continuity-correction
  # policy; the estimator does not move the CI.
  ci_out <- .ci_consistency(
    or_results,
    .or_ci_choices,
    or_ci_lower_num,
    or_ci_upper_num,
    or_ci_digits,
    rounding
  )
  names(ci_out$summary) <- sub("ci_", "or_ci_", names(ci_out$summary))
  reproduced <- dplyr::bind_cols(
    reproduced,
    tibble::tibble(or_ci_lower = or_ci_lower_num, or_ci_upper = or_ci_upper_num),
    ci_out$summary
  )

  # Gap-aware union for the OR point estimate. A "method" is a combination of
  # estimator, orientation, and continuity-correction policy; the CI-only
  # choices do not move the estimate.
  est_intervals <- .method_intervals(
    or_results,
    "or_unrounded",
    .or_choices,
    or_digits,
    rounding
  )
  applied <- .apply_union_default(
    reproduced,
    est_intervals,
    or_num,
    "equals",
    or_digits,
    inbounds_col = "or_inbounds",
    value_prefix = "or"
  )
  reproduced <- applied$reproduced

  # `.apply_union_default` adds un-prefixed union descriptors; prefix them so
  # they do not collide with the chi-square p track's identically-named columns
  # when the two reproduced rows are column-bound.
  union_cols <- c(
    "n_method_intervals",
    "covered_width",
    "hull_width",
    "covered_fraction"
  )
  for (nm in intersect(union_cols, names(reproduced))) {
    names(reproduced)[names(reproduced) == nm] <- paste0("or_", nm)
  }

  # Gap-aware union for the OR-specific (Wald log-OR) p-value, kept as its own
  # decision so the chi-square association p stays untouched.
  p_intervals <- .method_intervals(
    or_results,
    "p_unrounded",
    c("orientation", "cc_label"),
    p_digits,
    rounding
  )
  p_union <- .union_summary(p_intervals, p_num, p_operator, p_digits)
  reproduced$or_p <- p_num
  reproduced$or_p_inbounds <- p_union$inbounds_union
  reproduced$or_p_covered_fraction <- p_union$covered_fraction

  list(
    reproduced = reproduced,
    or_results = or_results,
    or_method_intervals = applied$method_intervals,
    or_ci_method_intervals = ci_out$method_intervals
  )
}
