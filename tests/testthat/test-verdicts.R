# Verdicts at thresholds, natural limits and turning points. Each of these gave
# the wrong verdict before 0.8.10.

# SD that gives Student's t-test (5 vs 4, n = 20 per group) this p-value
sd_for_p <- function(p) 1 / (stats::qt(1 - p / 2, 38) * sqrt(2 / 20))

p_check <- function(true_p, ...) {
  s <- round(sd_for_p(true_p), 6)
  # whole-number means at 6 digits warn about implied trailing zeros
  suppressWarnings(recalc_independent_t_p(
    m1 = 5, m2 = 4, sd1 = s, sd2 = s, n1 = 20, n2 = 20,
    m_digits = 6, sd_digits = 6, p_methods = "student_t", ...
  ))
}

test_that("t-test: an inequality is judged on the unrounded p", {
  for (digits in list(NULL, 2, 3)) {
    expect_false(p_check(.0503, p = .05, p_op = "lt", p_digits = digits)$consistent)
    expect_false(p_check(.0503, p = .05, p_op = "le", p_digits = digits)$consistent)
    expect_true(p_check(.0497, p = .05, p_op = "lt", p_digits = digits)$consistent)
    expect_false(p_check(.0497, p = .05, p_op = "gt", p_digits = digits)$consistent)
    expect_false(p_check(.0497, p = .05, p_op = "ge", p_digits = digits)$consistent)
    expect_true(p_check(.0503, p = .05, p_op = "gt", p_digits = digits)$consistent)
  }
  # the hull decision follows the same rule
  res <- multiverse(p_check(.0503, p = .05, p_op = "lt"))$reproduced
  expect_false(res$p_inbounds_hull)
  # an exact report is still compared at its reported precision
  expect_true(p_check(.0503, p = .05, p_digits = 2)$consistent)
})

test_that("chi-squared and odds ratio: an inequality is judged on the unrounded p", {
  tab <- matrix(c(15, 5, 8, 12), nrow = 2, byrow = TRUE) # Yates p = .05497
  yates <- function(...) {
    recalc_chisq(tab, p = .05, p_digits = 2, p_methods = "yates", ...)$consistent
  }
  expect_false(yates(p_op = "lt"))
  expect_true(yates(p_op = "gt"))
  wald <- multiverse(recalc_oddsratio(tab))$or_results$p_unrounded[1]
  above <- floor(wald * 1000) / 1000
  res <- recalc_oddsratio(tab, p = above, p_digits = 3, p_op = "lt",
                          p_methods = "wald_logor")
  expect_false(res$consistent[res$check == "chi-squared: p"])
})

or_joint <- "odds ratio: CI (both bounds from one combination)"

test_that("odds ratio: one combination must reproduce both CI bounds", {
  tab <- matrix(c(30, 20, 15, 35), nrow = 2, byrow = TRUE)
  check <- function(lo, hi, ...) {
    res <- recalc_oddsratio(tab, or_ci_lower = lo, or_ci_upper = hi,
                            or_digits = 2, ...)
    stats::setNames(res$consistent, res$check)
  }
  # between the CI and its reciprocal, so once inside the hull
  bad <- check(.7, 5)
  expect_false(bad[["odds ratio: CI lower"]])
  expect_false(bad[["odds ratio: CI upper"]])
  expect_false(bad[[or_joint]])

  # each method's own CI passes, in either orientation
  mv <- multiverse(recalc_oddsratio(tab))$or_results
  for (i in seq_len(nrow(mv))) {
    expect_true(check(round(mv$ci_lower_unrounded[i], 2),
                      round(mv$ci_upper_unrounded[i], 2))[[or_joint]])
  }

  # each bound is right, but the lower one belongs to the reciprocal
  as_is <- mv[mv$orientation == "as_is" & mv$ci_method == "wald_logor", ][1, ]
  recip <- mv[mv$orientation == "reciprocal" & mv$ci_method == "wald_logor", ][1, ]
  mixed <- check(round(recip$ci_lower_unrounded, 2),
                 round(as_is$ci_upper_unrounded, 2))
  expect_true(mixed[["odds ratio: CI lower"]])
  expect_true(mixed[["odds ratio: CI upper"]])
  expect_false(mixed[[or_joint]])

  # no joint row unless both bounds are reported
  one <- recalc_oddsratio(tab, or_ci_lower = 1.5, or_digits = 1)
  expect_false(or_joint %in% one$check)
  expect_identical(multiverse(one)$reproduced$or_ci_inbounds, NA)
})

test_that("odds ratio: a method without a finite bound cannot reproduce one", {
  tab <- matrix(c(10, 0, 5, 5), nrow = 2, byrow = TRUE)
  exact <- recalc_oddsratio(tab, or_ci_lower = 1.2, or_ci_upper = 50,
                            or_digits = 1, or_ci_methods = "cornfield_exact",
                            or_orientation = "as_is")
  mv <- multiverse(exact)
  expect_true(is.na(mv$or_results$ci_upper_unrounded[1]))
  expect_identical(mv$reproduced$or_ci_upper_inbounds, NA)
  # the lower bound can still be judged
  expect_false(is.na(mv$reproduced$or_ci_lower_inbounds))
  # with a method that has a finite bound, the others count as not matching
  all_methods <- recalc_oddsratio(tab, or_ci_lower = 1.2, or_ci_upper = 7,
                                  or_digits = 1)
  expect_false(all_methods$consistent[all_methods$check == or_joint])
})

test_that("SAS mid-p removes half the probability of every tied table", {
  # balanced margins: the mirror image is exactly as likely as the observed table
  tab <- matrix(c(7, 3, 3, 7), nrow = 2, byrow = TRUE)
  probs <- stats::dhyper(0:10, 10, 10, 10)
  p_obs <- probs[8]
  expect_equal(
    .fisher_midp_sas(tab),
    sum(probs[probs < p_obs * (1 - 1e-7)]) + 0.5 * 2 * p_obs
  )
  # without ties it is the exact p minus half the observed table's probability
  tab <- matrix(c(8, 2, 5, 12), nrow = 2, byrow = TRUE)
  expect_equal(
    .fisher_midp_sas(tab),
    stats::fisher.test(tab)$p.value - 0.5 * stats::dhyper(8, 10, 17, 13)
  )
})

test_that("a two-sided p reaches 1 when t could be 0", {
  res <- recalc_p_from_t_df(t = 0, df = 30, p = 1, t_digits = 2, p_digits = 3)
  expect_true(res$consistent)
  expect_equal(res$recalculated_upper, 1)
  expect_true(recalc_p_from_t_df(t = 0, df = 30, p = .98, t_digits = 1,
                                 p_digits = 2)$consistent)
  # still flags a p that no t in the interval gives
  expect_false(recalc_p_from_t_df(t = 0, df = 30, p = .90, t_digits = 1,
                                  p_digits = 2)$consistent)
})

test_that("t-test: p reaches 1 when the difference could equal mu", {
  args <- list(m1 = 5.1, m2 = 5.0, sd1 = 1.1, sd2 = 1.1, n1 = 200, n2 = 200,
               m_digits = 1, sd_digits = 1, p = 1, p_digits = 2)
  # the difference is between 0 and 0.2, so only its edge gives p = 1
  expect_true(do.call(recalc_independent_t_p, args)$consistent)
  args$mu <- .13
  res <- do.call(recalc_independent_t_p, args)
  expect_equal(res$recalculated_upper, 1)
  expect_true(res$consistent)
  args$mu <- .3
  expect_false(do.call(recalc_independent_t_p, args)$consistent)
  # a one-sided p has no such peak
  args$mu <- .13
  args$alternative <- "less"
  expect_lt(do.call(recalc_independent_t_p, args)$recalculated_upper, 1)
})

test_that("SDs and SEs that round to 0 do not go negative", {
  res <- recalc_t_from_b_se(b = .02, se = 0, t = 6.67,
                            b_digits = 2, se_digits = 2, t_digits = 2)
  expect_true(res$consistent)
  expect_equal(res$recalculated_lower, 3)
  expect_false(recalc_t_from_b_se(b = .02, se = 0, t = 1.5, b_digits = 2,
                                  se_digits = 2, t_digits = 2)$consistent)
  # identical means and subgroup SDs of about .01, reported as 0.0
  res <- recalc_total_from_subgroups(
    n = c(20, 20), m = c(4, 4), sd = c(0, 0), overall_sd = 0,
    m_digits = 2, sd_digits = 1
  )
  expect_equal(res$recalculated_lower[3], 0)
  # one SD that rounds to 0 is still used in a t-test
  p <- 2 * stats::pt(-.5 / sqrt((.01^2 + 1.1^2) / 20), 38)
  expect_true(recalc_independent_t_p(5.5, 5, 0, 1.1, 20, 20, m_digits = 1,
                                     sd_digits = 1, p = round(p, 3),
                                     p_digits = 3)$consistent)
})

test_that("R^2 that rounds to 1 or 0 stays inside [0, 1]", {
  # R^2 = .998 with N = 50, k = 2
  f <- round((.998 / 2) / (.002 / 47))
  expect_true(recalc_f_from_r2(r2 = 1, n = 50, k = 2, f = f,
                               r2_digits = 2, f_digits = 0)$consistent)
  expect_false(recalc_f_from_r2(r2 = 1, n = 50, k = 2, f = 100,
                                r2_digits = 2, f_digits = 0)$consistent)
  expect_true(recalc_delta_f(r2_full = 1, r2_reduced = .5, delta_k = 1, n = 50,
                             k_full = 2, delta_f = round(.498 / (.002 / 47)),
                             r2_full_digits = 2, r2_reduced_digits = 2,
                             delta_f_digits = 0)$consistent)
  expect_equal(recalc_r2_from_f(f = 0, n = 50, k = 2,
                                f_digits = 1)$recalculated_lower, 0)
  # correlations of 0.0 allow an R^2 of 0
  expect_true(recalc_r2_floor_from_correlations(r_y = 0, r2 = 0, r_y_digits = 1,
                                                r2_digits = 3)$consistent)
})

test_that("a beta that could be 0 leaves r_12 unbounded", {
  res <- recalc_r12_from_betas_corrs(beta1 = .3, beta2 = 0, r_y1 = .30,
                                     r_y2 = .15, beta1_digits = 2,
                                     beta2_digits = 2, r_y1_digits = 2,
                                     r_y2_digits = 2)
  expect_equal(res$recalculated_lower[1], -Inf)
  expect_equal(res$recalculated_upper[1], Inf)
  expect_true(all(is.finite(unlist(res[2, 5:6]))))
})

test_that("regression from correlations: p reaches 1 when beta could be 0", {
  R <- matrix(c(1, .15, .3, .15, 1, .5, .3, .5, 1), 3,
              dimnames = rep(list(c("y", "a", "b")), 2))
  res <- recalc_regression_from_cor_mat(y ~ a + b, cor_mat = R, n = 100,
                                        cor_mat_digits = 2)
  p_rows <- res[res$check == "p", ]
  expect_equal(p_rows$recalculated_upper[1], 1)
  expect_lt(p_rows$recalculated_upper[2], 1)
})

test_that("mu is the null value of m1 - m2 in both directions", {
  p_for <- function(direction, alternative = "two.sided") {
    recalc_independent_t_p(
      10, 8, 3, 3, 30, 30, m_digits = 8, sd_digits = 8, mu = 1,
      direction = direction, alternative = alternative,
      p_methods = "student_t"
    )$recalculated_lower |> suppressWarnings()
  }
  t <- (2 - 1) / (3 * sqrt(2 / 30))
  expect_equal(p_for("m1_minus_m2"), 2 * stats::pt(-t, 58), tolerance = 1e-6)
  expect_equal(p_for("m2_minus_m1"), 2 * stats::pt(-t, 58), tolerance = 1e-6)
  # reversing the direction swaps the one-sided alternatives
  expect_equal(p_for("m1_minus_m2", "greater"), stats::pt(-t, 58), tolerance = 1e-6)
  expect_equal(p_for("m2_minus_m1", "less"), stats::pt(-t, 58), tolerance = 1e-6)
})

test_that("alpha can peak between the ends of the SD intervals", {
  # true SDs .0716, .108, .0957, all reported as 0.1
  s <- c(.0716, .108, .0957)
  R <- matrix(c(1, .5, .6, .5, 1, .55, .6, .55, 1), 3)
  true <- 1.5 * (1 - sum(s^2) / sum(R * (s %o% s)))
  check <- function(alpha) {
    recalc_alpha_from_cor_sd(R, sd = round(s, 1), alpha = alpha,
                             cor_mat_digits = 2, sd_digits = 1,
                             alpha_digits = 3)
  }
  expect_true(check(round(true, 3))$consistent)
  # the highest alpha has equal SDs and the highest correlations
  r_max <- mean(c(.505, .605, .555))
  expect_equal(check(NULL)$recalculated_upper, 3 * r_max / (1 + 2 * r_max),
               tolerance = 1e-3)
  expect_false(check(.90)$consistent)
})

test_that("a turning point inside the box is found before flagging", {
  # largest value .25 at a = .5; the corners give 0 and .09
  recomp <- .propagate(function(a) a * (1 - a), list(a = c(0, .9)))
  expect_equal(recomp[["upper"]], .09)
  expect_true(recalc_result("x", .24, c(.235, .245), recomp)$consistent)
  expect_false(recalc_result("x", .27, c(.265, .275), recomp)$consistent)
  # propagate_intervals() itself returns the plain corner range
  expect_null(attributes(propagate_intervals(sum, list(a = c(0, 1))))$box)
})

test_that("two SDs that round to 0 leave d and t unbounded", {
  check <- function(...) {
    recalc_independent_t(3.4, 3.1, 0, 0, 20, 30, m_digits = 1, sd_digits = 1,
                         ...) |> suppressWarnings()
  }
  res <- check(d = 60, d_ci_lower = 48, d_ci_upper = 72, p = 0, p_digits = 3,
               d_digits = 0)
  expect_true(all(res$consistent))
  expect_equal(res$recalculated_upper[res$check == "t-test: d"], Inf)
  # wrong direction, or smaller than the largest SDs allow
  expect_false(
    check(d = -60, d_digits = 0, direction = "m1_minus_m2")$consistent[2]
  )
  expect_false(
    check(d = 1, d_digits = 0, rounding = "up_or_down")$consistent[2]
  )
})
