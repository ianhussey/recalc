# The rules in vignettes/articles/decision-rules.Rmd

glass <- function(...) {
  recalc_independent_t_d(
    m1 = 10.3, m2 = 8.7, sd1 = 4.1, sd2 = 2.8, n1 = 50, n2 = 48,
    m_digits = 1, sd_digits = 1, d = 0.57, d_digits = 2, ...
  )[1, ]
}
coefficient <- function(...) {
  recalc_t_from_b_se(b = 1, se = 0.32, t = 3.05,
                     b_digits = 2, se_digits = 2, t_digits = 2, ...)
}

test_that("truncation is a second-tier form of rounding", {
  res <- coefficient()
  expect_true(res$consistent)
  expect_equal(res$verdict, "niche choice only")
  expect_equal(res$matched_by, "truncated, not rounded")
  # ordinary rounding is preferred when it fits
  res <- recalc_t_from_b_se(b = 1, se = 0.32, t = 3.12,
                            b_digits = 2, se_digits = 2, t_digits = 2)
  expect_equal(res$verdict, "consistent")
})

test_that("a form of rounding that the user sets is first tier, pass or fail", {
  expect_equal(coefficient(rounding = "trunc")$verdict, "consistent")
  expect_equal(coefficient(rounding = "up_or_down")$verdict, "inconsistent")
})

test_that("a method that the user sets is first tier, pass or fail", {
  expect_equal(glass()$verdict, "niche choice only")
  expect_equal(glass(d_formulas = "glass_sd2")$verdict, "consistent")
  expect_equal(glass(d_formulas = "pooled_df")$verdict, "inconsistent")
  # setting one argument leaves the others as they were
  expect_equal(glass(ci_methods = "wald_t")$verdict, "niche choice only")
  counts <- c(20, 10, 12, 22)
  p <- stats::fisher.test(matrix(counts, 2, byrow = TRUE))$p.value
  check <- function(...) {
    recalc_chisq(counts = counts, n_rows = 2, n_cols = 2, p = round(p, 3),
                 p_digits = 3, ...)[1, ]
  }
  expect_true(check(p_methods = "fisher")$consistent)
  expect_equal(check(p_methods = "fisher")$verdict, "consistent")
})

test_that("niche choices can be combined, and are still niche choices", {
  # Glass's delta is 1.6 / 2.751 = .5816, cut off to .581
  check <- function(...) {
    recalc_independent_t_d(
      m1 = 10.3021, m2 = 8.7021, sd1 = 4.1023, sd2 = 2.7511, n1 = 50, n2 = 48,
      m_digits = 4, sd_digits = 4, d = 0.581, d_digits = 3, ...
    )[1, ]
  }
  res <- check()
  expect_true(res$consistent)
  expect_equal(res$verdict, "niche choice only")
  expect_match(res$matched_by, "^truncated, not rounded.*Glass")
  expect_false(check(rounding = "up_or_down")$consistent)
})

test_that("SDs read as SEs and one-tailed tests never clear a value", {
  # SEs of .44 and .40 in place of SDs of 3.1 and 2.8
  res <- recalc_independent_t_d(
    m1 = 10.3, m2 = 8.7, sd1 = .44, sd2 = .40, n1 = 50, n2 = 48,
    m_digits = 1, sd_digits = 2, d = 0.54, d_digits = 2
  )[1, ]
  expect_false(res$consistent)
  expect_equal(res$verdict, "inconsistent, fits if SE")
})

test_that("truncated rows keep their other notes", {
  res <- recalc_independent_t_d(
    m1 = 10.302, m2 = 8.702, sd1 = 2.751, sd2 = 2.751, n1 = 50, n2 = 48,
    m_digits = 3, sd_digits = 3, d = -0.581, d_digits = 3
  )
  expect_true(res$consistent[1])
  expect_match(res$matched_by[1], "opposite sign")
  expect_equal(summary(res)$counts[["opposite_sign"]], 1)
})

test_that("last_digits_off counts steps in the last printed digit", {
  off <- function(...) {
    recalc_t_from_b_se(b = 1, se = 0.32, b_digits = 2, se_digits = 2,
                       rounding = "up_or_down", ...)$last_digits_off
  }
  # t can be 3.0615 to 3.1905
  expect_equal(off(t = 3.05, t_digits = 2), 1)
  expect_equal(off(t = 3.04, t_digits = 2), 2)
  expect_equal(off(t = 3.22, t_digits = 2), 3)
  expect_equal(off(t = 2.8, t_digits = 1), 3)
  expect_equal(off(t = 3.1, t_digits = 1), NA_real_)
  # an inequality has no last digit
  res <- recalc_p_from_t_df(t = 1.2, df = 40, p = .05, p_op = "lt",
                            t_digits = 1, p_digits = 2)
  expect_false(res$consistent)
  expect_equal(res$last_digits_off, NA_real_)
})

test_that("last_digits_off is known for a value between two methods", {
  # Student's p is .029 to .030 and Welch's .056 to .057
  args <- list(m1 = 10.31, m2 = 8.02, sd1 = 5.03, sd2 = 2.04, n1 = 20, n2 = 60,
               m_digits = 2, sd_digits = 2, p_digits = 3,
               rounding = "up_or_down")
  range <- do.call(recalc_independent_t_p, args)
  middle <- round(mean(c(range$recalculated_lower, range$recalculated_upper)), 3)
  res <- do.call(recalc_independent_t_p, c(args, p = middle))
  expect_false(res$consistent)
  expect_gt(res$last_digits_off, 0)
  expect_output(print(summary(res)), "in the last digit")
})

test_that("the limits of a CI can have different decimals", {
  # odds ratio to three significant figures: 15.0 [4.64, 48.5]
  args <- list(counts = c(40, 4, 20, 30), n_rows = 2, n_cols = 2,
               odds_ratio = 15.0, or_ci_lower = 4.64, or_ci_upper = 48.5,
               or_digits = 1)
  res <- do.call(recalc_oddsratio, c(args, list(or_ci_digits = c(2, 1))))
  expect_true(all(res$consistent, na.rm = TRUE))
  res <- do.call(recalc_chisq, c(args, list(or_ci_digits = c(2, 1))))
  expect_true(all(res$consistent, na.rm = TRUE))
  res <- recalc_ci_from_b_se(-0.373, 0.424, 682, ci = c(-1.20, 0.459),
                             b_digits = 3, se_digits = 3, ci_digits = c(2, 3))
  expect_true(all(res$consistent))
  res <- recalc_se_from_ci(ci = c(-1.20, 0.459), df = 682,
                           ci_digits = c(2, 3))
  expect_lt(res$recalculated_lower, .424)
  expect_gt(res$recalculated_upper, .420)
  audit <- function(...) {
    audit_regression(n = 684, k = 1, b = -0.373, se = 0.424, ci_lower = -1.20,
                     ci_upper = 0.459, b_digits = 3, se_digits = 3,
                     ci_digits = 2, ...)
  }
  res <- audit(ci_upper_digits = 3)
  expect_true(all(res$consistent[grepl("CI", res$check)]))
  d <- function(ci) {
    recalc_independent_t_d(10.3, 8.7, 3.1, 2.8, 50, 48, m_digits = 1,
                           sd_digits = 1, d = .54, d_digits = 2,
                           d_ci_lower = ci[1], d_ci_upper = ci[2],
                           d_ci_digits = c(1, 3))
  }
  expect_true(all(d(c(.1, .943))$consistent, na.rm = TRUE))
  expect_error(
    recalc_ci_from_b_se(1, 1, 10, ci = c(0, 1), b_digits = 0, se_digits = 0,
                        ci_digits = c(1, 1, 1)),
    "ci_digits"
  )
})

test_that("numbers rounded to tens have negative digits", {
  # b = 1525.2, SE = 310.4, t = 4.914
  check <- function(b_digits) {
    recalc_t_from_b_se(b = 1530, se = 310, t = 4.91, b_digits = b_digits,
                       se_digits = 0, t_digits = 2, rounding = "up_or_down")
  }
  expect_true(check(-1)$consistent)
  expect_false(check(0)$consistent)
  # still an error where it cannot be meant
  expect_error(
    recalc_p_from_t_df(t = 2, df = 20, p = .05, t_digits = 1, p_digits = -1),
    "0 or more"
  )
  # more digits than stated
  expect_error(check(-2), "decimal places")
  res <- recalc_independent_t(
    m1 = 1530, m2 = 1210, sd1 = 410, sd2 = 390, n1 = 40, n2 = 40,
    m_digits = -1, sd_digits = -1, t = 3.58, t_digits = 2
  )
  expect_true(res$consistent[1])
})

test_that("precise means do not make the joint check fail", {
  joint <- function(res) {
    res$consistent[res$check == "t-test: p, t and d from one set of means and SDs"]
  }
  # printed by R for correct Welch tests
  res <- recalc_independent_t(
    .135069, .157850, .13, .15, 29, 153, m_digits = 6, sd_digits = 2,
    t = -.86453, t_digits = 5, p = .3918, p_digits = 4, d = -.16, d_digits = 2,
    rounding = "up_or_down"
  )
  expect_true(joint(res))
  # 5 decimals of p and t leave almost no choice of SDs
  res <- recalc_independent_t(
    0.3175371, 0.6836417, 0.3, 0.2, 9, 9, m_digits = 7, sd_digits = 1,
    p = .0059, p_digits = 4, t = -3.28165, t_digits = 5, d = -2.11,
    d_digits = 2, rounding = "up_or_down"
  )
  expect_true(joint(res))
})

test_that("a missing subgroup of nobody has no mean", {
  res <- recalc_missing_subgroup(
    n = c(10, 22), m = c(4.5, 4.8), overall_n = 32, overall_m = 4.7,
    m_digits = 1
  )
  expect_false(res$consistent[1])
  expect_true(all(is.na(res$recalculated_upper[2])))
})
