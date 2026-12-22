# Results as papers print them: no sign, mixed decimals, a t with its df.

t_test <- function(..., m1 = 8.7, m2 = 10.3) {
  recalc_independent_t(m1, m2, 2.8, 3.1, 48, 50, m_digits = 1, sd_digits = 1,
                       ...)
}
row_of <- function(res, check) res[res$check == check, ]

test_that("a d or t printed without its sign is not flagged", {
  res <- t_test(d = 0.54, d_ci_lower = 0.13, d_ci_upper = 0.94, d_digits = 2,
                t = 2.68, t_digits = 2)
  expect_true(all(res$consistent, na.rm = TRUE))
  signed <- c("t-test: d", "t-test: d CI lower", "t-test: t")
  expect_match(res$matched_by[res$check %in% signed], "^opposite sign")
  expect_gt(row_of(res, "t-test: d")$recalculated_lower, 0)
  expect_output(print(summary(res)), "with the opposite sign")

  # not needed when the sign fits, and not used when the paper gives it
  expect_no_match(t_test(d = -0.54, d_digits = 2)$matched_by[2], "opposite")
  res <- t_test(d = 0.54, d_digits = 2, t = 2.68, t_digits = 2,
                direction = "m1_minus_m2")
  expect_false(row_of(res, "t-test: d")$consistent)
  expect_false(row_of(res, "t-test: t")$consistent)
  # a value that fits neither way stays inconsistent, as M1 - M2
  res <- row_of(t_test(d = 0.90, d_digits = 2), "t-test: d")
  expect_false(res$consistent)
  expect_lt(res$recalculated_upper, 0)
})

test_that("d and its CI, and the two groups, can have different decimals", {
  res <- t_test(d = -0.5, d_digits = 1, d_ci_lower = -0.94, d_ci_upper = -0.13,
                d_ci_digits = 2)
  expect_true(all(res$consistent, na.rm = TRUE))
  # M1 = 8.7 to one decimal, M2 = 10.25 to two
  both <- recalc_independent_t_d(8.7, 10.25, 3, 3.12, 50, 50,
                                 m_digits = c(1, 2), sd_digits = c(0, 2))
  corner <- function(m1, m2, s1, s2) (m1 - m2) / sqrt((s1^2 + s2^2) / 2)
  glass <- multiverse(both)$method_intervals
  glass <- glass[glass$method == "simple_avg|none|m1_minus_m2|sd", ]
  expect_equal(glass$d_min, corner(8.65, 10.255, 2.5, 3.115))
  expect_equal(glass$d_max, corner(8.75, 10.245, 3.5, 3.125))
  expect_error(t_test(d = 1, d_digits = 0, m1 = 8.75), "decimal precision")
  expect_error(
    recalc_independent_t_p(1, 2, 1, 1, 9, 9, m_digits = 1:3, sd_digits = 1),
    "one per value"
  )
})

test_that("regression tables can mix decimals", {
  res <- audit_regression(
    n = 100, k = 2, b = c(1.2, 0.034), se = c(0.5, 0.012), t = c(2.44, 2.83),
    p = c(.016, .01), p_op = c("eq", "lt"), beta = c(.2, .25),
    r_y = c(.3, .31), r_12 = .4,
    b_digits = c(1, 3), se_digits = c(1, 3), t_digits = 2, p_digits = c(3, NA),
    beta_digits = c(1, 2), r_y_digits = 2, r_12_digits = 1, diagnostics = FALSE
  )
  t_rows <- res[res$check == "A1: t = b / SE", ]
  expect_equal(t_rows$recalculated_lower, c(1.15 / 0.55, 0.0335 / 0.0125))
  expect_true(all(t_rows$consistent))
  expect_error(
    audit_regression(n = 100, k = 2, b = 1:2, se = 1:2, b_digits = c(1, NA),
                     se_digits = 1),
    "b_digits"
  )
  expect_error(
    audit_regression(n = 100, k = 2, b = 1:2, se = 1:2, b_digits = 1:3,
                     se_digits = 1),
    "one per value"
  )
  R <- matrix(c(1, .5, .3, .5, 1, .2, .3, .2, 1), 3,
              dimnames = rep(list(c("y", "a", "b")), 2))
  res <- recalc_regression_from_cor_mat(
    y ~ a + b, R, n = 50, sd = c(b = 10, y = 1.2, a = 0.04),
    betas = c(b = .21, a = .5), cor_mat_digits = 1,
    sd_digits = c(0, 1, 2), betas_digits = c(2, 1)
  )
  beta <- res[res$check == "Std.Beta", ]
  expect_equal(beta$predictor, c("a", "b"))
  expect_equal(beta$reported_upper - beta$reported_lower, c(.1, .01))
})

test_that("an overall mean can have more decimals than the subgroups", {
  res <- recalc_total_from_subgroups(
    n = c(20, 30), m = c(1.2, 2.1), sd = c(1, 1.05), overall_n = 50,
    overall_m = 1.74, overall_sd = 1.1, m_digits = 1, sd_digits = c(0, 2),
    overall_m_digits = 2, overall_sd_digits = 1
  )
  expect_true(all(res$consistent))
  expect_equal(res$reported_upper[2], 1.745)
  expect_error(
    recalc_total_from_subgroups(n = 2:3, m = c(1, 1.5), overall_m = 1.3,
                                m_digits = 0:1),
    "overall_m_digits"
  )
  res <- recalc_missing_subgroup(n = 20, m = 1.2, overall_n = 50,
                                 overall_m = 1.74, m_digits = 1,
                                 overall_m_digits = 2)
  expect_equal(res$recalculated_lower[2], (50 * 1.735 - 20 * 1.25) / 30)
})

test_that("a reported t and df are checked against the means and SDs", {
  res <- t_test(t = -2.68, t_digits = 2, df = 96, df_digits = 0)
  expect_true(all(res$consistent[1:2]))
  expect_equal(res$check[1:2], c("t-test: t", "t-test: df"))
  # t from a Welch test, with its df rounded or cut off
  welch <- .welch_t(8.7, 10.3, 2.8, 3.1, 48, 50)$df # 95.8
  expect_true(all(vapply(c(floor(welch), round(welch)), function(df) {
    row_of(t_test(df = df, df_digits = 0), "t-test: df")$consistent
  }, logical(1))))
  expect_false(row_of(t_test(df = 90, df_digits = 0), "t-test: df")$consistent)
  expect_false(row_of(t_test(t = 1.9, t_digits = 1), "t-test: t")$consistent)
  expect_error(t_test(t = 1.9), "t_digits")
  # the range of Student's t, from the corners
  one <- recalc_independent_t_p(8.7, 10.3, 2.8, 3.1, 50, 50, m_digits = 1,
                                sd_digits = 1, t = -2.7, t_digits = 1)
  expect_equal(one$recalculated_lower[1],
               -1.7 / sqrt((2.75^2 + 3.05^2) / 50))
  # SDs that would fit as SEs
  se <- recalc_independent_t_p(8.7, 10.3, 0.40, 0.44, 48, 50, m_digits = 1,
                               sd_digits = 2, t = -2.69, t_digits = 2) |>
    suppressWarnings()
  expect_equal(se$verdict[1], "inconsistent, fits if SE")
})

test_that("a p or d computed from the rounded t is not flagged", {
  p <- 2 * pt(-1.9, 18) # the means and SDs allow t from 1.82 to 1.89 only
  M <- c(1.00, 1.83); S <- c(1.00, 1.00)
  res <- recalc_independent_t(M[1], M[2], S[1], S[2], 10, 10, m_digits = 2,
                              sd_digits = 2, t = 1.9, t_digits = 1,
                              p = round(p, 4), p_digits = 4,
                              d = round(1.9 * sqrt(.2), 3), d_digits = 3,
                              d_formulas = "pooled_df",
                              hedges_correction = "none") |>
    suppressWarnings()
  expect_true(all(res$consistent, na.rm = TRUE))
  expect_match(res$matched_by[res$check %in% c("t-test: p", "t-test: d")],
               "computed from the reported t")
  # not without the t
  res <- recalc_independent_t_p(M[1], M[2], S[1], S[2], 10, 10, m_digits = 2,
                                sd_digits = 2, p = round(p, 4), p_digits = 4) |>
    suppressWarnings()
  expect_false(res$consistent)
})

test_that("p and d must be possible together", {
  together <- "t-test: p, t and d from one set of means and SDs"
  # each is possible, but p = .012 needs a small t and d = 0.61 a large one
  res <- t_test(p = .012, p_digits = 3, d = -0.61, d_digits = 2)
  expect_true(all(res$consistent[res$check %in% c("t-test: p", "t-test: d")]))
  expect_false(row_of(res, together)$consistent)
  expect_output(print(summary(res)), "each is possible, but not all together")
  res <- t_test(p = .009, p_digits = 3, d = -0.54, d_digits = 2)
  expect_true(row_of(res, together)$consistent)
  # no row with fewer than two values, or when one is inconsistent already
  expect_false(together %in% t_test(p = .009, p_digits = 3)$check)
  expect_false(
    together %in% t_test(p = .5, p_digits = 1, d = -.54, d_digits = 2)$check
  )
  # t and p that need different means and SDs
  res <- t_test(p = .006, p_digits = 3, t = -2.5, t_digits = 1)
  expect_false(row_of(res, together)$consistent)
})

test_that("correct p, t and d are never called impossible together", {
  skip_on_cran()
  set.seed(12)
  for (i in 1:40) {
    n <- sample(8:40, 2)
    x <- rnorm(n[1], .5)
    y <- rnorm(n[2])
    test <- t.test(x, y, var.equal = i %% 2 == 0)
    d <- (mean(x) - mean(y)) /
      sqrt(((n[1] - 1) * var(x) + (n[2] - 1) * var(y)) / (sum(n) - 2))
    M <- round(c(mean(x), mean(y)), 1)
    S <- round(c(sd(x), sd(y)), 1)
    if (i %% 4 == 0) {
      # d from the means and SDs as rounded
      d <- (M[1] - M[2]) /
        sqrt(((n[1] - 1) * S[1]^2 + (n[2] - 1) * S[2]^2) / (sum(n) - 2))
    }
    res <- recalc_independent_t(
      M[1], M[2], S[1], S[2], n[1], n[2], m_digits = 1, sd_digits = 1,
      p = round(test$p.value, 3), p_digits = 3,
      t = if (i %% 3 == 0) round(unname(test$statistic), 2), t_digits = 2,
      d = round(abs(d), 2), d_digits = 2, ci_methods = "wald_z"
    ) |> suppressWarnings()
    expect_true(all(res$consistent, na.rm = TRUE), info = i)
  }
})

test_that("a p that would fit a one-tailed test says so, but stays flagged", {
  p <- recalc_independent_t_p(8.7, 10.3, 2.8, 3.1, 48, 50, m_digits = 1,
                              sd_digits = 1, p = .0044, p_digits = 4)
  expect_false(p$consistent)
  expect_equal(p$verdict, "inconsistent, fits if one-tailed")
  expect_output(print(summary(p)), "would be consistent if the test were one-tailed")
  other <- recalc_independent_t_p(8.7, 10.3, 2.8, 3.1, 48, 50, m_digits = 1,
                                  sd_digits = 1, p = .044, p_digits = 3)
  expect_equal(other$verdict, "inconsistent")
})

test_that("a reported chi-squared statistic is checked", {
  tab <- matrix(c(30, 20, 15, 35), 2, byrow = TRUE)
  stat <- function(x) {
    recalc_chisq(tab, chi2 = x, chi2_digits = 2, p = .003, p_digits = 3)[1, ]
  }
  for (yates in c(TRUE, FALSE)) {
    expect_true(
      stat(round(chisq.test(tab, correct = yates)$statistic, 2))$consistent
    )
  }
  expect_false(stat(8.5)$consistent) # between Yates and Pearson
  expect_equal(stat(8.5)$check, "chi-squared: statistic")
  expect_error(recalc_chisq(tab, chi2 = 9), "chi2_digits")
})

test_that("correlations that cannot occur together are reported", {
  k2 <- function(r1, r2, r12, digits = 1) {
    recalc_betas_from_corrs_k2(r1, r2, r12, r_y1_digits = digits,
                               r_y2_digits = digits, r_12_digits = digits)
  }
  expect_false(k2(.9, .9, -.9)$consistent[3])
  expect_true(k2(.9, .9, .9)$consistent[3])
  # impossible as printed (.8, .6 allow 0 to .96), but not before rounding
  expect_true(k2(.80, .60, -.01, 2)$consistent[3])
  expect_false(k2(.80, .60, -.03, 2)$consistent[3])
  res <- recalc_r12_from_betas_corrs(.1, .1, .5, .5, beta1_digits = 1,
                                     beta2_digits = 1, r_y1_digits = 1,
                                     r_y2_digits = 1)
  expect_equal(res$consistent, c(FALSE, FALSE))

  R <- matrix(c(1, .9, .9, .9, 1, -.9, .9, -.9, 1), 3,
              dimnames = rep(list(c("y", "a", "b")), 2))
  alpha <- function(R) {
    recalc_alpha_from_cor_sd(R, c(1, 1, 1), cor_mat_digits = 1, sd_digits = 0)
  }
  expect_warning(alpha(R), "cannot all occur in one sample")
  expect_error(
    recalc_regression_from_cor_mat(y ~ a + b, R, n = 50, cor_mat_digits = 1),
    "cannot all occur in one sample"
  )
  # singular only through rounding
  near <- cor(cbind(1:9, 1:9 + c(1, -1, 1) / 5, 9:1 + c(1, 1, -1) / 5))
  expect_no_warning(alpha(abs(round(near, 1))))
  R[2, 1] <- .2
  expect_error(alpha(R), "not symmetric")
  R <- diag(3) / 2 + .5
  diag(R) <- .5
  expect_error(alpha(R), "diagonal")
})

test_that("a reversed CI is an error, not a negative SE", {
  expect_error(recalc_se_from_ci(c(2, 0), 30, ci_digits = 0), "larger than")
  expect_error(recalc_se_from_ci(2, 30, ci_digits = 0), "two values")
})
