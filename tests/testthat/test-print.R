res <- recalc_independent_t(
  m1 = 10.30, m2 = 8.71, sd1 = 3.12, sd2 = 2.80, n1 = 50, n2 = 48,
  m_digits = 2, sd_digits = 2,
  d = 0.53, d_ci_lower = 0.20, d_ci_upper = 0.85, d_digits = 2
)

test_that("results are recalc tibbles that keep their class through dplyr", {
  expect_s3_class(res, c("recalc_tbl", "tbl_df"))
  expect_s3_class(dplyr::filter(res, !is.na(consistent)), "recalc_tbl")
  expect_s3_class(
    recalc_regression_from_cor_mat(
      y ~ x1,
      cor_mat = matrix(c(1, .5, .5, 1), 2,
                       dimnames = list(c("y", "x1"), c("y", "x1"))),
      n = 100, cor_mat_digits = 2
    ),
    "recalc_tbl"
  )
})

test_that("the printed header gives the verdict", {
  expect_output(print(res), "1 of 4 reported values consistent, 3 inconsistent")
  ok <- recalc_t_from_b_se(b = 0.42, se = 0.15, t = 2.8, b_digits = 2,
                           se_digits = 2, t_digits = 1)
  expect_output(print(ok), "1 of 1 reported value consistent")
  none <- recalc_t_from_b_se(b = 0.42, se = 0.15, b_digits = 2, se_digits = 2)
  expect_output(print(none), "no reported value to check")
})

test_that("summary() lists only the inconsistent rows", {
  s <- summary(res)
  expect_s3_class(s, "summary_recalc_tbl")
  expect_equal(unname(s$counts[c("checked", "consistent", "inconsistent")]),
               c(4, 1, 3))
  expect_equal(nrow(s$inconsistent_rows), 3)
  expect_output(print(s), "t-test: d CI lower: reported 0.2")
  expect_output(print(s), "not reproducible by any single combination")
})

test_that("results that need a qualification are counted and listed", {
  tab <- matrix(c(3, 9, 8, 4), 2, byrow = TRUE) # N - 1 chi-squared p = .04494
  niche <- recalc_chisq(tab, p = 0.045, p_digits = 3)
  expect_output(
    print(niche),
    "1 of 1 reported value consistent \\(1 only with a niche choice\\)"
  )
  s <- summary(niche)
  expect_equal(nrow(s$inconsistent_rows), 0)
  expect_equal(nrow(s$qualified_rows), 1)
  expect_output(print(s), "consistent but niche choices: N - 1")
})
