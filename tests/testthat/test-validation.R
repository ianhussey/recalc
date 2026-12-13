test_that("a vector where one value is expected is a clear error", {
  expect_error(
    recalc_t_from_b_se(b = c(-5.34, 2), se = 0.56, t = -9.56,
                       b_digits = 2, se_digits = 2, t_digits = 2),
    "`b` must be a single value, not 2 values"
  )
  expect_error(
    recalc_independent_t(m1 = c(1, 2), m2 = 1.5, sd1 = 1, sd2 = 1,
                         n1 = 20, n2 = 20, m_digits = 1, sd_digits = 1),
    "`m1` must be a single value"
  )
})

test_that("vector inputs that describe several items are still accepted", {
  expect_s3_class(
    recalc_total_from_subgroups(n = c(10, 20), m = c(1.5, 2.5), m_digits = 1),
    "tbl_df"
  )
  expect_s3_class(
    recalc_r2_from_betas_corrs(betas = c(0.3, 0.2), r_y = c(0.4, 0.3),
                               r2 = 0.18, betas_digits = 1, r_y_digits = 1,
                               r2_digits = 2),
    "tbl_df"
  )
})

test_that("out-of-range values are rejected with the same wording", {
  expect_error(
    recalc_p_from_t_df(t = 2, df = 10, p = 1.2, t_digits = 0, p_digits = 1),
    "`p` must be between 0 and 1"
  )
  expect_error(
    recalc_change_sd_from_r(sd_pre = 1, sd_post = 1, r = 1.5,
                            sd_pre_digits = 0, sd_post_digits = 0,
                            r_digits = 1),
    "`r` must be between -1 and 1"
  )
  expect_error(
    recalc_independent_t(m1 = 1, m2 = 2, sd1 = -1, sd2 = 1, n1 = 20, n2 = 20,
                         m_digits = 0, sd_digits = 0),
    "`sd1` must be 0 or more"
  )
  expect_error(
    recalc_f_from_r2(r2 = 0.2, n = 0, k = 2, r2_digits = 1),
    "`n` must be greater than 0"
  )
  expect_error(
    recalc_f_from_r2(r2 = 0.2, n = 100, k = 2, r2_digits = 1.5),
    "`r2_digits` must be a whole number"
  )
  expect_error(
    recalc_chisq(counts = matrix(c(1, -2, 3, 4), 2)),
    "`counts` must be whole numbers"
  )
})

test_that("mismatched item vectors name the arguments", {
  expect_error(
    recalc_total_from_subgroups(n = c(10, 20, 30), m = c(1.5, 2.5),
                                m_digits = 1),
    "`n`, `m` must have the same length"
  )
  expect_error(
    recalc_r2_from_betas_corrs(betas = c(0.3, 0.2), r_y = 0.4, r2 = 0.1,
                               betas_digits = 1, r_y_digits = 1,
                               r2_digits = 1),
    "`betas`, `r_y` must have the same length"
  )
})

test_that("fisher_seed makes simulated Fisher p-values reproducible", {
  tab <- matrix(c(12, 5, 9, 7, 11, 4), nrow = 2)
  run <- function() {
    recalc_chisq(counts = tab, p_methods = "fisher", fisher_simulate = TRUE,
                 fisher_B = 2000, fisher_seed = 42, p = 0.5, p_digits = 1)
  }
  set.seed(1)
  before <- stats::runif(1)
  set.seed(1)
  a <- run()
  after <- stats::runif(1)
  b <- run()
  expect_equal(a, b)
  expect_equal(before, after) # the caller's RNG stream is left alone
})
