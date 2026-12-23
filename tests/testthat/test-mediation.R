test_that("recalc_mediation_ab checks ab = a * b", {
  ok <- recalc_mediation_ab(a = 0.268, b = -0.279, ab = -0.075,
                            a_digits = 3, b_digits = 3, ab_digits = 3)
  expect_true(ok$consistent)
  bad <- recalc_mediation_ab(a = 0.268, b = -0.279, ab = -0.120,
                             a_digits = 3, b_digits = 3, ab_digits = 3)
  expect_false(bad$consistent)
})

test_that("recalc_mediation_ab requires digits", {
  expect_error(recalc_mediation_ab(a = 0.3, b = 0.4), "digits")
})

test_that("Sobel p matches the textbook formula", {
  a <- 0.40; b <- 0.35; se_a <- 0.10; se_b <- 0.12
  p_a <- 2 * stats::pnorm(-abs(a / se_a))
  p_b <- 2 * stats::pnorm(-abs(b / se_b))
  z <- a * b / sqrt(b^2 * se_a^2 + a^2 * se_b^2)
  p_sobel <- 2 * stats::pnorm(-abs(z))

  res <- recalc_mediation_p(a = a, p_a = round(p_a, 4), b = b,
                            p_b = round(p_b, 4), p = round(p_sobel, 3),
                            a_digits = 2, p_a_digits = 4, b_digits = 2,
                            p_b_digits = 4, p_digits = 3, method = "sobel")
  expect_equal(nrow(res), 1)
  expect_true(res$consistent)
  expect_true(res$recalculated_lower <= p_sobel &&
                p_sobel <= res$recalculated_upper)
})

test_that("recalc_mediation reproduces the Rutherford et al. example", {
  res <- recalc_mediation(a = 0.268, p_a = 0.038,
                          b = -0.279, p_b = 0.005,
                          ab = -0.075, p = 0.046,
                          df_t = c(32, 47),
                          a_digits = 3, p_a_digits = 3,
                          b_digits = 3, p_b_digits = 3,
                          ab_digits = 3, p_digits = 3,
                          label = "HAM-D")
  expect_s3_class(res, "tbl_df")
  expect_true(res$consistent[grepl("^M1", res$check)])
  # one reported p, one row, with the methods in the multiverse
  expect_equal(res$check, c("M1: ab = a * b", "M2: Sobel p"))
  by_method <- multiverse(res)$p_results
  expect_equal(nrow(by_method), 9)
  expect_true(all(c("method", "reference") %in% names(by_method)))
})
