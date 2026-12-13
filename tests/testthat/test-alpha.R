test_that("alpha from a correlation matrix and SDs", {
  R <- matrix(c(1.00, 0.50, 0.40,
                0.50, 1.00, 0.60,
                0.40, 0.60, 1.00), 3, 3)
  sds <- c(1.20, 1.10, 0.90)
  S <- diag(sds) %*% R %*% diag(sds)
  k <- 3
  alpha <- k / (k - 1) * (1 - sum(diag(S)) / sum(S))

  ok <- recalc_alpha_from_cor_sd(cor_mat = R, sd_vector = sds,
                                 alpha = round(alpha, 2),
                                 cor_mat_digits = 2, sd_vector_digits = 2,
                                 alpha_digits = 2)
  expect_true(ok$consistent)
  expect_true(ok$recalculated_lower <= alpha && alpha <= ok$recalculated_upper)

  bad <- recalc_alpha_from_cor_sd(cor_mat = R, sd_vector = sds, alpha = 0.90,
                                  cor_mat_digits = 2, sd_vector_digits = 2,
                                  alpha_digits = 2)
  expect_false(bad$consistent)
})
