test_that("diagnose_p_tails tells one- from two-tailed p", {
  t <- 1.85; df <- 200
  p1 <- stats::pt(t, df, lower.tail = FALSE)
  res <- diagnose_p_tails(t = t, df = df, p = round(p1, 3), t_digits = 2,
                          p_digits = 3)
  expect_equal(nrow(res), 2)
  expect_equal(res$consistent, c(TRUE, FALSE))

  res2 <- diagnose_p_tails(t = t, df = df, p = round(2 * p1, 3), t_digits = 2,
                           p_digits = 3)
  expect_equal(res2$consistent, c(FALSE, TRUE))
})

test_that("diagnose_beta_label spots b reported as beta", {
  r_y <- c(0.50, 0.30); r_12 <- 0.20
  betas <- c(0.44, 0.20) / 0.96
  r2 <- sum(betas * r_y)
  sd_x <- c(2.0, 0.5); sd_y <- 1.0
  b <- betas * sd_y / sd_x

  as_beta <- diagnose_beta_label(coef = round(betas, 2), r_y = r_y,
                                 sd_x = sd_x, sd_y = sd_y, r2 = round(r2, 2),
                                 coef_digits = 2, r_y_digits = 2,
                                 sd_x_digits = 1, sd_y_digits = 1,
                                 r2_digits = 2)
  expect_equal(as_beta$consistent, c(TRUE, FALSE))

  as_b <- diagnose_beta_label(coef = round(b, 2), r_y = r_y,
                              sd_x = sd_x, sd_y = sd_y, r2 = round(r2, 2),
                              coef_digits = 2, r_y_digits = 2,
                              sd_x_digits = 1, sd_y_digits = 1,
                              r2_digits = 2)
  expect_equal(as_b$consistent, c(FALSE, TRUE))
})

test_that("diagnose_r2_label spots adjusted R^2 reported as R^2", {
  r_y <- c(0.50, 0.30)
  betas <- c(0.44, 0.20) / 0.96
  r2 <- sum(betas * r_y)
  n <- 40; k <- 2
  adj <- 1 - (1 - r2) * (n - 1) / (n - k - 1)

  raw <- diagnose_r2_label(r2 = round(r2, 3), betas = round(betas, 3),
                           r_y = r_y, n = n, k = k,
                           r2_digits = 3, betas_digits = 3, r_y_digits = 2)
  expect_equal(raw$consistent, c(TRUE, FALSE))

  adjusted <- diagnose_r2_label(r2 = round(adj, 3),
                                betas = round(betas, 3), r_y = r_y,
                                n = n, k = k,
                                r2_digits = 3, betas_digits = 3,
                                r_y_digits = 2)
  expect_equal(adjusted$consistent, c(FALSE, TRUE))
})
