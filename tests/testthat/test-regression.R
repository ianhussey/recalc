# Checks are tested on values generated from known population quantities:
# exact values rounded as a paper would report them must be consistent, and
# values clearly off must not be.

test_that("model-level identities accept correctly rounded values", {
  n <- 150; k <- 3; r2 <- 0.2537
  f <- (r2 / k) / ((1 - r2) / (n - k - 1))
  adj <- 1 - (1 - r2) * (n - 1) / (n - k - 1)

  expect_true(recalc_f_from_r2(r2 = round(r2, 2), n = n, k = k,
                               f = round(f, 2), r2_digits = 2, f_digits = 2)$consistent)
  expect_true(recalc_r2_from_f(f = round(f, 2), n = n, k = k,
                               r2 = round(r2, 2), f_digits = 2, r2_digits = 2)$consistent)
  expect_true(recalc_adj_r2(r2 = round(r2, 2), n = n, k = k,
                            adj_r2 = round(adj, 2), r2_digits = 2,
                            adj_r2_digits = 2)$consistent)

  p <- stats::pf(f, k, n - k - 1, lower.tail = FALSE)
  expect_true(recalc_p_from_f(f = round(f, 2), df1 = k, df2 = n - k - 1,
                              p = round(p, 3), f_digits = 2, p_digits = 3)$consistent)
  expect_true(recalc_p_from_r2(r2 = round(r2, 2), n = n, k = k,
                               r2_digits = 2, p = 0.001, p_op = "lt")$consistent)
})

test_that("model-level identities flag wrong values", {
  expect_false(recalc_f_from_r2(r2 = 0.25, n = 150, k = 3, f = 20,
                                r2_digits = 2, f_digits = 0)$consistent)
  expect_false(recalc_adj_r2(r2 = 0.25, n = 150, k = 3,
                             adj_r2 = 0.30, r2_digits = 2, adj_r2_digits = 2)$consistent)
  expect_false(recalc_p_from_f(f = 2.10, df1 = 3, df2 = 146,
                               p = 0.01, f_digits = 2, p_digits = 2)$consistent)
})

test_that("sample sizes are exact by default", {
  exact <- recalc_f_from_r2(r2 = 0.25, n = 150, k = 3, r2_digits = 2)
  rounded <- recalc_f_from_r2(r2 = 0.25, n = 150, k = 3, r2_digits = 2,
                              n_digits = 0)
  width <- function(x) x$recalculated_upper - x$recalculated_lower
  expect_lt(width(exact), width(rounded))
})

test_that("R^2 from betas and correlations and from blocks", {
  r_y <- c(0.50, 0.30); r_12 <- 0.20
  betas <- c(r_y[1] - r_y[2] * r_12, r_y[2] - r_y[1] * r_12) / (1 - r_12^2)
  r2 <- sum(betas * r_y)
  expect_true(recalc_r2_from_betas_corrs(betas = round(betas, 2), r_y = r_y,
                                         r2 = round(r2, 2), betas_digits = 2,
                                         r_y_digits = 2, r2_digits = 2)$consistent)
  expect_false(recalc_r2_from_betas_corrs(betas = round(betas, 2), r_y = r_y,
                                          r2 = 0.40, betas_digits = 2,
                                          r_y_digits = 2, r2_digits = 2)$consistent)

  expect_true(recalc_r2_from_blocks(delta_r2 = c(0.18, 0.23),
                                    r2 = 0.41, delta_r2_digits = 2,
                                    r2_digits = 2)$consistent)
  expect_false(recalc_r2_from_blocks(delta_r2 = c(0.18, 0.23),
                                     r2 = 0.45, delta_r2_digits = 2,
                                     r2_digits = 2)$consistent)

  expect_true(recalc_r2_floor_from_correlations(r_y = r_y,
                                                r2 = round(r2, 2),
                                                r_y_digits = 2, r2_digits = 2)$consistent)
  expect_false(recalc_r2_floor_from_correlations(r_y = c(0.70, 0.10),
                                                 r2 = 0.30, r_y_digits = 2,
                                                 r2_digits = 2)$consistent)
})

test_that("single-coefficient identities", {
  b <- 0.4231; se <- 0.1517; df <- 96
  t <- b / se
  p <- 2 * stats::pt(abs(t), df, lower.tail = FALSE)
  ci <- b + c(-1, 1) * stats::qt(0.975, df) * se

  expect_true(recalc_t_from_b_se(b = round(b, 2), se = round(se, 2),
                                 t = round(t, 2), b_digits = 2, se_digits = 2,
                                 t_digits = 2)$consistent)
  expect_false(recalc_t_from_b_se(b = 0.42, se = 0.15, t = 3.50,
                                  b_digits = 2, se_digits = 2, t_digits = 2)$consistent)

  expect_true(recalc_p_from_t_df(t = round(t, 2), df = df,
                                 p = round(p, 3), t_digits = 2, p_digits = 3)$consistent)
  expect_false(recalc_p_from_t_df(t = 2.79, df = 96, p = 0.050,
                                  t_digits = 2, p_digits = 3)$consistent)

  res_ci <- recalc_ci_from_b_se(b = round(b, 2), se = round(se, 2), df = df,
                                ci = round(ci, 2), b_digits = 2,
                                se_digits = 2, ci_digits = 2)
  expect_equal(nrow(res_ci), 2)
  expect_true(all(res_ci$consistent))

  se_back <- recalc_se_from_ci(ci = round(ci, 2), df = df, ci_digits = 2)
  expect_true(se_back$recalculated_lower <= se &&
                se <= se_back$recalculated_upper)
})

test_that("standardised coefficient, t bound and semipartial R^2", {
  b <- 2.10; sd_x <- 1.50; sd_y <- 6.00
  beta <- b * sd_x / sd_y
  expect_true(recalc_beta_from_b(b = b, sd_x = sd_x, sd_y = sd_y,
                                 beta = round(beta, 2), b_digits = 2,
                                 sd_x_digits = 2, sd_y_digits = 2,
                                 beta_digits = 2)$consistent)
  expect_false(recalc_beta_from_b(b = b, sd_x = sd_x, sd_y = sd_y,
                                  beta = 0.70, b_digits = 2,
                                  sd_x_digits = 2, sd_y_digits = 2,
                                  beta_digits = 2)$consistent)

  # sr^2 = t^2 (1 - R^2) / df
  t <- 3.50; r2 <- 0.40; df <- 200
  sr2 <- t^2 * (1 - r2) / df
  expect_true(recalc_semipartial_r2_from_t(t = t, r2 = r2, df = df,
                                           sr2 = round(sr2, 3), t_digits = 2,
                                           r2_digits = 2, sr2_digits = 3)$consistent)
  expect_false(recalc_semipartial_r2_from_t(t = t, r2 = r2, df = df,
                                            sr2 = 0.10, t_digits = 2,
                                            r2_digits = 2, sr2_digits = 2)$consistent)

  # |t| can never exceed |beta| sqrt((N - k - 1) / (1 - R^2))
  expect_false(recalc_t_bound_from_beta(beta = 0.10, r2 = 0.20, n = 100, k = 2,
                                        t = 5.00, beta_digits = 2,
                                        r2_digits = 2, t_digits = 2)$consistent)
  expect_true(recalc_t_bound_from_beta(beta = 0.30, r2 = 0.20, n = 200, k = 3,
                                       t = 4.20, beta_digits = 2,
                                       r2_digits = 2, t_digits = 2)$consistent)
})

test_that("cross-equation checks for two predictors", {
  r_y1 <- 0.50; r_y2 <- 0.30; r_12 <- 0.20
  b1 <- (r_y1 - r_y2 * r_12) / (1 - r_12^2)
  b2 <- (r_y2 - r_y1 * r_12) / (1 - r_12^2)

  res <- recalc_betas_from_corrs_k2(r_y1 = r_y1, r_y2 = r_y2, r_12 = r_12,
                                    betas = round(c(b1, b2), 2),
                                    r_y1_digits = 2, r_y2_digits = 2,
                                    r_12_digits = 2, betas_digits = 2)
  expect_true(all(res$consistent))
  res_bad <- recalc_betas_from_corrs_k2(r_y1 = r_y1, r_y2 = r_y2, r_12 = r_12,
                                        betas = c(0.30, 0.30),
                                        r_y1_digits = 2, r_y2_digits = 2,
                                        r_12_digits = 2, betas_digits = 2)
  expect_false(all(res_bad$consistent))

  r12_back <- recalc_r12_from_betas_corrs(beta1 = round(b1, 2),
                                          beta2 = round(b2, 2),
                                          r_y1 = r_y1, r_y2 = r_y2,
                                          beta1_digits = 2, beta2_digits = 2,
                                          r_y1_digits = 2, r_y2_digits = 2)
  expect_true(any(r12_back$recalculated_lower <= r_12 &
                    r_12 <= r12_back$recalculated_upper))

  # Delta F for a hierarchical step
  n <- 300; k_full <- 3; delta_k <- 1; r2_full <- 0.30; r2_red <- 0.25
  df <- ((r2_full - r2_red) / delta_k) / ((1 - r2_full) / (n - k_full - 1))
  expect_true(recalc_delta_f(r2_full = r2_full, r2_reduced = r2_red,
                             delta_k = delta_k, n = n, k_full = k_full,
                             delta_f = round(df, 2), r2_full_digits = 2,
                             r2_reduced_digits = 2,
                             delta_f_digits = 2)$consistent)
  expect_false(recalc_delta_f(r2_full = r2_full, r2_reduced = r2_red,
                              delta_k = delta_k, n = n, k_full = k_full,
                              delta_f = 40, r2_full_digits = 2,
                              r2_reduced_digits = 2,
                              delta_f_digits = 0)$consistent)
})

test_that("regression from a correlation matrix recovers known betas", {
  nm <- c("y", "x1", "x2")
  R <- matrix(c(1, 0.5, 0.3,
                0.5, 1, 0.2,
                0.3, 0.2, 1), 3, dimnames = list(nm, nm))
  res <- recalc_regression_from_cor_mat(formula = y ~ x1 + x2, cor_mat = R,
                                        n = 200, cor_mat_digits = 2)
  beta_rows <- res[res$check == "Std.Beta", ]
  true_betas <- c(x1 = 0.44 / 0.96, x2 = 0.20 / 0.96)
  expect_true(all(beta_rows$recalculated_lower <= true_betas[beta_rows$predictor]))
  expect_true(all(beta_rows$recalculated_upper >= true_betas[beta_rows$predictor]))

  res_rep <- recalc_regression_from_cor_mat(
    formula = y ~ x1 + x2, cor_mat = R, n = 200, cor_mat_digits = 2,
    betas = c(x1 = 0.46, x2 = 0.60), betas_digits = 2
  )
  rep_rows <- res_rep[res_rep$check == "Std.Beta", ]
  expect_equal(unname(rep_rows$consistent), c(TRUE, FALSE))
})

test_that("triangle_to_cor_matrix makes a symmetric matrix", {
  lower <- matrix(NA, 3, 3)
  lower[lower.tri(lower, diag = TRUE)] <- c(1, 0.5, 0.3, 1, 0.2, 1)
  full <- triangle_to_cor_matrix(lower)
  expect_true(isSymmetric(unname(full)))
  expect_equal(full[1, 2], 0.5)
  expect_equal(full[2, 3], 0.2)
})

test_that("audit_regression runs every applicable check", {
  a <- audit_regression(
    n = 1923, k = 2, r2 = 0.41,
    beta = c(-0.39, 0.47), r_y = c(-0.53, 0.61),
    sd_y = 1.4, sd_x = c(1.2, 0.5),
    r2_digits = 2, beta_digits = 2, r_y_digits = 2,
    sd_y_digits = 1, sd_x_digits = 1
  )
  expect_s3_class(a, "tbl_df")
  expect_true(all(c("check", "consistent", "predictor") %in% names(a)))
  expect_true(any(grepl("^B4", a$check)))
  report <- summarise_audit(a, quiet = TRUE)
  expect_type(report, "character")
  expect_silent(summarise_audit(a, quiet = TRUE))
})

test_that("a missing t or z gives an NA row, not an error", {
  expect_true(is.na(recalc_p_from_t_df(t = NA_real_, df = 48, t_digits = 2,
                                       p = 0.5, p_digits = 2)$consistent))
  expect_true(is.na(recalc_semipartial_r2_from_t(
    t = NA_real_, df = 48, r2 = 0.3, t_digits = 2, r2_digits = 1
  )$recalculated_upper))
  expect_true(is.na(recalc_p_from_z(z = NA_real_, z_digits = 2,
                                    p = 0.5, p_digits = 2)$consistent))
})

test_that("the R^2 floor is 0 when every correlation was rounded to 0", {
  res <- recalc_r2_floor_from_correlations(r_y = c(0, 0), r2 = 0,
                                           r_y_digits = 1, r2_digits = 3)
  expect_equal(res$recalculated_lower, 0)
  expect_true(res$consistent)
  # one correlation clearly above 0 still sets the floor
  expect_false(recalc_r2_floor_from_correlations(
    r_y = c(0, 0.3), r2 = 0.01, r_y_digits = 1, r2_digits = 2
  )$consistent)
})

test_that("the |t| bound is 0 when beta was rounded to 0", {
  res <- recalc_t_bound_from_beta(beta = 0, r2 = 0.5, n = 60, k = 2,
                                  beta_digits = 1, r2_digits = 1)
  expect_equal(res$recalculated_lower, 0)
})

test_that("the R^2 floor is quick with many correlations, and exact", {
  expect_lt(system.time(res <- recalc_r2_floor_from_correlations(
    r_y = rep(0, 20), r_y_digits = 2
  ))[["elapsed"]], 1)
  expect_equal(c(res$recalculated_lower, res$recalculated_upper),
               c(0, 0.005^2))
  res <- recalc_r2_floor_from_correlations(r_y = c(-0.30, 0.10, 0), r2 = 0.09,
                                           r_y_digits = 2, r2_digits = 2)
  expect_equal(c(res$recalculated_lower, res$recalculated_upper),
               c(0.295^2, 0.305^2))
  expect_true(res$consistent)
})

test_that("the R^2 floor takes decimals per correlation, missing values, truncation", {
  floor_of <- function(...) {
    recalc_r2_floor_from_correlations(..., r2_digits = 2)
  }
  res <- floor_of(r_y = c(0.5, 0.31), r2 = 0.25, r_y_digits = c(1, 2))
  expect_equal(c(res$recalculated_lower, res$recalculated_upper),
               c(0.45^2, 0.55^2))
  expect_true(is.na(floor_of(r_y = c(0.3, NA), r2 = 0.25, r_y_digits = 2)$consistent))
  expect_error(floor_of(r_y = numeric(0), r2 = 0.25, r_y_digits = 2), "At least 1")
  # .6249 and .3905, both cut off
  res <- recalc_r2_floor_from_correlations(r_y = 0.62, r2 = 0.3, r_y_digits = 2,
                                           r2_digits = 1)
  expect_equal(res$verdict, "consistent but niche choices")
})

test_that("the R^2 floor has the limits that every corner gives", {
  set.seed(8)
  for (i in 1:40) {
    d <- sample(1:3, 4, TRUE)
    r <- round(runif(4, -0.6, 0.6) * sample(0:1, 4, TRUE), d)
    mode <- sample(c("up_or_down", "trunc"), 1)
    ends <- Map(function(x, digits) {
      int <- interval_from_digits(x, digits, rounding = mode)
      if (int[1] < 0 && int[2] > 0) c(int, 0) else int
    }, r, d)
    all <- apply(expand.grid(unname(ends))^2, 1, max)
    res <- recalc_r2_floor_from_correlations(r_y = r, r_y_digits = d, rounding = mode)
    expect_equal(c(res$recalculated_lower, res$recalculated_upper), range(all))
  }
})
