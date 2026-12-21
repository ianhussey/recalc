# Checks against lm() and the error paths of the regression-from-correlation
# and subgroup checks.

sim <- local({
  set.seed(20261213)
  n <- 200
  x1 <- rnorm(n)
  x2 <- 0.4 * x1 + rnorm(n)
  y <- 0.5 * x1 + 0.3 * x2 + rnorm(n)
  data.frame(y, x1, x2)
})

test_that("recalc_regression_from_cor_mat brackets lm() for betas and b", {
  R <- round(cor(sim), 3)
  sds <- round(vapply(sim, sd, numeric(1)), 3)
  fit <- lm(y ~ x1 + x2, sim)
  zfit <- lm(scale(y) ~ scale(x1) + scale(x2), sim)
  beta <- unname(coef(zfit)[-1])
  b <- unname(coef(fit)[-1])
  res <- recalc_regression_from_cor_mat(
    y ~ x1 + x2, cor_mat = R, n = 200, sd = sds,
    betas = c(x1 = round(beta[1], 3), x2 = round(beta[2], 3)),
    b = c(x1 = round(b[1], 3), x2 = round(b[2], 3)),
    cor_mat_digits = 3, sd_digits = 3, betas_digits = 3, b_digits = 3
  )
  rows_b <- res[res$check == "b", ]
  expect_true(all(rows_b$recalculated_lower <= b & b <= rows_b$recalculated_upper))
  rows_beta <- res[res$check == "Std.Beta", ]
  expect_true(all(rows_beta$consistent))
  expect_true(all(rows_b$consistent))
  expect_true(all(c("b CI lower", "b CI upper", "p") %in% res$check))
})

test_that("recalc_regression_from_cor_mat explains bad input", {
  R <- round(cor(sim), 2)
  expect_error(
    recalc_regression_from_cor_mat(y ~ x1, cor_mat = unname(R), n = 200,
                                   cor_mat_digits = 2),
    "row and column names"
  )
  expect_error(
    recalc_regression_from_cor_mat(y ~ x1 + z, cor_mat = R, n = 200,
                                   cor_mat_digits = 2),
    "Variables not in cor_mat: z"
  )
  expect_error(
    recalc_regression_from_cor_mat(y ~ x1, cor_mat = R, n = 200,
                                   sd = c(1, 1, 1), cor_mat_digits = 2,
                                   sd_digits = 2),
    "sd must be named"
  )
  expect_error(
    recalc_regression_from_cor_mat(y ~ x1, cor_mat = R, n = 200,
                                   b = c(x1 = 0.5), b_digits = 1,
                                   cor_mat_digits = 2),
    "b requires sd"
  )
  expect_error(
    recalc_regression_from_cor_mat(y ~ x1 + x2, cor_mat = R, n = 200,
                                   betas = c(x1 = 0.4), betas_digits = 1,
                                   cor_mat_digits = 2),
    "missing predictors: x2"
  )
  expect_error(
    recalc_regression_from_cor_mat("y ~ x1", cor_mat = R, n = 200,
                                   cor_mat_digits = 2),
    "must be a formula"
  )
})

test_that("triangle_to_cor_matrix rejects non-square input", {
  expect_error(triangle_to_cor_matrix(1:3), "matrix or data frame")
  expect_error(triangle_to_cor_matrix(matrix(1, 2, 3)), "square")
  tri <- matrix(c(1, NA, 0.3, 1), 2)
  expect_equal(unname(triangle_to_cor_matrix(as.data.frame(tri))[2, 1]), 0.3)
})

test_that("recalc_total_from_subgroups checks the overall SD", {
  set.seed(1)
  g1 <- rnorm(30, 5, 2)
  g2 <- rnorm(40, 6, 1.5)
  all <- c(g1, g2)
  res <- recalc_total_from_subgroups(
    n = c(30, 40), m = round(c(mean(g1), mean(g2)), 2),
    sd = round(c(sd(g1), sd(g2)), 2),
    overall_n = 70, overall_m = round(mean(all), 2),
    overall_sd = round(sd(all), 2),
    m_digits = 2, sd_digits = 2
  )
  expect_equal(nrow(res), 3)
  expect_true(all(res$consistent))
  bad <- recalc_total_from_subgroups(
    n = c(30, 40), m = round(c(mean(g1), mean(g2)), 2),
    sd = round(c(sd(g1), sd(g2)), 2),
    overall_n = 70, overall_m = round(mean(all), 2), overall_sd = 1.00,
    m_digits = 2, sd_digits = 2
  )
  expect_false(bad$consistent[3])
})

test_that("recalc_sd_concentration flags identical SDs and passes varied ones", {
  same <- recalc_sd_concentration(n = rep(40, 4), sd = rep(2.40, 4),
                                  sd_digits = 2)
  varied <- recalc_sd_concentration(n = rep(40, 4), sd = c(1, 2, 3, 4),
                                    sd_digits = 2)
  expect_lt(same$recalculated_upper, 0.05)
  expect_gt(varied$recalculated_lower, 0.95)
  expect_error(recalc_sd_concentration(n = 40, sd = 2, sd_digits = 0),
               "At least 2 subgroups")
})

test_that("recalc_missing_subgroup bounds the SD with strait::sd_bounds()", {
  skip_if_not_installed("strait")
  res <- recalc_missing_subgroup(
    n = 50, m = 4.00, sd = 0.50,
    overall_n = 100, overall_m = 4.00, overall_sd = 1.50,
    scale_min = 3, scale_max = 5, m_digits = 2, sd_digits = 2
  )
  expect_false(res$consistent[3])
  ok <- recalc_missing_subgroup(
    n = 50, m = 4.00, sd = 0.50,
    overall_n = 100, overall_m = 4.00, overall_sd = 0.70,
    scale_min = 1, scale_max = 7, m_digits = 2, sd_digits = 2
  )
  expect_true(all(ok$consistent))
  # strait's bound is sharper than Bhatia-Davis: a missing group of 3 with
  # mean 2 on [1, 7] can reach an SD of 1.73, not the Bhatia-Davis 2.74
  sharp <- recalc_missing_subgroup(
    n = 7, m = 4.00, sd = 2.00,
    overall_n = 10, overall_m = 3.40, overall_sd = 2.20,
    scale_min = 1, scale_max = 7, m_digits = 2, sd_digits = 2
  )
  bd <- sqrt(3 / 2 * (2 - 1) * (7 - 2))
  expect_lt(sharp$recalculated_upper[3], bd)
  expect_false(sharp$consistent[3])
})

test_that("the strait-based SD check asks for strait when it is missing", {
  local_mocked_bindings(.has_strait = function() FALSE)
  expect_error(
    recalc_missing_subgroup(
      n = 50, m = 4.00, sd = 0.50,
      overall_n = 100, overall_m = 4.00, overall_sd = 0.70,
      scale_min = 1, scale_max = 7, m_digits = 2, sd_digits = 2
    ),
    "needs the 'strait' package"
  )
})

test_that("recalc_f_from_betas_corrs agrees with lm()", {
  fit <- summary(lm(y ~ x1 + x2, sim))
  z <- lm(scale(y) ~ scale(x1) + scale(x2), sim)
  res <- recalc_f_from_betas_corrs(
    betas = round(unname(coef(z)[-1]), 3),
    r_y = round(unname(cor(sim)[1, 2:3]), 3),
    f = round(unname(fit$fstatistic[1]), 2), n = 200, k = 2,
    betas_digits = 3, r_y_digits = 3, f_digits = 2
  )
  expect_true(res$consistent)
})

test_that("recalc_chisq handles a zero cell and simulated Fisher p-values", {
  zero <- matrix(c(0, 12, 8, 10), 2)
  res <- recalc_chisq(counts = zero, include_or = TRUE,
                      p = round(fisher.test(zero)$p.value, 3), p_digits = 3)
  expect_true(res$consistent[1])
  big <- matrix(c(12, 5, 9, 7, 11, 4), nrow = 2)
  sim_p <- recalc_chisq(counts = big, p_methods = "fisher",
                        fisher_simulate = TRUE, fisher_B = 2000,
                        fisher_seed = 1,
                        p = round(fisher.test(big)$p.value, 2), p_digits = 2)
  expect_s3_class(sim_p, "recalc_tbl")
  expect_false(is.na(sim_p$recalculated_lower[1]))
})

test_that("the multiverse plots build for new results and old lists", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("scales")
  res <- recalc_independent_t(
    m1 = 10.3, m2 = 8.7, sd1 = 3.1, sd2 = 2.8, n1 = 50, n2 = 48,
    m_digits = 1, sd_digits = 1, p = 0.012, p_digits = 3,
    d = 0.54, d_ci_lower = 0.14, d_ci_upper = 0.95, d_digits = 2,
    direction = "both", include_se_sd_confusion = TRUE
  )
  expect_s3_class(plot_multiverse_p(res), "ggplot")
  expect_s3_class(plot_multiverse_d(res), "ggplot")
  expect_s3_class(plot_multiverse_p(multiverse(res)), "ggplot")
  expect_error(plot_multiverse_p(list(p_results = data.frame())), "p_results")
  expect_error(plot_multiverse_d(list(d_results = data.frame())), "d_results")
})

test_that("the t-test multiverse covers every direction and alternative", {
  args <- list(m1 = 10.3, m2 = 8.7, sd1 = 3.1, sd2 = 2.8, n1 = 50, n2 = 48,
               m_digits = 1, sd_digits = 1, p = 0.006, p_digits = 3,
               p_methods = "welch_t")
  less <- do.call(recalc_independent_t_p, c(args, alternative = "less"))
  greater <- do.call(recalc_independent_t_p, c(args, alternative = "greater"))
  expect_gt(less$recalculated_lower, 0.9)
  expect_lt(greater$recalculated_upper, 0.01)
  both <- do.call(recalc_independent_t_p,
                  c(args, alternative = "less", direction = "both"))
  expect_lt(both$recalculated_lower, 0.01)
  expect_gt(both$recalculated_upper, 0.9)
})

test_that("plots draw the reported value only when there is one", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("scales")
  has_vline <- function(g) {
    any(vapply(g$layers, function(l) inherits(l$geom, "GeomVline"), logical(1)))
  }
  args <- list(m1 = 10.3, m2 = 8.7, sd1 = 3.1, sd2 = 2.8, n1 = 50, n2 = 48,
               m_digits = 1, sd_digits = 1)
  with_reported <- do.call(recalc_independent_t,
                           c(args, p = 0.012, p_digits = 3, d = 0.54, d_digits = 2))
  without <- do.call(recalc_independent_t, args)
  expect_true(has_vline(plot_multiverse_p(with_reported)))
  expect_true(has_vline(plot_multiverse_d(with_reported)))
  expect_false(has_vline(plot_multiverse_p(without)))
  expect_false(has_vline(plot_multiverse_d(without)))
})
