standard_cols <- c(
  "check", "reported", "reported_lower", "reported_upper",
  "recalculated_lower", "recalculated_upper", "consistent"
)

t_args <- list(
  m1 = 10.3, m2 = 8.7, sd1 = 3.1, sd2 = 2.8, n1 = 50, n2 = 48,
  m_digits = 1, sd_digits = 1
)
counts <- matrix(c(30, 20, 15, 35), nrow = 2, byrow = TRUE)

test_that("every check returns the standard columns first", {
  results <- list(
    do.call(recalc_independent_t, c(t_args, p = 0.012, p_digits = 3)),
    recalc_chisq(counts = counts, p = 0.002, p_digits = 3),
    recalc_oddsratio(counts = counts, odds_ratio = 3.5, or_digits = 1),
    recalc_t_from_b_se(b = 0.42, se = 0.15, b_digits = 2, se_digits = 2),
    recalc_mediation_ab(a = 0.3, b = 0.4, a_digits = 1, b_digits = 1),
    recalc_alpha_from_cor_sd(cor_mat = diag(2), sd = c(1, 1),
                             cor_mat_digits = 2, sd_digits = 1),
    recalc_total_from_subgroups(n = c(10, 20), m = c(1.5, 2.5), m_digits = 1),
    recalc_prepost_r(sd_pre = 1.2, sd_post = 1.3, sd_change = 0.8,
                     sd_pre_digits = 1, sd_post_digits = 1,
                     sd_change_digits = 1)
  )
  for (res in results) {
    expect_s3_class(res, "tbl_df")
    expect_identical(names(res)[seq_along(standard_cols)], standard_cols)
  }
})

test_that("multiverse checks attach their multiverse", {
  res <- do.call(recalc_independent_t, c(t_args, p = 0.012, p_digits = 3))
  mv <- multiverse(res)
  expect_true(all(c("reproduced", "p_results", "d_results") %in% names(mv)))
  expect_equal(res$consistent[res$check == "t-test: p"],
               mv$reproduced$p_inbounds)
  expect_error(multiverse(tibble::tibble(x = 1)), "no multiverse")
})

test_that("an inequality p needs no digits", {
  expect_silent(
    res <- do.call(recalc_independent_t_p, c(t_args, p = 0.05, p_op = "lt"))
  )
  expect_true(res$consistent)
  expect_true(recalc_p_from_t_df(t = 3.10, df = 40, t_digits = 2,
                                 p = 0.01, p_op = "lt")$consistent)
})

test_that("digits are required for every supplied value", {
  expect_error(recalc_f_from_r2(r2 = 0.25, n = 100, k = 2), "r2_digits")
  expect_error(
    recalc_f_from_r2(r2 = 0.25, n = 100, k = 2, r2_digits = 2, f = 10),
    "f_digits"
  )
  expect_error(
    recalc_oddsratio(counts = counts, odds_ratio = 3.5),
    "or_digits"
  )
})

test_that("unknown arguments are still errors", {
  expect_error(
    recalc_p_from_t_df(t = 2, df = 10, t_digits = 0, bogus = 1),
    "Unused argument"
  )
})

test_that("0.6 argument names still work, with a warning", {
  new <- do.call(recalc_independent_t_p, c(t_args, p = 0.05, p_op = "lt"))
  expect_warning(
    old <- do.call(recalc_independent_t_p,
                   c(t_args, p = 0.05, p_operator = "less_than")),
    "p_operator"
  )
  expect_equal(old, new, ignore_attr = TRUE)

  new <- do.call(recalc_independent_t_d, c(t_args, conf_level = 0.90))
  expect_warning(old <- do.call(recalc_independent_t_d, c(t_args, alpha = 0.10)),
                 "alpha")
  expect_equal(old, new, ignore_attr = TRUE)

  new <- recalc_p_from_t_df(t = 2.1, df = 40, t_digits = 1,
                            alternative = "one.sided")
  expect_warning(
    old <- recalc_p_from_t_df(t = 2.1, df = 40, t_digits = 1,
                              two_tailed = FALSE),
    "two_tailed"
  )
  expect_equal(old, new)

  new <- recalc_ci_from_b_se(b = 1, se = 0.5, df = 30, b_digits = 1,
                             se_digits = 1, conf_level = 0.9)
  expect_warning(
    old <- recalc_ci_from_b_se(b = 1, se = 0.5, df = 30, b_digits = 1,
                               se_digits = 1, level = 0.9),
    "level"
  )
  expect_equal(old, new)

  expect_warning(
    old <- recalc_chisq(counts = counts, or_alpha = 0.10, include_or = TRUE),
    "or_alpha"
  )
  expect_equal(old,
               recalc_chisq(counts = counts, conf_level = 0.90,
                            include_or = TRUE),
               ignore_attr = TRUE)
})

test_that("0.6 function names still work, with a warning", {
  expect_warning(old <- recalc_chisq_p(counts = counts), "recalc_chisq")
  expect_equal(old, recalc_chisq(counts = counts), ignore_attr = TRUE)
  expect_warning(
    recalc_oddsratio_p(counts = counts, odds_ratio = 3.5, or_digits = 1),
    "recalc_oddsratio"
  )
  expect_warning(
    recalc_r12_from_normal_eqs(beta1 = 0.4, beta2 = 0.2, r_y1 = 0.5,
                               r_y2 = 0.3, beta1_digits = 1, beta2_digits = 1,
                               r_y1_digits = 1, r_y2_digits = 1),
    "recalc_r12_from_betas_corrs"
  )
  expect_warning(
    recalc_betar_from_f(betas = c(0.4, 0.2), r_y = c(0.5, 0.3), f = 10,
                        n = 100, k = 2, betas_digits = 1, r_y_digits = 1,
                        f_digits = 0),
    "recalc_f_from_betas_corrs"
  )
  expect_warning(
    recalc_p_model_from_r2(r2 = 0.2, n = 100, k = 2, r2_digits = 1),
    "recalc_p_from_r2"
  )
})

test_that("summarise_audit is quiet on request", {
  a <- audit_regression(n = 100, k = 1, r2 = 0.20, r2_digits = 2)
  expect_silent(summarise_audit(a, quiet = TRUE))
  expect_output(summarise_audit(a))
})
