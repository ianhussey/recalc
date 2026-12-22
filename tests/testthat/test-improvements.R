# Results on the other side of .05, label readings, impossible correlations,
# mixed p operators, and ranges with many subgroups.

test_that("significance says which side of .05 the recalculated p is on", {
  p_from <- function(t, p, ...) {
    recalc_p_from_t_df(t, 100, p = p, t_digits = 2, p_digits = 3, ...)
  }
  expect_equal(p_from(3.00, 0.003)$significance, "same")
  expect_equal(p_from(1.50, 0.030)$significance, "reversed")
  expect_equal(p_from(3.00, 0.060)$significance, "reversed")
  expect_equal(p_from(1.98, 0.050)$significance, NA_character_)
  # t = 1.98 gives p from .0497 to .0510
  expect_equal(p_from(1.98, 0.049)$significance, "depends")
  expect_equal(p_from(3.00, 0.05, p_op = "lt")$significance, "same")
  expect_equal(p_from(1.50, 0.05, p_op = "lt")$significance, "reversed")
  expect_equal(p_from(1.50, 0.05, p_op = "gt")$significance, "same")
  expect_equal(p_from(1.50, 0.10, p_op = "lt")$significance, NA_character_)
  expect_equal(recalc_p_from_t_df(1.5, 100, t_digits = 2)$significance,
               NA_character_)
  # a p to 1 decimal whose rounding interval contains .05 is read as written
  expect_equal(recalc_p_from_t_df(3, 100, p = 0.0, t_digits = 2,
                                  p_digits = 1)$significance, "same")

  res <- p_from(1.50, 0.030)
  expect_match(.recalc_verdict(res), "1 on the other side of p = .05",
               fixed = TRUE)
  expect_output(print(summary(res)), "on the other side of p = .05",
                fixed = TRUE)
})

test_that("every check of a p reports its significance", {
  expect_true("significance" %in% names(recalc_independent_t_p(
    10.3, 8.7, 3.1, 2.8, 50, 48, m_digits = 1, sd_digits = 1,
    p = 0.012, p_digits = 3
  )))
  tab <- matrix(c(30, 20, 15, 35), 2, byrow = TRUE)
  expect_equal(recalc_chisq(tab, p = 0.003, p_digits = 3)$significance, "same")
  expect_equal(recalc_p_from_f(10, 2, 100, p = 0.2, f_digits = 1,
                               p_digits = 1)$significance, "reversed")
  expect_equal(recalc_p_from_r2(0.4, 100, 2, p = 0.001, p_op = "lt",
                                r2_digits = 2)$significance, "same")
})

test_that("label readings are not counted as checks", {
  a <- audit_regression(
    n = 1923, k = 2, r2 = 0.41, beta = c(-0.39, 0.47), r_y = c(-0.53, 0.61),
    sd_y = 1.4, sd_x = c(1.2, 0.5), r2_digits = 2, beta_digits = 2,
    r_y_digits = 2, sd_y_digits = 1, sd_x_digits = 1
  )
  n <- .recalc_counts(a)
  reading <- grepl("(Interp", a$check, fixed = TRUE)
  expect_equal(n[["inconsistent"]], sum(!a$consistent[!reading], na.rm = TRUE))
  expect_equal(n[["readings"]], 4)
  expect_equal(nrow(summary(a)$inconsistent_rows), n[["inconsistent"]])
  expect_output(print(summary(a)), "Possible readings of a label")

  alone <- diagnose_p_tails(t = 1.85, df = 200, p = 0.033, t_digits = 2,
                            p_digits = 3)
  expect_equal(.recalc_verdict(alone), "1 of 2 possible readings of a label fit")
  # subgroup checks share the "E1" prefix but are checks
  sub <- recalc_total_from_subgroups(c(16, 16), c(4.5, 4.9), overall_n = 32,
                                     m_digits = 2)
  expect_equal(.recalc_counts(sub)[["checked"]], 1)
})

test_that("audit_regression takes one p operator per predictor", {
  args <- list(n = 103, k = 2, t = c(2.10, 5.00), p = c(0.038, 0.001),
               t_digits = 2, p_digits = 3, diagnostics = FALSE)
  mixed <- do.call(audit_regression, c(args, list(p_op = c("eq", "lt"))))
  expect_equal(mixed$consistent[grepl("^A2", mixed$check)], c(TRUE, TRUE))
  one <- do.call(audit_regression, args)
  expect_equal(one$consistent[grepl("^A2", one$check)], c(TRUE, FALSE))
  expect_error(do.call(audit_regression, c(args, list(p_op = rep("eq", 3)))),
               "one per value")
  # digits are needed only for a p reported as equal to a value
  args$p_digits <- NULL
  expect_error(do.call(audit_regression, c(args, list(p_op = c("eq", "lt")))),
               "p_digits")
  expect_no_error(do.call(audit_regression, c(args, list(p_op = "lt"))))
})

test_that("SDs that imply an impossible correlation are inconsistent", {
  r <- function(pre, post, change, ...) {
    recalc_prepost_r(pre, post, change, sd_pre_digits = 2, sd_post_digits = 2,
                     sd_change_digits = 2, ...)
  }
  expect_false(r(5, 5, 11.25)$consistent) # r = -1.53
  expect_true(r(5, 5, 5)$consistent)
  # r = 1 and r = -1 exactly are possible
  expect_true(r(5, 3, 2)$consistent)
  expect_true(r(5, 3, 8)$consistent)
  # a reported r is checked against the possible part of the range
  expect_true(r(5, 5, 5, r = 0.5, r_digits = 1)$consistent)
  expect_false(r(5, 5, 5, r = 0.9, r_digits = 1)$consistent)
  expect_false(r(5, 3, 1.95, r = 1, r_digits = 1)$consistent)
  f <- function(f) {
    recalc_prepost_r_from_f(
      f = f, m_pre1 = 24.71, sd_pre1 = 4.137, m_post1 = 8.96, sd_post1 = 5.237,
      n1 = 52, m_pre2 = 24.81, sd_pre2 = 3.774, m_post2 = 15.95,
      sd_post2 = 5.714, n2 = 26, f_digits = 3, m_digits = 2, sd_digits = 3
    )$consistent
  }
  expect_true(f(117.055))
  expect_false(f(1170.55))
})

test_that("moving subgroup inputs together gives the range over every corner", {
  set.seed(3)
  for (i in 1:15) {
    k <- sample(2:3, 1)
    n <- sample(5:40, k)
    m <- round(rnorm(k, 4, 1), 1)
    s <- round(runif(k, .5, 2), 1)
    grid <- expand.grid(rep(list(c(-.05, .05)), 2 * k))
    total <- apply(grid, 1, function(e) {
      mm <- m + e[1:k]
      ss <- s + e[k + 1:k]
      M <- sum(n * mm) / sum(n)
      c(M, sqrt((sum((n - 1) * ss^2) + sum(n * (mm - M)^2)) / (sum(n) - 1)))
    })
    res <- recalc_total_from_subgroups(n, m, s, m_digits = 1, sd_digits = 1)
    expect_equal(res$recalculated_lower[2:3], apply(total, 1, min),
                 tolerance = 1e-8)
    expect_equal(res$recalculated_upper[2:3], apply(total, 1, max),
                 tolerance = 1e-8)
  }
  # 12 subgroups used to need 2^24 corners
  expect_lt(system.time(recalc_total_from_subgroups(
    rep(20, 12), rep(4, 12), rep(1, 12), m_digits = 1, sd_digits = 1
  ))[["elapsed"]], 20)
})

test_that("the missing subgroup's largest SD is taken over the whole mean range", {
  skip_if_not_installed("strait")
  # the missing mean lies between about 3 and 5, around the middle of the scale,
  # where the largest possible SD is highest
  res <- recalc_missing_subgroup(
    n = 40, m = 4.0, sd = 1.0, overall_n = 42, overall_m = 4.0,
    overall_sd = 1.2, scale_min = 1, scale_max = 7, m_digits = 1, sd_digits = 1
  )
  largest <- strait::sd_bounds(scale_min = 1, scale_max = 7, n = 2,
                               mean = 4)$max_sd
  expect_equal(res$consistent[3], res$recalculated_lower[3] <= largest)
})

test_that("the SD concentration p reaches 0 when the SDs could be equal", {
  res <- recalc_sd_concentration(n = c(20, 30, 40), sd = c(1.2, 1.2, 1.2),
                                 sd_digits = 1)
  expect_lt(res$recalculated_lower, 1e-6)
  unequal <- recalc_sd_concentration(n = c(20, 30), sd = c(1.2, 1.3),
                                     sd_digits = 1)
  expect_lt(unequal$recalculated_lower, 1e-6) # both could be 1.25
  apart <- recalc_sd_concentration(n = c(20, 30), sd = c(1.2, 2.4),
                                   sd_digits = 1)
  expect_gt(apart$recalculated_lower, 0.9)
})

test_that("d formulas without the CI method asked for keep their estimates", {
  for (method in c("wald_z", "nct_unequal")) {
    res <- recalc_independent_t_d(
      m1 = 10.3, m2 = 8.7, sd1 = 3.1, sd2 = 2.8, n1 = 50, n2 = 48,
      m_digits = 1, sd_digits = 1, d = 0.54, d_digits = 2, ci_methods = method
    )
    expect_true(res$consistent[1])
    expect_setequal(multiverse(res)$d_results$d_formula,
                    c("pooled_df", "pooled_n", "simple_avg", "n_divisor",
                      "glass_sd1", "glass_sd2", "from_t"))
  }
})

test_that("inconsistent results without a p print and summarise", {
  res <- recalc_beta_from_b(1, 1, 2, beta = 0.9, b_digits = 2,
                            sd_x_digits = 2, sd_y_digits = 2, beta_digits = 2)
  expect_false(res$consistent)
  expect_output(print(res), "1 inconsistent")
  expect_output(print(summary(res)), "1 inconsistent")
})
