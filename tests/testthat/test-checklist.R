# False flags found by going through the shared error checklist for forensic
# packages (see AGENTS.md).

test_that("Fisher's p is not dropped when R cannot compute it exactly", {
  set.seed(1)
  counts <- matrix(rmultinom(1, 400, rep(1 / 25, 25)), 5)
  expect_error(fisher.test(counts))
  set.seed(5)
  before <- .Random.seed
  # the p from a million simulated tables
  res <- recalc_chisq(counts, p = 0.373, p_digits = 3, quiet = TRUE)
  expect_true(res$consistent)
  expect_identical(.Random.seed, before)
  wrong <- recalc_chisq(counts, p = 0.550, p_digits = 3, quiet = TRUE)
  expect_false(wrong$consistent)
})

test_that("simulated Fisher p-values are a niche choice, not an error", {
  counts <- matrix(c(12, 5, 7, 3, 9, 14, 6, 8, 4, 10, 11, 2), 3)
  set.seed(3)
  p <- replicate(40, fisher.test(counts, simulate.p.value = TRUE)$p.value)
  verdicts <- vapply(unique(round(p, 3)), function(x) {
    recalc_chisq(counts, p = x, p_digits = 3, quiet = TRUE)$verdict
  }, character(1))
  expect_true(all(verdicts %in% c("consistent", "consistent but niche choices")))
  expect_true("consistent but niche choices" %in% verdicts)
  expect_false(
    recalc_chisq(counts, p = 0.02, p_digits = 3, quiet = TRUE)$consistent
  )
  # 2 x 2 tables have no such choice
  small <- multiverse(recalc_chisq(counts[1:2, 1:2]))$p_results
  expect_false("fisher_monte_carlo" %in% small$method)
})

test_that("a missing input gives a missing verdict", {
  check <- function(...) {
    args <- list(n = 50, m = 3.5, sd = 1.4, overall_n = 100, overall_m = 4.5,
                 overall_sd = 1.5, scale_min = 1, scale_max = 7,
                 m_digits = 2, sd_digits = 2)
    do.call(recalc_missing_subgroup, utils::modifyList(args, list(...)))
  }
  skip_if_not_installed("strait")
  expect_equal(check(m = NA_real_)$consistent, c(TRUE, NA, NA))
  expect_equal(check(sd = NA_real_)$consistent, c(TRUE, TRUE, NA))
  expect_equal(check(overall_n = NA_real_)$consistent, c(NA, NA, NA))
  expect_true(is.na(recalc_p_from_t_df(NA_real_, 30, p = 0.04, t_digits = 1,
                                       p_digits = 2)$consistent))
  expect_error(
    recalc_p_from_t_df(2.1, 30, p = 0.04, t_digits = 1, p_digits = NA),
    "p_digits"
  )
})

test_that("a subgroup of one person needs no SD", {
  x <- c(4, 5, 6, 7, 5, 6)
  y <- 9
  res <- recalc_total_from_subgroups(
    n = c(6, 1), m = c(round(mean(x), 2), y), sd = c(round(sd(x), 2), NA),
    overall_n = 7, overall_m = round(mean(c(x, y)), 2),
    overall_sd = round(sd(c(x, y)), 2), m_digits = 2, sd_digits = 2
  )
  expect_equal(res$consistent, c(TRUE, TRUE, TRUE))
})

test_that("exact values are not flagged for floating-point error", {
  set.seed(5)
  ok <- vapply(1:50, function(i) {
    t <- rnorm(1, 2)
    f <- runif(1, 0, 9)
    c(
      recalc_p_from_t_df(t, 30, p = 2 * (1 - pt(abs(t), 30)), t_digits = Inf,
                         p_digits = Inf)$consistent,
      recalc_r2_from_f(f, 100, 3, r2 = 1 - 96 / (f * 3 + 96), f_digits = Inf,
                       r2_digits = Inf)$consistent
    )
  }, logical(2))
  expect_true(all(ok))
  # the margin is far smaller than any reported difference
  expect_false(recalc_r2_from_f(2, 100, 3, r2 = 6 / 102 + 1e-6, f_digits = Inf,
                                r2_digits = Inf)$consistent)
})

test_that("a one-tailed p against the predicted direction is not flagged", {
  p <- pt(-1.2, 30, lower.tail = FALSE)
  args <- list(t = -1.2, df = 30, alternative = "one.sided", t_digits = 1,
               p_digits = 2)
  expect_true(do.call(recalc_p_from_t_df, c(args, p = round(p, 2)))$consistent)
  expect_true(do.call(recalc_p_from_t_df, c(args, p = 0.12))$consistent)
  expect_false(do.call(recalc_p_from_t_df, c(args, p = 0.80))$consistent)
})

test_that("entering a table the other way round changes nothing", {
  counts <- matrix(c(3, 9, 8, 4), 2, byrow = TRUE)
  for (p in c(0.0241, 0.0237)) {
    expect_true(recalc_chisq(counts, p = p, p_digits = 4)$consistent)
    expect_true(recalc_chisq(t(counts), p = p, p_digits = 4)$consistent)
  }
})

test_that("batches read numbers stored as text, and refuse other text", {
  data <- data.frame(t = c("2.10", "\u22122.10", "2.1a"), df = "30",
                     p = factor(c(".044", "0.044", ".044")),
                     t_digits = 2, p_digits = 3)
  res <- recalc_batch(data, "recalc_p_from_t_df")
  expect_equal(res$consistent, c(TRUE, TRUE, NA))
  expect_match(res$error[3], "must be a number, not text")
  expect_error(
    recalc_p_from_t_df(2.1, 30, p = "<.05", t_digits = 1, p_digits = 2), "p_op"
  )
})

test_that("an inconsistent value never prints as inside its range", {
  res <- recalc_total_from_subgroups(
    n = c(20, 20), m = c(1234.51, 1234.53), overall_n = 40,
    overall_m = 1234.55, m_digits = 2
  )
  expect_false(res$consistent[2])
  expect_output(print(summary(res)),
                "reported 1234.55, recalculated [1234.515, 1234.525]",
                fixed = TRUE)
  expect_output(print(summary(res)), "Before reading these as errors")
})

test_that("a decimal comma in options() changes nothing", {
  old <- options(OutDec = ",")
  on.exit(options(old))
  expect_error(interval_from_digits(0.42, 1), "more decimal places")
  expect_silent(recalc_independent_t_p(10.3, 8.7, 3.1, 2.8, 50, 48, p = 0.009,
                                       p_digits = 3, m_digits = 1,
                                       sd_digits = 1))
})

test_that("plots do not shade the gaps between methods", {
  res <- recalc_chisq(matrix(c(3, 9, 8, 4), 2, byrow = TRUE))
  shade <- .shaded_ranges(multiverse(res), "p", NA)
  expect_gt(nrow(shade), 3)
  expect_false(any(shade$lower < 0.07 & shade$upper > 0.07))
})

test_that("a strong path reported as p < .001 does not flag the Sobel p", {
  # path b has z = 14, so the indirect effect's p is almost that of path a
  a <- 0.4143
  b <- 0.9691
  se_a <- a / qnorm(0.02335 / 2, lower.tail = FALSE)
  se_b <- b / 14
  p <- 2 * pnorm(-abs(a * b / sqrt(b^2 * se_a^2 + a^2 * se_b^2)))
  res <- recalc_mediation_p(
    a = 0.41, p_a = 0.023, b = 0.97, p_b = 0.001, p_b_op = "lt",
    p = round(p, 3), a_digits = 2, p_a_digits = 3, b_digits = 2,
    p_b_digits = 3, p_digits = 3
  )
  expect_true(res$consistent)
})

test_that("b +/- 1.96 SE is a niche choice when df are given", {
  args <- list(b = 2.50, se = 0.80, df = 30, b_digits = 2, se_digits = 2,
               ci_digits = 2)
  ci <- function(crit) round(2.5 + c(-1, 1) * crit * 0.8, 2)
  t <- do.call(recalc_ci_from_b_se, c(args, ci = list(ci(qt(0.975, 30)))))
  expect_equal(t$verdict, rep("consistent", 2))
  z <- do.call(recalc_ci_from_b_se, c(args, ci = list(ci(1.96))))
  expect_equal(z$verdict, rep("consistent but niche choices", 2))
  # both bounds have to use it
  mixed <- c(ci(qt(0.975, 30))[1], ci(1.96)[2])
  expect_true(any(!do.call(recalc_ci_from_b_se,
                           c(args, ci = list(mixed)))$consistent))
})
