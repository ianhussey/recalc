test_that("recalc_p_from_z covers the p of base R at every rounding", {
  # wilcox.test(exact = FALSE, correct = FALSE) gives p from a z
  x <- c(1.1, 2.3, 2.9, 4.2, 5.8, 6.1); y <- c(3.3, 4.8, 5.9, 7.2, 8.4, 9.5)
  p <- stats::wilcox.test(x, y, exact = FALSE, correct = FALSE)$p.value
  w <- sum(rank(c(x, y))[1:6]) - 21
  z <- (w - 18) / sqrt(6 * 6 * 13 / 12)
  for (digits in 1:4) {
    res <- recalc_p_from_z(z = round(z, digits), z_digits = digits,
                           p = round(p, digits), p_digits = digits)
    expect_true(res$consistent)
    expect_true(res$recalculated_lower <= p && p <= res$recalculated_upper)
  }
  expect_equal(recalc_p_from_z(z = 2.1, z_digits = 1)[-1],
               recalc_p_from_z(z = -2.1, z_digits = 1)[-1])
})

test_that("recalc_p_from_z flags a wrong p, and handles tails and p_op", {
  expect_false(recalc_p_from_z(z = 2.10, z_digits = 2,
                               p = 0.063, p_digits = 3)$consistent)
  one <- function(alternative) {
    recalc_p_from_z(z = 2.10, z_digits = 2, p = 0.018, p_digits = 3,
                    alternative = alternative)$consistent
  }
  expect_true(one("one.sided"))
  expect_false(one("two.sided"))
  expect_true(recalc_p_from_z(z = 2.10, z_digits = 2,
                              p = 0.05, p_op = "lt")$consistent)
  expect_false(recalc_p_from_z(z = 2.10, z_digits = 2,
                               p = 0.05, p_op = "gt")$consistent)
})

test_that("recalc_p_from_z reaches p = 1 when z was rounded to 0", {
  res <- recalc_p_from_z(z = 0, z_digits = 1, p = 1, p_digits = 3)
  expect_equal(res$recalculated_upper, 1)
  expect_equal(res$recalculated_lower, 2 * stats::pnorm(-0.05))
  expect_true(res$consistent)
  expect_false(recalc_p_from_z(z = 0, z_digits = 1,
                               p = 0.90, p_digits = 2)$consistent)
})

test_that("diagnose_p_tails(df = Inf) works for z, as documented", {
  two <- recalc_p_from_z(z = 1.85, z_digits = 2, p = 0.032, p_digits = 3)
  tails <- diagnose_p_tails(t = 1.85, df = Inf, t_digits = 2,
                            p = 0.032, p_digits = 3)
  expect_equal(tails$recalculated_lower[2], two$recalculated_lower)
  expect_equal(tails$recalculated_upper[2], two$recalculated_upper)
  expect_equal(tails$consistent, c(TRUE, FALSE))
})

test_that("recalc_p_from_chisq covers the p of base R at every rounding", {
  tab <- matrix(c(12, 25, 31, 22, 18, 14), 2)
  test <- stats::chisq.test(tab)
  for (digits in 1:4) {
    res <- recalc_p_from_chisq(
      chi2 = round(test$statistic, digits), df = test$parameter,
      chi2_digits = digits, p = round(test$p.value, digits), p_digits = digits
    )
    expect_true(res$consistent)
    expect_true(res$recalculated_lower <= test$p.value &&
                  test$p.value <= res$recalculated_upper)
  }
})

test_that("recalc_p_from_chisq flags wrong values and handles its limits", {
  expect_false(recalc_p_from_chisq(chi2 = 6.25, df = 2, chi2_digits = 2,
                                   p = 0.012, p_digits = 3)$consistent)
  # the right p for 1 df, not for 2
  expect_false(recalc_p_from_chisq(chi2 = 3.84, df = 2, chi2_digits = 2,
                                   p = 0.05, p_digits = 2)$consistent)
  expect_true(recalc_p_from_chisq(chi2 = 31.8, df = 4, chi2_digits = 1,
                                  p = 0.001, p_op = "lt")$consistent)
  expect_true(recalc_p_from_chisq(chi2 = 0, df = 1, chi2_digits = 2,
                                  p = 1, p_digits = 3)$consistent)
  # Rounded df (e.g. Satterthwaite) widen the interval
  exact <- recalc_p_from_chisq(chi2 = 6.25, df = 2.3, chi2_digits = 2)
  rounded <- recalc_p_from_chisq(chi2 = 6.25, df = 2.3, chi2_digits = 2,
                                 df_digits = 1)
  expect_lt(rounded$recalculated_lower, exact$recalculated_lower)
  expect_gt(rounded$recalculated_upper, exact$recalculated_upper)
})

test_that("inputs are checked, and recalc_batch() works", {
  expect_error(recalc_p_from_z(z = 2.1), "z_digits")
  expect_error(recalc_p_from_z(z = 2.1, z_digits = 1, p = 0.04), "p_digits")
  expect_error(recalc_p_from_chisq(chi2 = 6.25, df = 2), "chi2_digits")
  expect_error(recalc_p_from_chisq(chi2 = -1, df = 2, chi2_digits = 0),
               "0 or more")
  expect_error(recalc_p_from_chisq(chi2 = 1, df = 0, chi2_digits = 0),
               "greater than 0")
  d <- data.frame(chi2 = c(6.25, 6.25), df = 2, p = c(0.044, 0.44))
  res <- recalc_batch(d, recalc_p_from_chisq, chi2_digits = 2, p_digits = 3)
  expect_equal(res$consistent, c(TRUE, FALSE))
})

test_that("a one-tailed p against the predicted direction is not flagged", {
  expect_true(recalc_p_from_z(z = -1.2, z_digits = 1, p = 0.885, p_digits = 3,
                              alternative = "one.sided")$consistent)
})

test_that("exact values are not flagged for floating-point error", {
  for (z in c(-2.3, 0.1, 1.7, 9)) {
    expect_true(recalc_p_from_z(z = z, p = 2 * (1 - stats::pnorm(abs(z))),
                                z_digits = Inf, p_digits = Inf)$consistent)
  }
  expect_true(recalc_p_from_chisq(chi2 = 7.3, df = 3,
                                  p = 1 - stats::pchisq(7.3, 3),
                                  chi2_digits = Inf, p_digits = Inf)$consistent)
})

test_that("significance is compared for z and chi-squared", {
  expect_equal(recalc_p_from_z(z = 1.5, z_digits = 2, p = 0.03,
                               p_digits = 2)$significance, "reversed")
  expect_equal(recalc_p_from_chisq(chi2 = 6.25, df = 2, p = 0.044,
                                   chi2_digits = 2, p_digits = 3)$significance,
               "same")
})

test_that("valid z and chi-squared reports are never flagged, at any rounding", {
  set.seed(1)
  for (i in 1:200) {
    d <- sample(1:3, 2, TRUE)
    z <- stats::rnorm(1, 0, 2)
    df <- sample(1:12, 1)
    x <- stats::rchisq(1, df)
    expect_true(recalc_p_from_z(
      z = round(z, d[1]), z_digits = d[1],
      p = round(2 * stats::pnorm(-abs(z)), d[2]), p_digits = d[2]
    )$consistent)
    expect_true(recalc_p_from_chisq(
      chi2 = round(x, d[1]), df = df, chi2_digits = d[1],
      p = round(stats::pchisq(x, df, lower.tail = FALSE), d[2]), p_digits = d[2]
    )$consistent)
  }
})

test_that("truncated z and chi-squared reports are a niche choice, not an error", {
  z <- list(z = 2.10, z_digits = 2, p = 0.034, p_digits = 3)
  res <- do.call(recalc_p_from_z, z)
  expect_true(res$consistent)
  expect_equal(res$verdict, "consistent but niche choices")
  expect_equal(res$matched_by, "truncated, not rounded")
  # what the user sets is first tier, pass or fail
  expect_equal(do.call(recalc_p_from_z, c(z, rounding = "trunc"))$verdict,
               "consistent")
  expect_equal(do.call(recalc_p_from_z, c(z, rounding = "up_or_down"))$verdict,
               "inconsistent")

  cut <- function(x, digits) trunc(x * 10^digits) / 10^digits
  set.seed(4)
  for (i in 1:100) {
    d <- sample(1:3, 2, TRUE)
    z <- stats::rnorm(1, 0, 2)
    df <- sample(1:12, 1)
    x <- stats::rchisq(1, df)
    expect_true(recalc_p_from_z(
      z = cut(z, d[1]), z_digits = d[1],
      p = cut(2 * stats::pnorm(-abs(z)), d[2]), p_digits = d[2]
    )$consistent)
    expect_true(recalc_p_from_chisq(
      chi2 = cut(x, d[1]), df = df, chi2_digits = d[1],
      p = cut(stats::pchisq(x, df, lower.tail = FALSE), d[2]), p_digits = d[2]
    )$consistent)
  }
})

test_that("a two-sided p from z that fits one tail is named, never cleared", {
  res <- recalc_p_from_z(z = 2.10, z_digits = 2, p = 0.018, p_digits = 3)
  expect_false(res$consistent)
  expect_equal(res$verdict, "inconsistent, fits if one-tailed")
  expect_equal(recalc_p_from_z(z = 2.10, z_digits = 2, p = 0.25,
                               p_digits = 2)$verdict, "inconsistent")
})

test_that("rows from one source are compared for their rounding", {
  d <- data.frame(paper = c("A", "A", "B", "B"),
                  z = c(2.1234, 1.9876, 2.1234, 1.9876), p = NA)
  exact <- 2 * stats::pnorm(-d$z)
  # the last p is cut off, all others are rounded
  d$p <- c(round(exact[1:3], 3), trunc(exact[4] * 1e3) / 1e3)
  res <- recalc_batch(d, recalc_p_from_z, z_digits = 4, p_digits = 3,
                      source = "paper")
  expect_true(all(res$consistent))
  expect_equal(recalc_sources(res)$uniformity, c("uniform", "mixed"))
})

test_that("impossible chi-squared input stops with a message", {
  expect_error(recalc_p_from_chisq(chi2 = 3, df = Inf, chi2_digits = 0), "finite")
  expect_error(recalc_chisq(matrix(c(12, 5, 8, 15), 2), chi2 = -1,
                            chi2_digits = 0), "0 or more")
  expect_error(recalc_p_from_z(z = 2, z_digits = 0, p = 0.05, p_op = "<"))
})

test_that("a two-sided p from t that fits one tail is named, never cleared", {
  check <- function(p, ...) {
    recalc_p_from_t_df(t = 1.85, df = 200, t_digits = 2, p = p, ...)
  }
  res <- check(.033, p_digits = 3)
  expect_false(res$consistent)
  expect_equal(res$verdict, "inconsistent, fits if one-tailed")
  expect_equal(res$matched_by, "if the test were one-tailed")
  expect_equal(res$significance, "reversed")
  # the range is that of the two-sided p
  expect_equal(res$recalculated_lower, 2 * stats::pt(-1.855, 200))
  expect_equal(check(.05, p_op = "lt")$verdict, "inconsistent, fits if one-tailed")
  expect_equal(check(.25, p_digits = 2)$verdict, "inconsistent")
  expect_equal(check(.066, p_digits = 3)$verdict, "consistent")
  expect_equal(check(.033, p_digits = 3, alternative = "one.sided")$verdict,
               "consistent")
  out <- capture.output(print(summary(res)))
  expect_true(any(grepl("would be consistent if the test were one-tailed", out)))
  expect_false(any(grepl("with if", out)))
})

test_that("p from t, z and r agree on one-tailed p", {
  r <- 0.31; df <- 48
  t <- r * sqrt(df / (1 - r^2))
  for (p in c(2, 1, 0.3) * stats::pt(-t, df)) {
    expect_equal(
      recalc_p_from_t_df(t, df, p, t_digits = Inf, p_digits = Inf)$verdict,
      recalc_p_from_r(r, df = df, p = p, r_digits = Inf, p_digits = Inf)$verdict
    )
  }
  for (p in c(.036, .018, .25)) {
    expect_equal(
      recalc_p_from_t_df(2.10, Inf, p, t_digits = 2, p_digits = 3)$verdict,
      recalc_p_from_z(2.10, p, z_digits = 2, p_digits = 3)$verdict
    )
  }
})
