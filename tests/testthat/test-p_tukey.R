test_that("recalc_p_from_t_tukey covers the p of TukeyHSD() at every rounding", {
  fit <- stats::aov(breaks ~ tension, warpbreaks)
  hsd <- stats::TukeyHSD(fit)$tension
  se <- sqrt(2 * summary(fit)[[1]][["Mean Sq"]][2] / 18)
  for (i in 1:3) {
    t <- hsd[i, "diff"] / se
    p <- hsd[i, "p adj"]
    for (digits in 1:4) {
      res <- recalc_p_from_t_tukey(
        t = round(t, digits), df = 51, n_means = 3, t_digits = digits,
        p = round(p, digits), p_digits = digits
      )
      expect_true(res$consistent)
      expect_true(res$recalculated_lower <= p && p <= res$recalculated_upper)
    }
  }
})

test_that("with two means, it is the two-sided t-test, also where ptukey() is imprecise", {
  for (df in c(2, 2.5, 3, 5, 30, 1e4, Inf)) {
    for (t in c(0, 0.5, 2, 5, 20)) {
      p <- 2 * stats::pt(-t, df)
      res <- recalc_p_from_t_tukey(t = t, df = df, n_means = 2, t_digits = Inf,
                                   df_digits = Inf)
      expect_true(res$recalculated_lower <= p && p <= res$recalculated_upper)
    }
  }
})

test_that("recalc_p_from_t_tukey agrees with direct integration for z", {
  range_p <- function(q, k) {
    1 - stats::integrate(function(x) {
      k * stats::dnorm(x) * (stats::pnorm(x) - stats::pnorm(x - q))^(k - 1)
    }, -Inf, Inf, rel.tol = 1e-10)$value
  }
  for (k in c(3, 6, 12)) {
    for (z in c(0.43, 2.69, 5)) {
      res <- recalc_p_from_t_tukey(t = z, df = Inf, n_means = k, t_digits = Inf)
      p <- range_p(z * sqrt(2), k)
      expect_true(res$recalculated_lower <= p && p <= res$recalculated_upper)
      expect_lt(res$recalculated_upper - res$recalculated_lower, 1e-7)
    }
  }
})

test_that("recalc_p_from_t_tukey tells adjusted from unadjusted and wrong p-values", {
  # 10.1111/desc.70293, which used emmeans
  tukey <- function(p, p_digits = 2, n_means = 3, ...) {
    recalc_p_from_t_tukey(t = -2.69, df = Inf, n_means = n_means, t_digits = 2,
                          p = p, p_digits = p_digits, ...)
  }
  expect_true(tukey(0.02)$consistent)
  expect_false(tukey(0.007, 3)$consistent)
  expect_false(tukey(0.02, n_means = 6)$consistent)
  expect_true(tukey(0.05, p_op = "lt")$consistent)
  expect_false(tukey(0.001, p_op = "lt")$consistent)
  expect_equal(tukey(0.02)$significance, "same")
  # the sign of t does not matter, and the range reaches 1 when t is about 0
  expect_equal(tukey(0.02)$recalculated_lower,
               recalc_p_from_t_tukey(2.69, Inf, 3, t_digits = 2)$recalculated_lower)
  expect_true(recalc_p_from_t_tukey(t = 0, df = 20, n_means = 4, t_digits = 1,
                                    p = 1, p_digits = 3)$consistent)
})

test_that("recalc_p_from_t_tukey gives no verdict where there is none", {
  expect_no_warning(
    low <- recalc_p_from_t_tukey(t = 3, df = 1, n_means = 3, t_digits = 1,
                                 p = 0.2, p_digits = 1)
  )
  expect_true(is.na(low$consistent))
  expect_true(is.na(recalc_p_from_t_tukey(t = 3, df = 20, n_means = 3,
                                          t_digits = 1)$consistent))
  for (bad in list(1, 2.5, NA_real_, "3", Inf)) {
    expect_error(recalc_p_from_t_tukey(t = 3, df = 20, n_means = bad, t_digits = 1),
                 "n_means")
  }
  expect_error(recalc_p_from_t_tukey(t = 3, df = 20, n_means = 3), "t_digits")
})

test_that("correct Tukey-adjusted p-values are never flagged", {
  skip_on_cran()
  set.seed(1)
  flagged <- 0
  for (i in 1:300) {
    k <- sample(3:8, 1)
    n <- sample(2:30, 1)
    d <- data.frame(y = stats::rnorm(k * n), g = factor(rep(seq_len(k), n)))
    fit <- stats::aov(y ~ g, d)
    hsd <- stats::TukeyHSD(fit)$g[1, ]
    t <- hsd[["diff"]] / sqrt(2 * sum(fit$residuals^2) / fit$df.residual / n)
    digits <- sample(1:3, 1)
    res <- recalc_p_from_t_tukey(
      t = round(t, digits), df = fit$df.residual, n_means = k, t_digits = digits,
      p = round(hsd[["p adj"]], 3), p_digits = 3
    )
    flagged <- flagged + res$consistent %in% FALSE
  }
  expect_equal(flagged, 0)
})

test_that("recalc_p_from_t_tukey takes truncation as a niche choice", {
  # p = .0196
  check <- function(...) {
    recalc_p_from_t_tukey(t = 2.69, df = Inf, n_means = 3, t_digits = 4,
                          p = 0.019, p_digits = 3, ...)
  }
  expect_equal(check()$verdict, "niche choice only")
  expect_equal(check(rounding = "trunc")$verdict, "consistent")
  expect_equal(check(rounding = "up_or_down")$verdict, "inconsistent")
})
