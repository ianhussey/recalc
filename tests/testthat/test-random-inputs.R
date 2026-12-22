# Correct results, rounded as a paper would print them, are never inconsistent.
# Small seeded versions of the runs that found most of the false flags fixed in
# 0.8.10. Edge cases (values that round to 0, R^2 near 1) are drawn on purpose.

expect_never_flagged <- function(draw, runs, seed = 1) {
  set.seed(seed)
  flagged <- 0
  for (i in seq_len(runs)) {
    res <- suppressMessages(draw())
    flagged <- flagged + any(res$consistent %in% FALSE)
  }
  expect_equal(flagged, 0)
}

digits_drawn <- function() sample(1:3, 1)

test_that("correct coefficient and model results are never flagged", {
  skip_on_cran()
  expect_never_flagged(function() {
    d <- digits_drawn()
    t <- rnorm(1, 0, sample(c(0.05, 1, 2), 1))
    df <- sample(5:200, 1)
    recalc_p_from_t_df(round(t, d), df, p = round(2 * pt(-abs(t), df), 3),
                       t_digits = d, p_digits = 3)
  }, 200)
  expect_never_flagged(function() {
    d <- digits_drawn()
    se <- rexp(1, 1 / sample(c(0.004, 0.05, 1), 1))
    b <- se * rnorm(1, 0, 3)
    recalc_t_from_b_se(round(b, d), round(se, d), t = round(b / se, 2),
                       b_digits = d, se_digits = d, t_digits = 2)
  }, 200)
  expect_never_flagged(function() {
    d <- digits_drawn()
    r2 <- sample(c(runif(1), max(1 - rexp(1, 300), 0), min(rexp(1, 300), 1)), 1)
    recalc_f_from_r2(round(r2, d), 100, 3,
                     f = round(r2 / 3 / ((1 - r2) / 96), 2),
                     r2_digits = d, f_digits = 2)
  }, 200)
})

test_that("correct subgroup results are never flagged", {
  skip_on_cran()
  draw_groups <- function() {
    n <- sample(5:30, 3)
    m <- rnorm(3, 4, sample(c(0.02, 0.5), 1))
    s <- rexp(3, 1 / sample(c(0.03, 1), 1))
    overall_m <- sum(n * m) / sum(n)
    overall_sd <- sqrt(
      (sum((n - 1) * s^2) + sum(n * (m - overall_m)^2)) / (sum(n) - 1)
    )
    list(n = n, m = m, s = s, overall_m = overall_m, overall_sd = overall_sd)
  }
  expect_never_flagged(function() {
    d <- digits_drawn()
    g <- draw_groups()
    recalc_total_from_subgroups(
      g$n, round(g$m, d), round(g$s, d), sum(g$n), round(g$overall_m, d),
      round(g$overall_sd, d), m_digits = d, sd_digits = d
    )
  }, 100)
  expect_never_flagged(function() {
    d <- digits_drawn()
    g <- draw_groups()
    recalc_missing_subgroup(
      g$n[1:2], round(g$m[1:2], d), round(g$s[1:2], d), sum(g$n),
      round(g$overall_m, d), round(g$overall_sd, d),
      m_digits = d, sd_digits = d
    )
  }, 100)
})

test_that("correct t-tests with unequal groups are never flagged", {
  skip_on_cran()
  expect_never_flagged(function() {
    d <- sample(1:2, 1)
    n <- sample(8:60, 2)
    x <- rnorm(n[1], 5, 2)
    y <- rnorm(n[2], sample(c(5, 6), 1), 3)
    welch <- sample(c(TRUE, FALSE), 1)
    p <- t.test(x, y, var.equal = !welch)$p.value
    sp <- sqrt(((n[1] - 1) * var(x) + (n[2] - 1) * var(y)) / (sum(n) - 2))
    recalc_independent_t(
      round(mean(x), d), round(mean(y), d), round(sd(x), d), round(sd(y), d),
      n[1], n[2], m_digits = d, sd_digits = d,
      p = max(round(p, 3), 0.001), p_digits = 3,
      p_op = if (p < 0.001) "lt" else "eq",
      d = round((mean(x) - mean(y)) / sp, 2), d_digits = 2,
      ci_methods = "wald_z", se_formulas = "cumming"
    )
  }, 40)
})

test_that("correct 2 x 2 tests with unequal groups are never flagged", {
  skip_on_cran()
  expect_never_flagged(function() {
    n <- sample(8:60, 2)
    yes <- pmin(pmax(rbinom(2, n, c(0.3, 0.5)), 1), n - 1)
    counts <- cbind(yes, n - yes, deparse.level = 0)
    p <- suppressWarnings(switch(
      sample(3, 1),
      chisq.test(counts, correct = FALSE)$p.value,
      chisq.test(counts)$p.value,
      fisher.test(counts)$p.value
    ))
    recalc_chisq(counts, p = max(round(p, 3), 0.001), p_digits = 3,
                 p_op = if (p < 0.001) "lt" else "eq")
  }, 60)
})
