a <- sleep$extra[1:10]
b <- sleep$extra[11:20]
dz <- mean(a - b) / sd(a - b)
s_av <- sqrt((var(a) + var(b)) / 2)
exact <- list(
  n = 10, m1 = mean(a), m2 = mean(b), sd1 = sd(a), sd2 = sd(b), r = cor(a, b),
  m_digits = Inf, sd_digits = Inf, r_digits = Inf
)
with_d <- function(d, ..., digits = 2) {
  do.call(recalc_paired_d, c(exact, d = round(d, digits), d_digits = digits, list(...)))
}

# d of a paired t-test ------------------------------------------------------------

test_that("recalc_paired_d reproduces each formula from exact inputs", {
  d <- c(
    dz = dz, dav = mean(a - b) / s_av,
    drm = dz * sqrt(2 * (1 - cor(a, b))),
    dav_sd = mean(a - b) / ((sd(a) + sd(b)) / 2),
    sd1 = mean(a - b) / sd(a), sd2 = mean(a - b) / sd(b)
  )
  for (formula in names(d)) {
    res <- do.call(recalc_paired_d, c(exact, d_formulas = formula,
                                      hedges_correction = "none"))
    expect_equal(res$recalculated_lower, d[[formula]], info = formula)
    expect_equal(res$recalculated_upper, d[[formula]], info = formula)
    # every formula is tried when none is named
    expect_true(with_d(d[[formula]], digits = 4)$consistent, info = formula)
  }
  expect_equal(with_d(d[["dav"]], digits = 4)$verdict, "consistent")
  expect_equal(with_d(d[["sd1"]], digits = 4)$verdict, "consistent but niche choices")
  expect_equal(with_d(d[["sd1"]], digits = 4, d_formulas = "sd1")$verdict, "consistent")
  expect_false(with_d(d[["dav"]], digits = 4, d_formulas = "dz")$consistent)
})

test_that("d_z follows from t and n, with either sign and Hedges' correction", {
  t <- unname(t.test(a, b, paired = TRUE)$statistic)
  check <- function(d, ...) {
    recalc_paired_d(d = d, d_digits = 2, n = 10, t = round(t, 2), t_digits = 2, ...)
  }
  expect_match(check(round(dz, 2))$matched_by, "^d_z")
  expect_match(check(-round(dz, 2))$matched_by, "opposite sign")
  g <- round(dz * (1 - 3 / (4 * 9 - 1)), 2)
  expect_match(check(g)$matched_by, "Hedges")
  expect_false(check(g, hedges_correction = "none")$consistent)
  expect_equal(check(-1.48)$last_digits_off, 19)
  # the means and SDs allow other formulas, which t alone does not
  expect_false(check(round(mean(a - b) / s_av, 2))$consistent)
})

test_that("a t that does not fit the means does not flag a d that does", {
  res <- recalc_paired_d(
    d = -1.28, d_digits = 2, n = 10, t = 9, t_digits = 2, m_diff = -1.58, sd_diff = 1.23,
    m_diff_digits = 2, sd_diff_digits = 2
  )
  expect_true(res$consistent)
})

test_that("recalc_paired_d names SEs read as SDs, and checks its inputs", {
  res <- recalc_paired_d(d = 1.28, d_digits = 2, n = 10, m_diff = 1.58, sd_diff = 0.389,
                         m_diff_digits = 2, sd_diff_digits = 3)
  expect_equal(res$verdict, "inconsistent, fits if SE")
  expect_false(res$consistent)
  expect_error(recalc_paired_d(d = 1, d_digits = 0, n = 10), "Give `t`")
  expect_error(recalc_paired_d(d = 1, d_digits = 0, n = 10, t = 3, t_digits = 0,
                               d_formulas = "dav"), "needs the means and SDs")
  expect_error(recalc_paired_d(d = 1, d_digits = 0, n = 10, t = 3), "t_digits")
  expect_error(recalc_paired_d(d = 1, d_digits = 0, n = 9.5, t = 3, t_digits = 0), "whole")
  # equal means, equal SDs, and an SD that rounds to 0
  expect_true(recalc_paired_d(d = 0, d_digits = 2, n = 10, m1 = 3, m2 = 3, sd1 = 1, sd2 = 1,
                              m_digits = 1, sd_digits = 1)$consistent)
  expect_true(recalc_paired_d(d = 2, d_digits = 0, n = 10, m1 = 3, m2 = 3.1, sd1 = 0,
                              sd2 = 0, m_digits = 1, sd_digits = 1)$consistent)
})

test_that("correct paired d is never inconsistent", {
  set.seed(2)
  for (i in 1:60) {
    n <- sample(5:80, 1)
    x <- rnorm(n, 10, 2)
    y <- 0.5 * x + rnorm(n, 5, runif(1, 0.5, 3))
    diff <- mean(x) - mean(y)
    d <- c(diff / sd(x - y), diff / sqrt((var(x) + var(y)) / 2),
           diff / sd(x - y) * sqrt(2 * (1 - cor(x, y))))
    for (value in d) {
      res <- recalc_paired_d(
        d = round(value, 2), d_digits = 2, n = n, t = round(d[1] * sqrt(n), 2),
        t_digits = 2, m1 = round(mean(x), 1), m2 = round(mean(y), 1),
        sd1 = round(sd(x), 1), sd2 = round(sd(y), 1), m_digits = 1, sd_digits = 1
      )
      expect_true(res$consistent)
    }
  }
})

# Effect sizes from test statistics -----------------------------------------------

test_that("recalc_d_from_t is exact for Student's t and the pooled SD", {
  x <- c(5, 7, 9, 4, 6)
  y <- c(8, 9, 12, 7, 11, 10, 9)
  t <- unname(t.test(x, y, var.equal = TRUE)$statistic)
  d <- (mean(x) - mean(y)) / sqrt((4 * var(x) + 6 * var(y)) / 10)
  res <- recalc_d_from_t(t = t, n1 = 5, n2 = 7, d = round(d, 3), t_digits = Inf,
                         d_digits = 3)
  expect_equal(res$verdict, "consistent")
  expect_match(res$matched_by, "pooled SD")
})

test_that("recalc_d_from_t does not judge what unequal SDs could explain", {
  args <- list(t = 2.68, n1 = 50, n2 = 20, d = 0.8, t_digits = 2, d_digits = 2)
  open <- do.call(recalc_d_from_t, args)
  expect_equal(open$verdict, "not judged")
  expect_true(is.na(open$consistent))
  expect_false(do.call(recalc_d_from_t, c(args, test = "student"))$consistent)
  # too large for any ratio of the SDs
  args$d <- 3
  expect_false(do.call(recalc_d_from_t, args)$consistent)
  # with equal groups nothing is left open
  args[c("n2", "d")] <- list(50, 0.8)
  expect_false(do.call(recalc_d_from_t, args)$consistent)
  # Welch's t with the root mean of the variances
  set.seed(4)
  for (i in 1:40) {
    x <- rnorm(sample(5:40, 1), 1, 3)
    y <- rnorm(sample(5:40, 1))
    d <- (mean(x) - mean(y)) / sqrt((var(x) + var(y)) / 2)
    res <- recalc_d_from_t(t = round(t.test(x, y)$statistic[[1]], 2), n1 = length(x),
                           n2 = length(y), d = round(d, 2), t_digits = 2, d_digits = 2)
    expect_false(res$verdict == "inconsistent")
  }
})

test_that("recalc_v_from_chisq handles tables of any size and Yates' correction", {
  tab <- matrix(c(12, 5, 6, 14, 9, 9), 2)
  chi2 <- suppressWarnings(chisq.test(tab))$statistic[[1]]
  res <- recalc_v_from_chisq(chi2 = round(chi2, 2), n = sum(tab), n_cols = 3,
                             v = round(sqrt(chi2 / sum(tab)), 2), chi2_digits = 2,
                             v_digits = 2)
  expect_equal(res$verdict, "consistent")
  # effectsize::chisq_to_cramers_v(6.67, 65, 3, 4) gives 0.0736
  adjusted <- recalc_v_from_chisq(chi2 = 6.67, n = 65, n_rows = 3, n_cols = 4, v = 0.07,
                                  chi2_digits = 2, v_digits = 2)
  expect_equal(adjusted$verdict, "consistent but niche choices")
  two <- matrix(c(12, 5, 6, 14), 2)
  yates <- chisq.test(two)$statistic[[1]]
  v <- sqrt(chisq.test(two, correct = FALSE)$statistic[[1]] / sum(two))
  args <- list(chi2 = round(yates, 2), n = sum(two), v = -round(v, 2), chi2_digits = 2,
               v_digits = 2)
  expect_equal(do.call(recalc_v_from_chisq, args)$verdict, "not judged")
  expect_false(do.call(recalc_v_from_chisq, c(args, yates = FALSE))$consistent)
  # Yates' correction can bring chi-squared down to 0
  expect_equal(recalc_v_from_chisq(chi2 = 0, n = 55, v = 0.02, chi2_digits = 2,
                                   v_digits = 2)$verdict, "not judged")
  # V smaller than chi-squared gives cannot come from Yates' correction
  args$v <- 0.1
  expect_false(do.call(recalc_v_from_chisq, args)$consistent)
})

test_that("recalc_p_from_r agrees with cor.test()", {
  o <- cor.test(mtcars$mpg, mtcars$qsec)
  args <- list(r = o$estimate[[1]], r_digits = Inf, p = round(o$p.value, 3), p_digits = 3)
  res <- do.call(recalc_p_from_r, c(args, n = 32))
  expect_equal(res$recalculated_lower, o$p.value)
  expect_true(res$consistent)
  expect_equal(do.call(recalc_p_from_r, c(args, df = 30))$recalculated_lower, o$p.value)
  half <- args
  half$p <- round(o$p.value / 2, 3)
  expect_equal(do.call(recalc_p_from_r, c(half, n = 32))$verdict,
               "inconsistent, fits if one-tailed")
  expect_true(do.call(recalc_p_from_r,
                      c(half, n = 32, alternative = "one.sided"))$consistent)
  off <- recalc_p_from_r(r = 0.18, n = 50, r_digits = 2, p = 0.05, p_op = "lt")
  expect_false(off$consistent)
  expect_equal(off$significance, "reversed")
  expect_equal(recalc_p_from_r(r = 0.18, n = 50, r_digits = 2, p = 0.5, p_digits = 1,
                               type = "spearman")$verdict, "not judged")
  expect_true(recalc_p_from_r(r = 1, n = 5, r_digits = 2, p = 0.001, p_op = "lt")$consistent)
  expect_error(recalc_p_from_r(r = 0.1, r_digits = 1), "`n` or `df`")
  expect_error(recalc_p_from_r(r = 0.1, r_digits = 1, n = 2), "3 or more")
})

test_that("recalc_se_from_sd checks the SE and names a swap", {
  args <- list(sd = 6.1, n = 40, se = 0.96, sd_digits = 1, se_digits = 2)
  expect_true(do.call(recalc_se_from_sd, args)$consistent)
  args$se <- 1.06
  expect_false(do.call(recalc_se_from_sd, args)$consistent)
  swapped <- recalc_se_from_sd(sd = 0.96, n = 40, se = 6.1, sd_digits = 2, se_digits = 1)
  expect_false(swapped$consistent)
  expect_match(swapped$matched_by, "swapped")
})

test_that("the new checks work in a batch and treat truncation as niche", {
  rows <- data.frame(t = c(3.02, 2.15), n = c(40, 25), d = c(0.48, 0.43))
  res <- recalc_batch(rows, recalc_paired_d, t_digits = 2, d_digits = 2)
  expect_equal(res$verdict, c("consistent", "consistent"))
  # 2.14 / 5 = 0.428, cut off to 0.42
  cut_off <- recalc_paired_d(d = 0.42, d_digits = 2, n = 25, t = 2.14, t_digits = 2,
                             hedges_correction = "none")
  expect_equal(cut_off$verdict, "consistent but niche choices")
  expect_match(cut_off$matched_by, "truncated")
})
