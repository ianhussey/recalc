# Calculations that no other test compares with an independent one. A random
# change to each of them once passed the whole test suite.

test_that("regression from correlations gives lm()'s coefficients and CIs", {
  set.seed(3)
  x <- data.frame(a = rnorm(25), b = rnorm(25, sd = 3))
  x$y <- x$a + x$b / 4 + rnorm(25)
  fit <- lm(y ~ a + b, x)
  res <- recalc_regression_from_cor_mat(
    y ~ a + b, cor(x), n = 25, sd = sapply(x, sd), conf_level = .9,
    cor_mat_digits = Inf, sd_digits = Inf
  )
  value <- function(check) res$recalculated_lower[res$check == check]
  ci <- confint(fit, level = .9)[-1, ]
  expect_equal(value("b"), unname(coef(fit)[-1]))
  expect_equal(value("b CI lower"), unname(ci[, 1]))
  expect_equal(value("b CI upper"), unname(ci[, 2]))
  expect_equal(value("p"), unname(coef(summary(fit))[-1, 4]))
})

test_that("audit_regression() gives lm()'s model p", {
  set.seed(4)
  x <- matrix(rnorm(60), 20)
  s <- summary(lm(x[, 1] ~ x[, 2:3]))
  f <- s$fstatistic
  p <- pf(f[[1]], f[[2]], f[[3]], lower.tail = FALSE)
  res <- audit_regression(n = 20, k = 2, f = f[[1]], f_digits = Inf)
  expect_equal(res$recalculated_lower, p)
  r2_check <- recalc_p_from_r2(.1, 20, 2, r2_digits = 1)$check
  res <- audit_regression(n = 20, k = 2, r2 = s$r.squared, r2_digits = Inf)
  expect_equal(res$recalculated_lower[res$check == r2_check], p)
})

test_that("indirect-effect p-values match their formulas", {
  p_of <- function(method, df = NULL, tails = 2) {
    q <- function(p) {
      if (is.null(df)) qnorm(1 - p / tails) else qt(1 - p / tails, df)
    }
    sa <- .3 / q(.02)
    sb <- .4 / q(.03)
    v <- .4^2 * sa^2 + .3^2 * sb^2 + c(sobel = 0, aroian = 1, goodman = -1)[[method]] *
      sa^2 * sb^2
    z <- .12 / sqrt(v)
    2 * if (is.null(df)) pnorm(-z) else pt(-z, df)
  }
  got <- function(...) {
    res <- recalc_mediation_p(a = .3, p_a = .02, b = .4, p_b = .03,
                              a_digits = Inf, p_a_digits = Inf, b_digits = Inf,
                              p_b_digits = Inf, ...)
    multiverse(res)$p_results
  }
  two <- got(df_t = 30)
  for (method in c("sobel", "aroian", "goodman")) {
    now <- two[two$method == method, ]
    expect_equal(sort(now$recalculated_lower),
                 sort(c(p_of(method), p_of(method, 30))))
  }
  one <- got(alternative = "one.sided", method = "goodman")
  expect_equal(one$recalculated_lower, p_of("goodman", tails = 1))
})

test_that("both limits of a Wald CI for d match the formula", {
  res <- recalc_independent_t_d(5, 4, 2, 2, 20, 30, m_digits = 0, sd_digits = 0,
                                hedges_correction = "none",
                                d_formulas = "pooled_df", ci_methods = "wald_z",
                                se_formulas = "hedges_olkin")
  all <- multiverse(res)$d_results
  now <- all[all$input_adj_stats ==
               "m1:reported|m2:reported|sd1:reported|sd2:reported", ]
  half <- qnorm(.975) * sqrt(50 / 600 + .5^2 / 100)
  expect_equal(now$ci_lower_unrounded, .5 - half)
  expect_equal(now$ci_upper_unrounded, .5 + half)
})

test_that("the doubled mid-p and a table from proportions are right", {
  tab <- matrix(c(12, 8, 6, 24), 2, byrow = TRUE)
  prob <- dhyper(0:18, 20, 30, 18)
  tails <- c(sum(prob[0:18 < 12]), sum(prob[0:18 > 12])) + prob[13] / 2
  p_of <- function(...) {
    out <- multiverse(recalc_chisq(...))$p_results
    out <- out[!duplicated(out$method), ] # the z-test has two readings
    out[order(out$method), ]
  }
  counts <- p_of(tab, p_methods = c("pearson", "fisher_midp"))
  expect_equal(counts$p_unrounded[counts$method == "fisher_midp"],
               2 * min(tails))
  props <- p_of(prop1 = .6, prop2 = .2, n1 = 20, n2 = 30, prop_digits = 2,
                p_methods = c("pearson", "fisher_midp"))
  expect_equal(props$p_unrounded, counts$p_unrounded)
})

test_that("mid-p limits of an odds ratio leave alpha / 2 in each tail", {
  tab <- matrix(c(12, 8, 6, 24), 2, byrow = TRUE)
  ci <- multiverse(recalc_oddsratio(tab, conf_level = .9))$or_ci_method_intervals
  ci <- ci[ci$method == "midp_exact|as_is|cc:none", ]
  tail_at <- function(or, beyond) {
    k <- 0:18
    w <- dhyper(k, 20, 30, 18) * or^k
    w <- w / sum(w)
    sum(w[beyond(k, 12)]) + w[k == 12] / 2
  }
  expect_equal(tail_at(ci$ci_lower_min, `>`), .05, tolerance = 1e-4)
  expect_equal(tail_at(ci$ci_upper_min, `<`), .05, tolerance = 1e-4)
})
