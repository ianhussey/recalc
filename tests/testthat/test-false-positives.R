# Correct results that recalc 0.22.1 and earlier called inconsistent. They were found by
# comparing recalc with effectcheck; see validation/effectcheck comparison.

wald_cc <- function(tab, add = 0.5) {
  x <- tab + add
  log_or <- log(x[1, 1] * x[2, 2] / (x[1, 2] * x[2, 1]))
  se <- sqrt(sum(1 / x))
  list(or = exp(log_or), ci = exp(log_or + c(-1, 1) * qnorm(0.975) * se),
       p = 2 * pnorm(-abs(log_or / se)))
}

test_that("an odds ratio with 0.5 added to every cell of a table without 0 is a niche choice", {
  tab <- matrix(c(12, 5, 6, 14), 2, byrow = TRUE)
  x <- wald_cc(tab)
  check <- function(...) {
    recalc_oddsratio(
      counts = tab, odds_ratio = round(x$or, 3), or_digits = 3,
      or_ci_lower = round(x$ci[1], 3), or_ci_upper = round(x$ci[2], 3),
      p = round(x$p, 5), p_digits = 5, ...
    )
  }
  open <- check()
  expect_true(all(open$consistent))
  expect_true(all(open$verdict == "consistent but niche choices"))
  expect_match(open$matched_by, "0.5 added to each cell", all = TRUE)
  # what the user sets is first tier, pass or fail
  expect_true(all(check(or_cc_apply = "always")$verdict == "consistent"))
  expect_false(any(check(or_cc_apply = "on_zero")$consistent))
  expect_false(any(check(or_cc_apply = "never")$consistent))
  # the uncorrected result is still the standard one
  plain <- wald_cc(tab, 0)
  expect_equal(
    recalc_oddsratio(counts = tab, odds_ratio = round(plain$or, 3), or_digits = 3)$verdict[1],
    "consistent"
  )
})

test_that("with a 0 in the table, the correction stays a standard choice", {
  tab <- matrix(c(0, 10, 8, 12), 2, byrow = TRUE)
  x <- wald_cc(tab)
  out <- recalc_oddsratio(
    counts = tab, odds_ratio = round(x$or, 3), or_digits = 3,
    or_ci_lower = round(x$ci[1], 3), or_ci_upper = round(x$ci[2], 3),
    p = round(x$p, 5), p_digits = 5
  )
  expect_true(all(out$verdict == "consistent"))
})

test_that("eta-squared of the interaction as a share of the listed effects depends on the type", {
  set.seed(1)
  n <- rbind(c(30, 6), c(7, 25))
  cell <- expand.grid(a = 1:2, b = 1:2)[rep(1:4, n), ]
  y <- rnorm(nrow(cell), c(5, 7, 7.5, 6.4)[rep(1:4, n)], 1.2)
  a <- factor(cell$a)
  b <- factor(cell$b)
  type3 <- drop1(lm(y ~ a * b, contrasts = list(a = "contr.sum", b = "contr.sum")), . ~ .)
  ss3 <- type3[["Sum of Sq"]][-1]
  fit1 <- anova(lm(y ~ a * b))
  rss <- fit1[["Sum Sq"]][4]
  eta2 <- c(type3 = ss3[3] / (sum(ss3) + rss), type1 = fit1[["Sum Sq"]][3] / sum(fit1[["Sum Sq"]]))
  expect_gt(abs(diff(eta2)), 0.005)
  check <- function(value, ...) {
    out <- recalc_twoway_anova(
      m = round(tapply(y, list(a, b), mean), 6), sd = round(tapply(y, list(a, b), sd), 6), n = n,
      m_digits = 6, sd_digits = 6, eta2 = c(NA, NA, round(value, 4)), eta2_digits = 4,
      eta2_types = "listed", ...
    )
    out[grepl("eta-squared (interaction)", out$check, fixed = TRUE), ]
  }
  expect_equal(check(eta2[["type3"]])$verdict, "consistent")
  expect_match(check(eta2[["type3"]])$matched_by, "type III")
  expect_equal(check(eta2[["type1"]])$verdict, "consistent")
  expect_false(check(eta2[["type3"]], ss_types = "type1_rows")$consistent)
  expect_false(check(eta2[["type3"]] + 0.003)$consistent)
})

test_that("partial eta-squared of the interaction is described without a type", {
  out <- recalc_twoway_anova(
    m = rbind(c(5.21, 4.87), c(6.02, 6.55)), sd = rbind(c(1.32, 1.18), c(1.41, 1.25)),
    n = rbind(c(30, 24), c(29, 35)), m_digits = 2, sd_digits = 2,
    f = c(NA, NA, 3.18), f_digits = 2, eta2 = c(NA, NA, 0.027), eta2_digits = 3
  )
  row <- out[grepl("eta-squared (interaction)", out$check, fixed = TRUE), ]
  expect_equal(row$verdict, "consistent")
  expect_no_match(row$matched_by, "type I")
})

test_that("partial eta-squared from F allows for rounded df", {
  # F = 2.345, df = 1.825 and 53.18 unrounded
  args <- list(f = 2.35, df_effect = 1.83, df_error = 53.18, partial_eta2 = 0.0745,
               f_digits = 2, partial_eta2_digits = 4)
  expect_false(do.call(recalc_partial_eta2_from_f, args)$consistent)
  out <- do.call(recalc_partial_eta2_from_f,
                 c(args, df_effect_digits = 2, df_error_digits = 2))
  expect_equal(out$verdict, "consistent")
  expect_lt(out$recalculated_upper - out$recalculated_lower, 0.001)
})

test_that("a CI made with z beside a p from t is a niche choice", {
  b <- 0.75
  se <- 0.58
  p <- 2 * pt(-b / se, 5)
  check <- function(p, z = qnorm(0.975), df = 5, ...) {
    out <- recalc_estimate_ci_p(
      estimate = b, ci = round(b + c(-1, 1) * z * se, 4), p = round(p, 4), scale = "linear",
      df = df, estimate_digits = 4, ci_digits = 4, p_digits = 4, ...
    )
    out[3, ]
  }
  expect_equal(check(p)$verdict, "consistent but niche choices")
  expect_match(check(p)$matched_by, "normal distribution (z) instead of t", fixed = TRUE)
  expect_equal(check(p, z = qt(0.975, 5))$verdict, "consistent")
  expect_false(check(p + 0.002)$consistent)
  # a one-tailed p still does not clear
  expect_equal(check(p / 2, z = qt(0.975, 5))$verdict, "inconsistent, fits if one-tailed")
})

test_that("a CI made with exactly 1.96 fits a coefficient with many digits", {
  check <- function(df, z, shift = 0) {
    recalc_ci_from_b_se(
      b = 3482.1, se = 1198.33, df = df,
      ci = round(3482.1 + c(-1, 1) * z * 1198.33, 2) + shift,
      b_digits = 2, se_digits = 2, ci_digits = 2
    )
  }
  for (df in c(97, Inf)) {
    expect_equal(check(df, 1.96)$verdict, rep("consistent but niche choices", 2))
    expect_match(check(df, 1.96)$matched_by, "1.96", all = TRUE)
    expect_false(all(check(df, 1.96, shift = 0.1)$consistent))
  }
  expect_equal(check(Inf, qnorm(0.975))$verdict, rep("consistent", 2))
  expect_equal(check(97, qt(0.975, 97))$verdict, rep("consistent", 2))
})

test_that("a value that truncation leaves open is not judged", {
  # phi from the uncorrected chi-squared, beside Yates' chi-squared, all cut off
  out <- recalc_v_from_chisq(chi2 = 72.24, n = 80, v = 0.97, chi2_digits = 2, v_digits = 2)
  expect_true(is.na(out$consistent))
  expect_equal(out$verdict, "not judged")
  expect_match(out$matched_by, "truncated.*Yates")
  # what the user sets is still taken as a fact
  expect_false(recalc_v_from_chisq(72.24, 80, v = 0.97, chi2_digits = 2, v_digits = 2,
                                   rounding = "up_or_down")$consistent)
  expect_false(recalc_v_from_chisq(72.24, 80, v = 0.97, chi2_digits = 2, v_digits = 2,
                                   yates = FALSE)$consistent)
})

test_that("a very small or large odds ratio does not stop the check", {
  small <- rbind(c(1, 39), c(39, 1))
  for (tab in list(small, small[2:1, ], rbind(c(3, 77), c(79, 1)))) {
    or <- tab[1, 1] * tab[2, 2] / (tab[1, 2] * tab[2, 1])
    out <- recalc_oddsratio(tab, odds_ratio = round(or, 6), or_digits = 6)
    expect_true(out$consistent[1])
  }
  # the limits are where the two-sided exact test stops rejecting
  ci <- .or_ci_baptista_pike(small, 0.05)
  expect_true(ci[1] > 0 && ci[1] < 0.00066 && ci[2] > 0.00066)
  expect_equal(.or_ci_baptista_pike(small[2:1, ], 0.05), 1 / rev(ci), tolerance = 1e-4)
})
