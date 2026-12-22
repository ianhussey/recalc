row_of <- function(res, text) res[grepl(text, res$check, fixed = TRUE), ]

# One-way ANOVA -------------------------------------------------------------------

test_that("recalc_oneway_anova reproduces aov() and oneway.test()", {
  y <- PlantGrowth$weight
  g <- PlantGrowth$group
  stats <- function(f) as.numeric(tapply(y, g, f))
  args <- list(m = stats(mean), sd = stats(sd), n = stats(length),
               m_digits = Inf, sd_digits = Inf)
  classic <- oneway.test(y ~ g, var.equal = TRUE)
  welch <- oneway.test(y ~ g)
  for (test in list(list("classic_f", classic), list("welch_f", welch))) {
    res <- do.call(recalc_oneway_anova, c(args, p_methods = test[[1]], df2 = 27,
                                          df2_digits = 0))
    expect_equal(row_of(res, ": F")$recalculated_lower, test[[2]]$statistic[[1]])
    expect_equal(row_of(res, ": p")$recalculated_upper, test[[2]]$p.value)
    expect_equal(row_of(res, "df2")$recalculated_lower, test[[2]]$parameter[[2]])
  }
  ss <- summary(aov(y ~ g))[[1]][["Sum Sq"]]
  res <- do.call(recalc_oneway_anova, c(args, eta2 = 0.26, eta2_digits = 2))
  expect_equal(row_of(res, "eta")$recalculated_lower, ss[1] / sum(ss))
  expect_true(row_of(res, "eta")$consistent)
})

test_that("recalc_oneway_anova catches errors and names readings", {
  args <- list(m = c(5.21, 4.87, 6.02), sd = c(1.32, 1.18, 1.41), n = c(30, 32, 29),
               m_digits = 2, sd_digits = 2)
  ok <- do.call(recalc_oneway_anova, c(args, f = 6.08, f_digits = 2, p = 0.003,
                                       p_digits = 3))
  expect_true(all(ok$consistent))
  expect_equal(nrow(ok), 3L)
  bad <- do.call(recalc_oneway_anova, c(args, f = 8.31, f_digits = 2))
  expect_false(row_of(bad, ": F")$consistent)
  expect_gt(row_of(bad, ": F")$last_digits_off, 100)
  # F = 6.05 and p = .005 are each possible, but p from this F is .003
  apart <- do.call(recalc_oneway_anova, c(args, f = 6.30, f_digits = 2, p = 0.005,
                                          p_digits = 3))
  expect_equal(apart$consistent, c(TRUE, TRUE, FALSE))
  expect_output(print(summary(apart)), "each is possible, but not all together")
  se <- args
  se$sd <- round(args$sd / sqrt(args$n), 3)
  se$sd_digits <- 3
  as_se <- do.call(recalc_oneway_anova, c(se, f = 6.08, f_digits = 2))
  expect_equal(row_of(as_se, ": F")$verdict, "inconsistent, fits if SE")
  expect_false(row_of(as_se, ": F")$consistent)
})

test_that("recalc_oneway_anova checks its inputs", {
  expect_error(recalc_oneway_anova(1:3, c(1, 1), c(9, 9, 9), 0, 0), "same length")
  expect_error(recalc_oneway_anova(1, 1, 9, 0, 0), "At least 2 groups")
  expect_error(recalc_oneway_anova(1:2, c(1, 1), c(9, 1), 0, 0), "2 or more")
  expect_error(recalc_oneway_anova(1:2, c(1, 1), c(9, 9), 0, 0, f = 2), "f_digits")
})

# Estimate, CI and p --------------------------------------------------------------

test_that("recalc_estimate_ci_p reproduces a t interval, either sign", {
  o <- t.test(sleep$extra[1:10])
  args <- list(ci = as.numeric(o$conf.int), p = o$p.value, scale = "linear", df = 9,
               estimate_digits = Inf, ci_digits = Inf, p_digits = Inf)
  res <- do.call(recalc_estimate_ci_p, c(args, estimate = o$estimate[[1]]))
  expect_true(all(res$consistent))
  expect_equal(row_of(res, "p from")$recalculated_lower, o$p.value)
  other <- do.call(recalc_estimate_ci_p, c(args, estimate = -o$estimate[[1]]))
  expect_true(all(other$consistent))
  expect_match(other$matched_by[1], "opposite sign")
})

test_that("a limit that lost its minus sign is caught", {
  # 10.1371/journal.pone.0300014, before its correction
  res <- recalc_estimate_ci_p(0.53, c(0.47, 1.54), 0.286, "linear", df = 31,
                              estimate_digits = 2, ci_digits = 2, p_digits = 4)
  expect_false(row_of(res, "centre")$consistent)
  fixed <- recalc_estimate_ci_p(0.53, c(-0.47, 1.54), 0.286, "linear", df = 31,
                                estimate_digits = 2, ci_digits = 2, p_digits = 4)
  expect_true(all(fixed$consistent))
})

test_that("a ratio is judged on its centre and p only for a Wald interval", {
  args <- list(estimate = 1.62, ci = c(1.10, 2.61), p = 0.040, scale = "log",
               estimate_digits = 2, ci_digits = 2, p_digits = 3)
  open <- do.call(recalc_estimate_ci_p, args)
  expect_true(open$consistent[1])
  expect_equal(open$consistent[2], NA)
  expect_equal(open$verdict[2], "not judged")
  expect_match(summary(open)$verdict, "2 not judged")
  wald <- do.call(recalc_estimate_ci_p, c(args, ci_method = "wald"))
  expect_false(wald$consistent[2])
  other <- do.call(recalc_estimate_ci_p, c(args, ci_method = "other"))
  expect_equal(nrow(other), 1L)
  # outside its own interval, whatever the method
  out <- recalc_estimate_ci_p(0.147, c(0.280, 0.516), scale = "linear", df = Inf,
                              estimate_digits = 3, ci_digits = 3, ci_method = "other")
  expect_false(out$consistent)
})

test_that("recalc_estimate_ci_p takes a range of df, and p without an estimate", {
  o <- t.test(sleep$extra[1:10])
  args <- list(ci = round(as.numeric(o$conf.int), 3), p = round(o$p.value, 3),
               scale = "linear", ci_digits = 3, p_digits = 3)
  expect_true(do.call(recalc_estimate_ci_p, c(args, df = 9))$consistent)
  expect_true(do.call(recalc_estimate_ci_p, c(args, list(df = c(5, 30))))$consistent)
  expect_false(do.call(recalc_estimate_ci_p, c(args, df = Inf))$consistent)
  expect_error(do.call(recalc_estimate_ci_p, args), "`df` is required")
  expect_error(recalc_estimate_ci_p(1, c(0, 2)), "`scale` is required")
  expect_error(recalc_estimate_ci_p(-1, c(0, 2), scale = "log", estimate_digits = 0,
                                    ci_digits = 0), "cannot be negative")
})

# Paired t-test -------------------------------------------------------------------

test_that("recalc_paired_t reproduces t.test(paired = TRUE) and its r", {
  a <- sleep$extra[1:10]
  b <- sleep$extra[11:20]
  o <- t.test(a, b, paired = TRUE)
  args <- list(m1 = mean(a), m2 = mean(b), sd1 = sd(a), sd2 = sd(b), n = 10,
               m_digits = Inf, sd_digits = Inf, t = o$statistic[[1]], t_digits = Inf)
  res <- do.call(recalc_paired_t, args)
  r <- row_of(res, "implied")
  expect_equal(r$recalculated_lower, cor(a, b))
  expect_equal(r$recalculated_upper, cor(a, b))
  expect_equal(r$consistent, NA)
  known <- do.call(recalc_paired_t, c(args, r = cor(a, b), r_digits = Inf, p = o$p.value,
                                      p_digits = Inf, sd_diff = sd(a - b),
                                      sd_diff_digits = Inf))
  expect_true(all(known$consistent))
  expect_equal(row_of(known, ": p")$recalculated_lower, o$p.value)
  change <- recalc_paired_t(m_diff = 1.58, sd_diff = 1.23, n = 10, m_diff_digits = 2,
                            sd_diff_digits = 2, t = -4.06, t_digits = 2)
  expect_true(change$consistent)
  expect_match(change$matched_by, "opposite sign")
})

paired <- list(
  m1 = 24.7, m2 = 21.9, sd1 = 6.1, sd2 = 6.8, n = 40, m_digits = 1, sd_digits = 1,
  t = 3.02, t_digits = 2, p = 0.004, p_digits = 3
)

test_that("the user's correlations decide the verdict of a paired t-test", {
  run <- function(...) do.call(recalc_paired_t, c(paired, list(...)))
  expect_false(any(run()$consistent %in% FALSE))
  # the values imply an r of .55 to .63
  expect_true(all(run(r_range = c(0.4, 0.8))$consistent))
  expect_equal(run(r_range = c(0.4, 0.8))$verdict[1], "consistent")
  expect_false(run(r_range = c(0.7, 0.9))$consistent[1])
  expect_true(all(run(r = 0.59, r_digits = 2)$consistent))
  expect_false(run(r = 0.75, r_digits = 2)$consistent[1])
  # r = .6 with one decimal covers .55 to .65
  expect_true(all(run(r = 0.6, r_digits = 1)$consistent))
  expect_error(run(r = 0.59), "r_digits")
  expect_error(run(r = 0.59, r_digits = 2, r_range = c(0, 1)), "not both")
  expect_error(run(r_range = c(0.9, 0.7)), "r_range")
})

test_that("a t that no correlation gives is inconsistent", {
  low <- paired
  low$t <- 1.10
  low$p <- NULL
  res <- do.call(recalc_paired_t, low)
  expect_false(res$consistent[1])
  expect_equal(res$consistent[2], NA)
  # p = .000 with t = 0.17
  apart <- recalc_paired_t(1.07, 1.06, 0.92, 0.83, 374, 2, 2, t = 0.169, t_digits = 3,
                           p = 0, p_digits = 3)
  expect_equal(apart$consistent, c(TRUE, TRUE, FALSE, NA))
})

test_that("direction, batches and sources work with the paired t-test", {
  turned <- paired
  turned$t <- -3.02
  expect_match(do.call(recalc_paired_t, turned)$matched_by[1], "opposite sign")
  expect_false(do.call(recalc_paired_t,
                       c(turned, direction = "m1_minus_m2"))$consistent[1])
  data <- rbind(as.data.frame(paired), as.data.frame(turned))
  data$table <- "1"
  res <- recalc_batch(data, recalc_paired_t, source = "table")
  expect_equal(recalc_sources(res)$mixed_in, "sign (paired t-test: t)")
})

# Correct results -----------------------------------------------------------------

test_that("correct ANOVAs, intervals and paired t-tests are never flagged", {
  skip_on_cran()
  set.seed(7)
  flagged <- c(anova = 0, ci = 0, paired = 0, paired_r = 0)
  bad <- function(res) any(res$consistent %in% FALSE)
  for (i in 1:60) {
    d <- sample(1:2, 1)
    n <- sample(6:50, 3)
    g <- rep(1:3, n)
    y <- rnorm(sum(n), c(4, 4.3, 4.9)[g], c(1, 1.3, 1.8)[g])
    o <- oneway.test(y ~ g, var.equal = i %% 2 == 0)
    flagged["anova"] <- flagged["anova"] + bad(recalc_oneway_anova(
      round(as.numeric(tapply(y, g, mean)), d), round(as.numeric(tapply(y, g, sd)), d),
      n, d, d, f = round(o$statistic[[1]], 2), f_digits = 2,
      p = round(o$p.value, 3), p_digits = 3
    ))
    pre <- rnorm(n[1], 5, 1.5)
    post <- runif(1) * pre + rnorm(n[1], 2)
    o <- t.test(pre, post, paired = TRUE)
    flagged["ci"] <- flagged["ci"] + bad(recalc_estimate_ci_p(
      round(o$estimate[[1]], d), round(as.numeric(o$conf.int), d), round(o$p.value, 3),
      "linear", df = n[1] - 1, estimate_digits = d, ci_digits = d, p_digits = 3
    ))
    args <- list(
      round(mean(pre), d), round(mean(post), d), round(sd(pre), d), round(sd(post), d),
      n[1], d, d, t = round(o$statistic[[1]], 2), t_digits = 2,
      p = round(o$p.value, 3), p_digits = 3
    )
    flagged["paired"] <- flagged["paired"] + bad(do.call(recalc_paired_t, args))
    flagged["paired_r"] <- flagged["paired_r"] + bad(do.call(
      recalc_paired_t, c(args, r = round(cor(pre, post), 2), r_digits = 2)
    ))
  }
  expect_equal(flagged, c(anova = 0, ci = 0, paired = 0, paired_r = 0))
})
