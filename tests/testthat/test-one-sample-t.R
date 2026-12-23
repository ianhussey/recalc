# One-sample t-test ---------------------------------------------------------------

row_of <- function(res, pattern) res[grepl(pattern, res$check, fixed = TRUE), ]
ratings <- list(m = 4.52, sd = 1.31, n = 48, mu = 4, m_digits = 2, sd_digits = 2)
one_sample <- function(...) do.call(recalc_one_sample_t, utils::modifyList(ratings, list(...)))

test_that("recalc_one_sample_t reproduces t.test(mu = ) and d", {
  x <- sleep$extra[1:10]
  for (mu in c(0, -0.4, 2.1)) {
    o <- t.test(x, mu = mu)
    d <- (mean(x) - mu) / sd(x)
    res <- recalc_one_sample_t(
      m = mean(x), sd = sd(x), n = 10, mu = mu, m_digits = Inf, sd_digits = Inf,
      t = o$statistic[[1]], t_digits = Inf, p = o$p.value, p_digits = Inf,
      d = d, d_digits = Inf, hedges_correction = "none", direction = "m_minus_mu"
    )
    expect_equal(nrow(res), 4)
    expect_true(all(res$consistent))
    expect_equal(row_of(res, ": t")$recalculated_lower[1], o$statistic[[1]])
    expect_equal(row_of(res, ": p")$recalculated_upper, o$p.value)
    expect_match(row_of(res, ": d")$matched_by, "sample SD")
    one <- t.test(x, mu = mu, alternative = "greater")$p.value
    expect_true(recalc_one_sample_t(
      mean(x), sd(x), 10, mu, Inf, Inf, p = one, p_digits = Inf,
      alternative = "one.sided"
    )$consistent)
  }
})

test_that("recalc_one_sample_t names the reading that each value needs", {
  ok <- one_sample(t = 2.75, t_digits = 2, p = 0.008, p_digits = 3, d = 0.40, d_digits = 2)
  expect_equal(ok$verdict[1:3], rep("consistent", 3))
  expect_true(ok$consistent[4])
  expect_false(any(grepl("paired", ok$check)))
  # wrong values
  bad <- one_sample(t = 2.95, t_digits = 2, p = 0.02, p_digits = 2, d = 0.55, d_digits = 2)
  expect_equal(bad$verdict, rep("inconsistent", 3))
  # Hedges' g, exact: 0.3906
  expect_match(one_sample(d = 0.391, d_digits = 3, sd = 1.31, sd_digits = Inf,
                          m_digits = Inf)$matched_by, "Hedges")
  expect_false(one_sample(d = 0.391, d_digits = 3, sd_digits = Inf, m_digits = Inf,
                          hedges_correction = "none")$consistent)
  # t / sqrt(n - 1) is d with N as divisor of the variance: 0.4011
  n_only <- one_sample(d = 0.4011, d_digits = 4, sd_digits = Inf, m_digits = Inf)
  expect_equal(n_only$verdict, "consistent but niche choices")
  # one-tailed p
  expect_equal(one_sample(p = 0.004, p_digits = 3)$verdict,
               "inconsistent, fits if one-tailed")
  # the SD was an SE: SD = 1.31 * sqrt(48) = 9.08
  se <- one_sample(t = 0.40, t_digits = 2, d = 0.057, d_digits = 3)
  expect_equal(se$verdict, rep("inconsistent, fits if SE", 2))
  expect_match(se$matched_by, "if the SD were an SE")
})

test_that("the sign of t and d is free unless a direction is given", {
  turned <- one_sample(t = -2.75, t_digits = 2, d = -0.40, d_digits = 2)
  expect_true(all(turned$consistent))
  expect_match(turned$matched_by[1:2], "opposite sign (mu - M)", fixed = TRUE)
  expect_equal(summary(turned)$counts[["opposite_sign"]], 2)
  given <- function(direction) {
    one_sample(t = -2.75, t_digits = 2, d = -0.40, d_digits = 2,
               direction = direction)$consistent
  }
  expect_equal(given("m_minus_mu"), c(FALSE, FALSE))
  expect_equal(given("mu_minus_m"), c(TRUE, TRUE, TRUE))
})

test_that("t, p and d have to come from one mean and SD", {
  # with few decimals each of these is possible, but p = .02 needs t = 2.4
  wide <- list(m = 4.5, sd = 1.3, m_digits = 1, sd_digits = 1)
  run <- function(...) do.call(one_sample, c(wide, list(...)))
  apart <- run(t = 2.8, t_digits = 1, p = 0.02, p_digits = 2)
  expect_equal(apart$consistent, c(TRUE, TRUE, FALSE))
  apart <- run(t = 2.8, t_digits = 1, d = 0.35, d_digits = 2)
  expect_equal(apart$consistent, c(TRUE, TRUE, FALSE))
  # an exact match with the printed, rounded t is fine
  fits <- run(t = 2.8, t_digits = 1, p = 0.0074, p_digits = 4)
  expect_true(all(fits$consistent))
})

test_that("a truncated mean below the test value is handled", {
  # 3.459 truncated to 3.4: the difference from 4 is smaller than 0.6, not larger
  t <- (3.459 - 4) / 1.2 * sqrt(400)
  args <- list(m = 3.4, sd = 1.2, n = 400, mu = 4, m_digits = 1, sd_digits = Inf,
               t = trunc(t * 100) / 100, t_digits = 2)
  expect_equal(do.call(recalc_one_sample_t, args)$verdict, "consistent but niche choices")
  expect_equal(do.call(recalc_one_sample_t, c(args, rounding = "trunc"))$verdict,
               "consistent")
})

test_that("recalc_one_sample_t checks its inputs, and mu can be rounded", {
  expect_error(one_sample(), "at least one of")
  expect_error(one_sample(t = 2.75), "t_digits")
  expect_error(one_sample(d = 0.4), "d_digits")
  expect_error(one_sample(n = 1, d = 0.4, d_digits = 1), "2 or more")
  expect_error(one_sample(d = 0.4, d_digits = 1, hedges_correction = "exact_unequal"))
  expect_error(recalc_one_sample_t(4.5, 1.3, 48, m_digits = 1, sd_digits = 1, t = 2,
                                   t_digits = 1), "mu")
  expect_true(recalc_one_sample_t(5, 2, 2, 4, 0, 0, d = 0.5, d_digits = 1)$consistent)
  expect_false(one_sample(t = 2.5, t_digits = 2)$consistent)
  expect_true(one_sample(t = 2.5, t_digits = 2, mu_digits = 0)$consistent)
})

test_that("one-sample tests work in batches and sources", {
  data <- data.frame(
    table = "1", m = c(4.52, 4.52, 3.48), sd = 1.31, n = 48, mu = 4,
    t = c(2.75, -2.75, -2.75), d = c(0.40, NA, -0.40)
  )
  res <- recalc_batch(data, recalc_one_sample_t, source = "table", m_digits = 2,
                      sd_digits = 2, t_digits = 2, d_digits = 2)
  expect_true(all(res$consistent))
  expect_equal(recalc_sources(res)$mixed_in, "sign (one-sample t-test: t)")
})

test_that("correct one-sample tests are never flagged, rounded or truncated", {
  skip_on_cran()
  set.seed(11)
  flagged <- c(rounded = 0, truncated = 0)
  cut <- function(x, digits) trunc(x * 10^digits) / 10^digits
  for (i in 1:150) {
    n <- sample(3:60, 1)
    x <- rnorm(n, runif(1, 2, 6), 1.4)
    dp <- sample(1:2, 1)
    one_tailed <- i %% 4 == 0
    o <- t.test(x, mu = 4, alternative = if (one_tailed) "less" else "two.sided")
    J <- if (i %% 2 == 0) 1 else 1 - 3 / (4 * (n - 1) - 1)
    d <- J * (mean(x) - 4) / sd(x)
    for (how in names(flagged)) {
      r <- if (how == "rounded") round else cut
      res <- recalc_one_sample_t(
        r(mean(x), dp), r(sd(x), dp), n, 4, dp, dp,
        t = r(o$statistic[[1]], 2), t_digits = 2, p = r(o$p.value, 3), p_digits = 3,
        d = r(d, 2), d_digits = 2,
        alternative = if (one_tailed) "one.sided" else "two.sided"
      )
      flagged[how] <- flagged[how] + any(res$consistent %in% FALSE)
    }
  }
  expect_equal(flagged, c(rounded = 0, truncated = 0))
})
