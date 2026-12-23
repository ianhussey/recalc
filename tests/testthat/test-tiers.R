verdict_p <- function(tab, method, software = NULL, ...) {
  mi <- multiverse(recalc_chisq(tab))$method_intervals
  p <- mi$p_min[mi$method == method]
  recalc_chisq(tab, p = round(p, 3), p_digits = 3, software = software, ...)
}
tab <- matrix(c(12, 5, 6, 14), 2, byrow = TRUE)

test_that("the table of choices covers every choice the checks make", {
  choices <- recalc_choices()
  expect_false(anyDuplicated(choices[c("quantity", "choice", "argument")]) > 0)
  has <- function(quantity, argument, x) {
    x <- unique(x[!is.na(x)])
    known <- choices$choice[
      choices$quantity %in% quantity & choices$argument == argument
    ]
    expect_true(all(x %in% known), info = paste(quantity, argument))
  }
  mv <- multiverse(recalc_independent_t(
    m1 = 10.3, m2 = 8.7, sd1 = 3.1, sd2 = 2.8, n1 = 20, n2 = 28,
    m_digits = 1, sd_digits = 1
  ))
  has("t-test p", "p_methods", mv$p_results$p_method)
  has("Cohen's d", "d_formulas", mv$d_results$d_formula)
  has("Cohen's d", "hedges_correction", mv$d_results$hedges_correction)
  has("Cohen's d CI", "ci_methods", mv$d_results$ci_method)
  has("Cohen's d CI", "se_formulas", mv$d_results$se_formula)
  mv <- multiverse(recalc_oddsratio(tab))
  has("chi-squared p", "p_methods", mv$p_results$method)
  has("odds ratio", "or_estimators", mv$or_results$estimator)
  has("odds ratio CI", "or_ci_methods", mv$or_results$ci_method)
  expect_error(recalc_choices("nonsense"), "Unknown quantity")
})

test_that("a standard choice is consistent and a niche one is qualified", {
  expect_equal(verdict_p(tab, "pearson")$verdict, "consistent")
  niche <- verdict_p(tab, "fisher_central")
  expect_equal(niche$verdict, "consistent but niche choices")
  expect_true(niche$consistent)
  expect_match(niche$matched_by, "doubled one-sided p.*OpenEpi")
  none <- recalc_chisq(tab, p = 0.5, p_digits = 3)
  expect_equal(none$verdict, "inconsistent")
  expect_true(is.na(none$matched_by))
  expect_true(is.na(recalc_chisq(tab)$verdict))
})

test_that("stated software changes the verdict only where it is known", {
  # known to print it, known not to, and not known
  expect_equal(verdict_p(tab, "fisher_central", "OpenEpi")$verdict, "consistent")
  expect_equal(verdict_p(tab, "fisher_central", "jamovi")$verdict,
               "other software only")
  expect_equal(verdict_p(tab, "fisher_central", "SPSS")$verdict,
               "consistent but niche choices")
  # a standard choice the software lacks
  expect_equal(verdict_p(tab, "yates", "Stata")$verdict, "other software only")
  # printed under another name
  expect_equal(verdict_p(tab, "n1_chisq", "SPSS")$verdict, "consistent but niche choices")
  # any of several programs will do; case does not matter
  expect_equal(verdict_p(tab, "fisher_central", c("JAMOVI", "openepi"))$verdict,
               "consistent")
  # it never changes `consistent`
  expect_true(verdict_p(tab, "yates", "Stata")$consistent)
  expect_error(recalc_chisq(tab, software = "Excel"), "must be one of")
})

test_that("software works per row in recalc_batch()", {
  papers <- tibble::tibble(
    counts = list(tab, tab, tab),
    software = c("OpenEpi", "jamovi", NA)
  )
  p <- verdict_p(tab, "fisher_central")$reported
  res <- recalc_batch(papers, recalc_chisq, p = p, p_digits = 3)
  expect_equal(res$verdict,
               c("consistent", "other software only", "consistent but niche choices"))
})

t_d <- function(...) {
  # warns that 10 is taken as 10.0000
  suppressWarnings(
    recalc_independent_t_d(m1 = 10, m2 = 8, sd1 = 3, sd2 = 2, n1 = 12, n2 = 20,
                           m_digits = 4, sd_digits = 4, d_digits = 3, ...)
  )
}

test_that("d formulas and CIs match the packages they come from", {
  # effectsize 1.0 and psych 2.6 on samples with exactly these M, SD and n
  ci <- function(formula, method, hedges = "none") {
    r <- multiverse(t_d(d_formulas = formula, ci_methods = method,
                        hedges_correction = hedges))$d_results
    r <- r[grepl("m1:reported\\|m2:reported\\|sd1:reported\\|sd2:reported",
                 r$input_adj_stats), ]
    unlist(r[1, c("d_unrounded", "ci_lower_unrounded", "ci_upper_unrounded")],
           use.names = FALSE)
  }
  expect_equal(ci("pooled_df", "nct"), c(.828079, .076259, 1.567198),
               tolerance = 1e-5)
  expect_equal(ci("simple_avg", "nct_unequal"), c(.784465, -.019581, 1.568013),
               tolerance = 1e-5)
  expect_equal(ci("glass_sd2", "nct_unequal"), c(1, -.017823, 1.994212),
               tolerance = 1e-5)
  expect_equal(ci("n_divisor", "nct"), c(.855236, .101296, 1.596125),
               tolerance = 1e-5)
  t <- 2 / (sqrt((11 * 9 + 19 * 4) / 30) * sqrt(1 / 12 + 1 / 20))
  expect_equal(ci("from_t", "nct")[1], 2 * t / sqrt(30), tolerance = 1e-6)
})

test_that("d is qualified by formula", {
  expect_equal(t_d(d = 0.828)$verdict[1], "consistent")
  expect_equal(t_d(d = 1)$verdict[1], "consistent but niche choices")
  # jamovi divides by the mean variance, SPSS does not
  expect_equal(t_d(d = 0.784, software = "jamovi")$verdict[1], "consistent")
  expect_equal(t_d(d = 0.784, software = "SPSS")$verdict[1],
               "other software only")
})

test_that("a d formula with no matching CI method keeps its point estimate", {
  res <- t_d(d = 0.828, d_formulas = "pooled_df", ci_methods = "nct_unequal")
  expect_true(res$consistent[1])
})

test_that("Glass's delta has no limit when its SD could be 0", {
  res <- recalc_independent_t_d(m1 = 5.2, m2 = 4.1, sd1 = 0, sd2 = 1.2,
                                n1 = 20, n2 = 20, m_digits = 1, sd_digits = 1,
                                d = 40, d_digits = 1, d_formulas = "glass_sd1")
  expect_true(res$consistent[1])
})

test_that("a value that fits if the SDs were SEs stays inconsistent", {
  # SEs of 0.70 and 0.63 (SDs 3.13 and 2.82) reported as SDs
  args <- list(m1 = 10.3, m2 = 8.7, sd1 = 0.70, sd2 = 0.63, n1 = 20, n2 = 20,
               m_digits = 1, sd_digits = 2, p = 0.097, p_digits = 3)
  args$include_se_sd_confusion <- FALSE
  expect_equal(do.call(recalc_independent_t_p, args)$verdict, "inconsistent")
  # looked for by default, without entering the multiverse
  args$include_se_sd_confusion <- NULL
  res <- do.call(recalc_independent_t_p, args)
  expect_false(any(grepl("se_converted", multiverse(res)$method_intervals$method)))
  args$include_se_sd_confusion <- TRUE
  expect_equal(as.data.frame(do.call(recalc_independent_t_p, args)),
               as.data.frame(res), ignore_attr = TRUE)
  expect_equal(res$verdict, "inconsistent, fits if SE")
  # the range is that of the SDs as reported
  expect_false(res$consistent)
  expect_lt(res$recalculated_upper, 0.001)
  expect_match(res$matched_by, "if the SDs were SEs")
  expect_match(.recalc_verdict(res), "1 inconsistent (1 would be consistent if", fixed = TRUE)
  expect_output(print(summary(res)), "would be consistent with Student's t (equal variances), if the SDs were SEs", fixed = TRUE)
  expect_equal(nrow(summary(res)$qualified_rows), 0)
  args$software <- "SPSS"
  expect_equal(do.call(recalc_independent_t_p, args)$verdict, "inconsistent, fits if SE")
})

test_that("SEs read as SDs do not excuse d or its CI", {
  res <- recalc_independent_t_d(
    m1 = 10.3, m2 = 8.7, sd1 = 0.70, sd2 = 0.63, n1 = 20, n2 = 20,
    m_digits = 1, sd_digits = 2, d = 0.54, d_ci_lower = -0.10,
    d_ci_upper = 1.17, d_digits = 2
  )
  expect_equal(unique(res$verdict), "inconsistent, fits if SE")
  expect_false(any(res$consistent))
  expect_true(all(res$recalculated_lower[1:3] > res$reported_upper[1:3] |
                    res$recalculated_upper[1:3] < res$reported_lower[1:3]))
  # a value that a correct choice reproduces is unaffected by the setting
  ok <- recalc_independent_t_d(
    m1 = 10.3, m2 = 8.7, sd1 = 3.1, sd2 = 2.8, n1 = 50, n2 = 48,
    m_digits = 1, sd_digits = 1, d = 0.54, d_digits = 2,
    include_se_sd_confusion = TRUE
  )
  expect_true(ok$consistent[1])
  expect_equal(ok$verdict[1], "consistent")
})

test_that("the Baptista-Pike CI matches exact2x2(tsmethod = 'minlike')", {
  ci <- .or_ci_baptista_pike(matrix(c(3, 8, 9, 4), 2), 0.05)
  expect_equal(ci, c(0.0267, 1.0615), tolerance = 1e-3)
  # an empty cell leaves one side open
  open <- .or_ci_baptista_pike(matrix(c(0, 8, 9, 4), 2), 0.05)
  expect_equal(open[1], 0)
  expect_true(is.finite(open[2]))
})

test_that("a reported p is judged once, whichever test it came from", {
  p <- verdict_p(tab, "fisher")$reported
  res <- recalc_oddsratio(tab, odds_ratio = 5.6, or_digits = 1,
                          p = p, p_digits = 3)
  expect_equal(sum(!is.na(res$consistent)), 2)
  expect_true(all(res$consistent, na.rm = TRUE))
})

test_that("mediation: Sobel is standard, Aroian niche", {
  z <- c(2.4, 2.1)
  p <- function(sign) {
    v <- 1 / z[1]^2 + 1 / z[2]^2 + sign / prod(z)^2
    round(2 * stats::pnorm(-1 / sqrt(v)), 4)
  }
  check <- function(p, ...) {
    recalc_mediation_p(
      a = .4, b = .3, p_a = round(2 * stats::pnorm(-z[1]), 6),
      p_b = round(2 * stats::pnorm(-z[2]), 6), p = p, a_digits = 3, b_digits = 3,
      p_a_digits = 6, p_b_digits = 6, p_digits = 4, ...
    )$verdict
  }
  expect_equal(check(p(0)), "consistent")
  expect_equal(check(p(1)), "consistent but niche choices")
  expect_equal(check(p(1), software = "web calculator"), "consistent")
})

test_that("checks with no analytic choice have a plain verdict", {
  ok <- recalc_t_from_b_se(b = 0.42, se = 0.15, t = 2.8, b_digits = 2,
                           se_digits = 2, t_digits = 1)
  expect_equal(ok$verdict, "consistent")
  expect_equal(
    recalc_t_from_b_se(b = 0.42, se = 0.15, t = 5, b_digits = 2,
                       se_digits = 2, t_digits = 1)$verdict,
    "inconsistent"
  )
})

test_that("Hedges' g with unequal variances is reproduced as effectsize gives it", {
  # effectsize::hedges_g(x, y, pooled_sd = FALSE) uses Welch's df
  set.seed(1)
  x <- rnorm(12, .8)
  y <- rnorm(20, 0, 2.5)
  v <- c(var(x) / 12, var(y) / 20)
  df <- sum(v)^2 / (v[1]^2 / 11 + v[2]^2 / 19)
  d <- (mean(x) - mean(y)) / sqrt((var(x) + var(y)) / 2)
  g <- d * exp(lgamma(df / 2) - log(df / 2) / 2 - lgamma((df - 1) / 2))
  res <- recalc_independent_t_d(
    m1 = round(mean(x), 5), m2 = round(mean(y), 5), sd1 = round(sd(x), 5),
    sd2 = round(sd(y), 5), n1 = 12, n2 = 20, m_digits = 5, sd_digits = 5,
    d = round(g, 4), d_digits = 4
  )
  expect_equal(res$verdict[1], "consistent but niche choices")
  expect_match(res$matched_by[1], "unequal-variance df")
})
