# Three coefficients: ordinary rounding alone fits the first two, truncation alone
# the third.
coefficients <- data.frame(
  article = "A", table = "2",
  b = c(1.0213, 2.1342, 1), se = c(0.3207, 0.7126, 0.32),
  b_digits = c(4, 4, 2), se_digits = c(4, 4, 2),
  t = c(3.19, 3.00, 3.05), t_digits = 2
)

two_groups <- function(n1, n2, m1, m2, sd1, sd2) {
  sp <- sqrt(((n1 - 1) * sd1^2 + (n2 - 1) * sd2^2) / (n1 + n2 - 2))
  data.frame(
    n1, n2, m1, m2, sd1, sd2, m_digits = 4, sd_digits = 4,
    student = (m1 - m2) / (sp * sqrt(1 / n1 + 1 / n2)),
    welch = (m1 - m2) / sqrt(sd1^2 / n1 + sd2^2 / n2),
    pooled = (m1 - m2) / sp,
    average = (m1 - m2) / sqrt((sd1^2 + sd2^2) / 2),
    glass = (m1 - m2) / sd2
  )
}
groups <- two_groups(
  n1 = c(20, 25, 30, 22), n2 = c(60, 70, 85, 50),
  m1 = c(5.2113, 6.1027, 4.3341, 5.5019), m2 = c(4.1057, 5.0021, 5.4173, 4.2239),
  sd1 = c(2.1033, 2.6171, 1.9017, 2.4129), sd2 = c(1.1091, 1.2047, 0.9153, 1.3021)
)
inputs <- c("n1", "n2", "m1", "m2", "sd1", "sd2", "m_digits", "sd_digits")

kind_of <- function(res, kind) {
  x <- recalc_sources(res, by_choice = TRUE)
  x[x$kind == kind, ]
}

test_that("a source with rounded and truncated rows is mixed, and verdicts stay", {
  plain <- recalc_batch(coefficients, recalc_t_from_b_se)
  res <- recalc_batch(coefficients, recalc_t_from_b_se, source = "table")
  bare <- res
  attr(bare, "sources") <- NULL
  expect_equal(bare, plain)
  expect_equal(res$verdict, c("consistent", "consistent", "consistent but niche choices"))

  src <- recalc_sources(res)
  expect_equal(src$verdict, "consistent but niche choices")
  expect_equal(src$uniformity, "mixed")
  expect_equal(src$mixed_in, "rounding (A1: t = b / SE)")
  one <- recalc_sources(res, by_choice = TRUE)
  expect_equal(one$choice, "rounded")
  expect_equal(one$rows_differ, list(3L))
  expect_equal(one$rows_informative, 3L)
  expect_output(print(summary(res)), "rounded fits 2 of 3 rows; row 3: truncated")
  expect_output(print(summary(res)), "It is not an error")
})

test_that("truncation throughout is uniform, and a niche choice", {
  cut <- coefficients[c(3, 3), ]
  src <- recalc_sources(
    recalc_batch(cut, recalc_t_from_b_se, source = "table")
  )
  expect_equal(src$verdict, "consistent but niche choices")
  expect_equal(src$uniformity, "uniform")
})

test_that("many articles with several rows each are grouped in one call", {
  big <- rbind(
    transform(coefficients, article = "A"),
    transform(coefficients[1:2, ], article = "B"),
    transform(coefficients[3, ], article = "C"),
    transform(coefficients[1, ], article = NA)
  )
  big <- big[c(1, 4, 2, 6, 5, 7, 3), ] # an article's rows need not be together
  res <- recalc_batch(big, recalc_t_from_b_se, source = "article")
  src <- recalc_sources(res)
  expect_equal(src$article, c("A", "B", "C"))
  expect_equal(src$rows, c(3L, 2L, 1L))
  expect_equal(src$uniformity, c("mixed", "uniform", "not compared"))
  expect_equal(kind_of(res, "rounding (A1: t = b / SE)")$rows_differ[[1]], 7L)

  big$table <- c("1", "1", "1", "1", "1", "1", "2")
  finer <- recalc_sources(
    recalc_batch(big, recalc_t_from_b_se, source = c("article", "table"))
  )
  expect_equal(finer$article, c("A", "B", "C", "A"))
  expect_equal(finer$table, c("1", "1", "1", "2"))
  expect_false("mixed" %in% finer$uniformity)
})

test_that("inconsistent rows are counted and left out of the comparison", {
  bad <- coefficients[c(1, 2, 2), ]
  bad$t[3] <- 9
  src <- recalc_sources(recalc_batch(bad, recalc_t_from_b_se, source = "table"))
  expect_equal(src$verdict, "inconsistent")
  expect_equal(src$inconsistent, 1L)
  expect_equal(src$uniformity, "uniform")
  bad$t <- 9
  src <- recalc_sources(recalc_batch(bad, recalc_t_from_b_se, source = "table"))
  expect_equal(src$uniformity, "not compared")
})

test_that("a choice that the user set is not compared", {
  set <- transform(coefficients, rounding = c("up", "up", "trunc"))
  src <- recalc_sources(recalc_batch(set, recalc_t_from_b_se, source = "table"))
  expect_equal(src$verdict, "consistent")
  expect_equal(src$uniformity, "not compared")

  x <- groups[inputs]
  x$t <- round(c(groups$student[1:2], groups$welch[3:4]), 2)
  expect_error(recalc_batch(x, recalc_independent_t_p, source = "article"),
               "`source` must be the name")
  x$article <- "A"
  res <- recalc_batch(x, recalc_independent_t_p, source = "article", t_digits = 2,
                      p_methods = c("student_t", "welch_t"))
  expect_false("test" %in% recalc_sources(res, by_choice = TRUE)$kind)
})

test_that("Student's and Welch's tests in one source are mixed", {
  x <- cbind(article = "A", groups[inputs])
  x$t <- round(groups$student, 2)
  check <- function(x) {
    recalc_batch(x, recalc_independent_t_p, source = "article", t_digits = 2)
  }
  expect_equal(kind_of(check(x), "test")$uniformity, "uniform")
  x$t[4] <- round(groups$welch[4], 2)
  res <- check(x)
  expect_equal(recalc_sources(res)$verdict, "consistent")
  expect_equal(recalc_sources(res)$uniformity, "mixed")
  expect_equal(kind_of(res, "test")$rows_differ[[1]], 4L)
  expect_match(kind_of(res, "test")$note, "row 4: Welch's t")
})

test_that("the formula for d is compared, with niche and standard ones apart", {
  x <- cbind(article = "A", groups[inputs])
  check <- function(d) {
    x$d <- round(d, 2)
    recalc_batch(x, recalc_independent_t_d, source = "article", d_digits = 2)
  }
  same <- check(groups$glass)
  expect_equal(recalc_sources(same)$verdict, "consistent but niche choices")
  expect_equal(recalc_sources(same)$uniformity, "uniform")
  expect_match(kind_of(same, "formula")$choice, "Glass's delta, SD of group 2")

  one <- check(c(groups$pooled[1:3], groups$glass[4]))
  expect_equal(recalc_sources(one)$verdict, "consistent but niche choices")
  expect_equal(recalc_sources(one)$uniformity, "mixed")
  expect_equal(kind_of(one, "formula")$rows_differ[[1]], 4L)

  standard <- check(c(groups$pooled[1:2], groups$average[3:4]))
  expect_equal(recalc_sources(standard)$verdict, "consistent")
  expect_equal(recalc_sources(standard)$uniformity, "mixed")
})

test_that("signs: always, never or without a sign are each one convention", {
  x <- cbind(article = "A", groups[inputs])
  sign_of <- function(t) {
    x$t <- round(t, 2)
    res <- recalc_batch(x, recalc_independent_t_p, source = "article", t_digits = 2)
    expect_true(all(res$consistent[res$check == "t-test: t"]))
    kind_of(res, "sign (t-test: t)")
  }
  # row 3 has the lower mean in group 1
  expect_equal(sign_of(groups$student)$uniformity, "uniform")
  expect_equal(sign_of(-groups$student)$uniformity, "uniform")
  expect_equal(sign_of(abs(groups$student))$uniformity, "uniform")
  expect_equal(sign_of(abs(groups$student))$choice, "printed without a sign")
  mixed <- sign_of(groups$student * c(1, -1, 1, 1))
  expect_equal(mixed$uniformity, "mixed")
  expect_equal(mixed$rows_differ[[1]], 2L)
})

test_that("a difference whose sign is open does not count", {
  x <- cbind(article = "A", groups[inputs])
  x$m1[1] <- x$m2[1] <- 4.1
  x$m_digits[1] <- 1
  x$t <- c(-0.02, round(groups$student[-1], 2))
  res <- recalc_batch(x, recalc_independent_t_p, source = "article", t_digits = 2)
  expect_equal(kind_of(res, "sign (t-test: t)")$rows_compared, 3L)
})

test_that("Yates for 2x2 tables does not clash with a larger table", {
  counts <- list(matrix(c(12, 5, 7, 16), 2), matrix(c(12, 5, 7, 16, 9, 9), 2),
                 matrix(c(20, 11, 8, 19), 2))
  p <- vapply(counts, function(x) stats::chisq.test(x)$p.value, numeric(1))
  data <- tibble::tibble(article = "A", counts = counts, p = round(p, 4))
  res <- suppressMessages(
    recalc_batch(data, recalc_chisq, source = "article", p_digits = 4)
  )
  expect_true(all(res$consistent))
  test <- kind_of(res, "test")
  expect_equal(test$uniformity, "uniform")
  expect_match(test$choice, "Yates")

  data$p[3] <- round(stats::chisq.test(counts[[3]], correct = FALSE)$p.value, 4)
  res <- suppressMessages(
    recalc_batch(data, recalc_chisq, source = "article", p_digits = 4)
  )
  expect_equal(kind_of(res, "test")$uniformity, "mixed")
})

test_that("one niche choice for all rows is noted, but standard ones come first", {
  item <- function(id, tier) {
    data.frame(id = id, tier = tier, label = id, stringsAsFactors = FALSE)
  }
  out <- recalc:::.compare_choices(
    list(item(c("a", "x"), 1:2), item(c("b", "x"), 1:2)), 1:2
  )
  expect_equal(out$uniformity, "mixed")
  expect_match(out$note, "one niche choice fits all rows: x")
  # with a row that has no standard choice, the niche one is the explanation
  out <- recalc:::.compare_choices(
    list(item(c("a", "x"), 1:2), item("x", 2L)), 1:2
  )
  expect_equal(out$uniformity, "uniform")
  expect_equal(out$choice, "x")
})

test_that("a removed row removes the comparison, and other results have none", {
  res <- recalc_batch(coefficients, recalc_t_from_b_se, source = "table")
  expect_error(recalc_sources(res[1:2, ]), "no comparison of sources")
  expect_null(summary(res[1:2, ])$sources)
  expect_error(recalc_sources(recalc_batch(coefficients, recalc_t_from_b_se)),
               "no comparison of sources")
})

test_that("rows that fail do not stop the comparison", {
  bad <- coefficients
  bad$se[2] <- -1
  res <- recalc_batch(bad, recalc_t_from_b_se, source = "table")
  expect_false(is.na(res$error[2]))
  expect_equal(recalc_sources(res)$uniformity, "mixed")
  expect_false(recalc:::.recording$on)
  expect_false(".fits" %in% names(recalc_t_from_b_se(
    b = 1, se = 0.32, t = 3.05, b_digits = 2, se_digits = 2, t_digits = 2
  )))
})

test_that("a truncated value says if another in its check fits only when rounded", {
  # p is rounded from .0679...; d is cut off
  args <- list(
    m1 = 10.1213, m2 = 8.8564, sd1 = 3.4311, sd2 = 3.0972, n1 = 50, n2 = 50,
    m_digits = 4, sd_digits = 4
  )
  t <- (args$m1 - args$m2) / sqrt((args$sd1^2 + args$sd2^2) / 50)
  p <- 2 * stats::pt(-t, 98)
  d <- t * sqrt(2 / 50)
  skip_if_not(round(p, 3) > p && round(d, 2) > d)
  res <- do.call(recalc_independent_t, c(args, list(
    p = round(p, 3), p_digits = 3, d = trunc(d * 100) / 100, d_digits = 2,
    d_formulas = "pooled_df", hedges_correction = "none"
  )))
  row <- res[res$check == "t-test: d", ]
  expect_equal(row$verdict, "consistent but niche choices")
  expect_match(row$matched_by, "but \"t-test: p\" fits only if rounded", fixed = TRUE)
})

test_that("a data column called fits is kept", {
  data <- transform(coefficients, fits = 1:3)
  res <- recalc_batch(data, recalc_t_from_b_se, source = "table")
  expect_equal(res$fits, 1:3)
  expect_equal(recalc_sources(res)$uniformity, "mixed")
})
