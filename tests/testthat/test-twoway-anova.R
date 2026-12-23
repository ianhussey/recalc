row_of <- function(res, text) res[grepl(text, res$check, fixed = TRUE), ]

# Raw data for a design with the given cell sizes, and its cell statistics
two_way <- function(n, effect = 0.6) {
  a <- factor(rep(row(n), n))
  b <- factor(rep(col(n), n))
  y <- rnorm(sum(n), 5 + effect * as.integer(a) + 0.3 * as.integer(b) * as.integer(a))
  list(y = y, a = a, b = b, n = n, m = tapply(y, list(a, b), mean),
       sd = tapply(y, list(a, b), sd))
}

# Sums of squares by comparing models, independent of recalc
model_ss <- function(d) {
  rss <- function(x) sum(lm.fit(x, d$y)$residuals^2)
  x <- model.matrix(~ a * b, d[c("a", "b")], contrasts.arg = list(a = "contr.sum", b = "contr.sum"))
  term <- attr(x, "assign")
  of <- function(...) rss(x[, term %in% c(...), drop = FALSE])
  list(
    type1_rows = c(of(0) - of(0, 1), of(0, 1) - of(0, 1, 2)),
    type1_columns = c(of(0, 2) - of(0, 1, 2), of(0) - of(0, 2)),
    type2 = c(of(0, 2) - of(0, 1, 2), of(0, 1) - of(0, 1, 2)),
    type3 = c(of(0, 2, 3) - of(0, 1, 2, 3), of(0, 1, 3) - of(0, 1, 2, 3)),
    interaction = of(0, 1, 2) - of(0, 1, 2, 3), error = of(0, 1, 2, 3), total = of(0)
  )
}

test_that("recalc_twoway_anova reproduces aov() and every type of sums of squares", {
  set.seed(1)
  for (n in list(matrix(c(9, 4, 12, 6, 5, 8), 2), matrix(7, 3, 2))) {
    d <- two_way(n)
    ss <- model_ss(d)
    df <- c(nrow(n) - 1, ncol(n) - 1, (nrow(n) - 1) * (ncol(n) - 1))
    df2 <- sum(n) - length(n)
    for (type in c("type1_rows", "type1_columns", "type2", "type3")) {
      res <- recalc_twoway_anova(d$m, d$sd, n, Inf, Inf, ss_types = type)
      now <- c(ss[[type]], ss$interaction)
      f <- now / df / (ss$error / df2)
      expect_equal(row_of(res, ": F")$recalculated_lower, f)
      expect_equal(row_of(res, ": F")$recalculated_upper, f)
      expect_equal(row_of(res, ": p")$recalculated_lower,
                   pf(f, df, df2, lower.tail = FALSE))
      shares <- list(partial = now / (now + ss$error),
                     listed = now / (sum(now) + ss$error), total = now / ss$total)
      for (kind in names(shares)) {
        res <- recalc_twoway_anova(d$m, d$sd, n, Inf, Inf, ss_types = type,
                                   eta2 = c(.1, .1, .1), eta2_digits = 1,
                                   eta2_types = kind, rounding = "up_or_down")
        expect_equal(row_of(res, "eta")$recalculated_lower[1:3], shares[[kind]])
      }
    }
    o <- summary(aov(y ~ a * b, d[c("y", "a", "b")]))[[1]]
    res <- recalc_twoway_anova(d$m, d$sd, n, Inf, Inf, ss_types = "type1_rows",
                               df2 = df2, df2_digits = 0)
    expect_equal(row_of(res, ": F")$recalculated_lower, o[["F value"]][1:3])
    expect_true(row_of(res, "df2")$consistent)
  }
})

test_that("recalc_twoway_anova catches errors and names the choices", {
  args <- list(m = rbind(c(5.21, 4.87), c(6.02, 6.55)),
               sd = rbind(c(1.32, 1.18), c(1.41, 1.25)),
               n = rbind(c(30, 24), c(29, 35)), m_digits = 2, sd_digits = 2)
  # the column factor has F = 0.15 with type III, and 1.2 with columns first
  ok <- do.call(recalc_twoway_anova, c(args, list(
    f = c(26.75, 0.15, 3.18), f_digits = 2,
    p = c(.001, .70, .077), p_op = c("lt", "eq", "eq"), p_digits = c(3, 2, 3)
  )))
  expect_true(all(ok$consistent))
  expect_equal(nrow(ok), 7L)
  expect_match(row_of(ok, "F (columns)")$matched_by, "^type III")
  only <- function(type) {
    do.call(recalc_twoway_anova, c(args, list(f = c(NA, 0.15, NA), f_digits = 2,
                                              ss_types = type)))
  }
  expect_true(row_of(only("type3"), "F (columns)")$consistent)
  expect_false(row_of(only("type1_columns"), "F (columns)")$consistent)
  bad <- do.call(recalc_twoway_anova, c(args, list(f = c(26.75, 0.15, 5.18),
                                                   f_digits = 2)))
  expect_equal(row_of(bad, ": F")$consistent, c(TRUE, TRUE, FALSE))
  se <- args
  se$sd <- round(args$sd / sqrt(args$n), 3)
  se$sd_digits <- 3
  as_se <- do.call(recalc_twoway_anova, c(se, list(f = c(26.75, NA, NA),
                                                   f_digits = 2)))
  expect_equal(row_of(as_se, "F (rows)")$verdict, "inconsistent, fits if SE")
})

test_that("values of a two-way ANOVA must come from one type of sums of squares", {
  n <- matrix(c(30, 6, 8, 25), 2)
  args <- list(m = matrix(c(4.1, 5.0, 4.9, 6.2), 2), sd = matrix(1.2, 2, 2), n = n,
               m_digits = 2, sd_digits = 2)
  f_of <- function(type) {
    res <- do.call(recalc_twoway_anova, c(args, ss_types = type))
    rows <- row_of(res, ": F")
    round((rows$recalculated_lower + rows$recalculated_upper) / 2, 2)
  }
  rows_first <- f_of("type1_rows")
  columns_first <- f_of("type1_columns")
  same <- do.call(recalc_twoway_anova, c(args, list(f = rows_first, f_digits = 2)))
  expect_true(all(same$consistent, na.rm = TRUE))
  # both main effects unadjusted: no single order of the factors gives that
  both <- c(rows_first[1], columns_first[2], rows_first[3])
  res <- do.call(recalc_twoway_anova, c(args, list(f = both, f_digits = 2)))
  expect_true(all(row_of(res, ": F (")$consistent))
  expect_false(row_of(res, "one type")$consistent)
})

test_that("recalc_twoway_anova checks its inputs and names the factors", {
  m <- matrix(1:4, 2, dimnames = list(drug = c("a", "b"), sex = c("f", "m")))
  sd <- matrix(1, 2, 2)
  expect_match(recalc_twoway_anova(m, sd, 9, 0, 0)$check[1], "(drug)", fixed = TRUE)
  expect_error(recalc_twoway_anova(1:4, sd, 9, 0, 0), "matrices")
  expect_error(recalc_twoway_anova(m, sd, c(9, 9), 0, 0), "matrix like")
  expect_error(recalc_twoway_anova(m, sd, 1, 0, 0), "2 or more")
  expect_error(recalc_twoway_anova(m, sd, 9, 0, 0, f = 2, f_digits = 1), "three values")
  expect_error(recalc_twoway_anova(m, sd, 9, 0, 0, f = c(2, NA, NA)), "f_digits")
  expect_error(recalc_twoway_anova(m, sd, 9, 0, 0, ss_types = "type4"), "invalid")
})

test_that("the type of sums of squares is compared across a source", {
  n <- matrix(c(30, 6, 8, 25), 2)
  m <- matrix(c(4.1, 5.0, 4.9, 6.2), 2)
  f_of <- function(type) {
    res <- recalc_twoway_anova(m, matrix(1.2, 2, 2), n, Inf, Inf, ss_types = type)
    round(row_of(res, ": F")$recalculated_lower, 2)
  }
  d <- tibble::tibble(
    paper = c("A", "A", "B", "B"), m = list(m), sd = list(matrix(1.2, 2, 2)), n = list(n),
    f = lapply(c("type3", "type3", "type3", "type1_rows"), f_of)
  )
  res <- recalc_batch(d, recalc_twoway_anova, m_digits = 2, sd_digits = 2, f_digits = 2,
                      source = "paper")
  expect_equal(recalc_sources(res)$uniformity, c("uniform", "mixed"))
  expect_match(recalc_sources(res)$mixed_in[2], "sums of squares")
})

test_that("the range of a quadratic form is never too narrow", {
  set.seed(5)
  for (cells in list(c(2, 3), c(3, 5))) {
    n <- matrix(sample(3:30, prod(cells), TRUE), cells[1])
    m <- as.vector(round(rnorm(length(n), 3), 1))
    for (q in .twoway_forms(n)$type3) {
      range <- .quadratic_range(q, m - .05, m + .05)
      tries <- replicate(500, {
        x <- m + sample(c(-.05, .05, 0), length(m), TRUE) * runif(1)
        sum(x * (q %*% x))
      })
      expect_gte(min(tries), range[1] - 1e-9)
      expect_lte(max(tries), range[2] + 1e-9)
    }
  }
})

test_that("correct two-way ANOVAs are never flagged, rounded or truncated", {
  skip_on_cran()
  set.seed(9)
  flagged <- c(rounded = 0, truncated = 0)
  cut <- function(x, digits) trunc(x * 10^digits) / 10^digits
  for (i in 1:30) {
    n <- matrix(sample(4:30, 6, TRUE), 2)
    if (i %% 3 == 0) n[] <- n[1]
    d <- two_way(n)
    ss <- model_ss(d)
    now <- c(ss[[sample(c("type1_rows", "type1_columns", "type2", "type3"), 1)]],
             ss$interaction)
    df <- c(1, 2, 2)
    df2 <- sum(n) - 6
    f <- now / df / (ss$error / df2)
    p <- pf(f, df, df2, lower.tail = FALSE)
    for (how in names(flagged)) {
      r <- if (how == "rounded") round else cut
      res <- recalc_twoway_anova(
        r(d$m, 2), r(d$sd, 2), n, 2, 2, f = r(f, 2), f_digits = 2,
        p = r(p, 3), p_digits = 3, eta2 = r(now / (now + ss$error), 2), eta2_digits = 2
      )
      flagged[how] <- flagged[how] + any(res$consistent %in% FALSE)
    }
  }
  expect_equal(flagged, c(rounded = 0, truncated = 0))
})
