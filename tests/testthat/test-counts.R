# Percentages -----------------------------------------------------------------------

test_that("recalc_percentage checks a percentage and names other denominators", {
  res <- recalc_percentage(count = 23, n = 51, percent = 45.1, percent_digits = 1)
  expect_equal(res$recalculated_lower, 100 * 23 / 51)
  expect_equal(res$verdict, "consistent")
  off <- recalc_percentage(count = 23, n = 51, percent = 46.9, percent_digits = 1)
  expect_false(off$consistent)
  expect_equal(off$matched_by, "if n were 49")
  whole <- recalc_percentage(count = 23, n = 80, percent = 45, percent_digits = 0)
  # 23/51 = 45.1, 23/52 = 44.2 and 23/50 = 46
  expect_equal(whole$matched_by, "if n were 51")
  # no whole denominator gives 60.5% to 60.6% with a count of 2
  expect_true(is.na(recalc_percentage(2, 9, 60.5, 1)$matched_by))
  expect_equal(recalc_percentage(1, 9, 0, 0)$matched_by, "if n were 200 or more")
  cut_off <- recalc_percentage(count = 2, n = 3, percent = 66, percent_digits = 0)
  expect_equal(cut_off$verdict, "consistent but niche choices")
  expect_match(cut_off$matched_by, "truncated")
})

test_that("recalc_percentage handles ties, 0 and 100, and refuses wrong counts", {
  # 1/8 = 12.5 can be printed as 12 or 13
  for (percent in 12:13) {
    expect_equal(recalc_percentage(1, 8, percent, 0)$verdict, "consistent")
  }
  expect_true(recalc_percentage(0, 40, 0, 1)$consistent)
  expect_true(recalc_percentage(40, 40, 100, 0)$consistent)
  expect_false(recalc_percentage(0, 40, 3, 0)$consistent)
  expect_true(is.na(recalc_percentage(3, 40)$consistent))
  expect_error(recalc_percentage(41, 40, 100, 0), "no larger")
  expect_error(recalc_percentage(4.5, 40, 11, 0), "whole")
  expect_error(recalc_percentage(4, 40, 10), "percent_digits")
})

test_that("the denominators named are exactly those that fit", {
  set.seed(1)
  for (i in 1:40) {
    count <- sample(1:30, 1)
    percent <- round(runif(1, 1, 99), 1)
    ns <- count:4000
    values <- 100 * count / ns
    fits <- ns[values >= percent - 0.05 - 1e-9 & values <= percent + 0.05 + 1e-9]
    text <- .fitting_denominators(count, 1, c(percent - 0.05, percent + 0.05))
    expected <- if (length(fits) == 1L) {
      as.character(fits)
    } else if (length(fits) > 1L) {
      paste(min(fits), "to", max(fits))
    }
    expect_equal(text, expected)
  }
})

# Risks ----------------------------------------------------------------------------

two_groups <- list(events1 = 15, n1 = 112, events2 = 29, n2 = 108)
risks <- function(...) do.call(recalc_risks, c(two_groups, list(...)))

test_that("recalc_risks calculates each result from counts", {
  res <- risks()
  expect_equal(res$check, c("risks: risk ratio", "risks: risk difference",
                            "risks: number needed to treat"))
  expect_true(all(is.na(res$consistent)))
  exact <- risks(rr = (15 / 112) / (29 / 108), rr_digits = Inf,
                 rd = 100 * (15 / 112 - 29 / 108), rd_digits = Inf, unit = "percent",
                 nnt = 1 / (29 / 108 - 15 / 112), nnt_digits = Inf)
  expect_equal(exact$verdict, rep("consistent", 3))
  expect_equal(risks(rd = -0.135, rd_digits = 3, unit = "proportion")$verdict, "consistent")
  expect_error(risks(rd = -13.5, rd_digits = 1), "unit")
  expect_error(risks(rr = 0.5), "rr_digits")
  expect_error(risks(prop1 = 0.1, prop2 = 0.2), "events1")
  expect_error(recalc_risks(events1 = 12, n1 = 10, events2 = 1, n2 = 10), "no larger")
})

test_that("either order of the groups fits unless it is set", {
  turned <- risks(rr = 2, rr_digits = 0, rd = 13.5, rd_digits = 1, unit = "percent")
  expect_true(all(turned$consistent))
  expect_match(turned$matched_by[1], "group 2 / group 1")
  expect_match(turned$matched_by[2], "opposite sign")
  as_is <- risks(rr = 2, rr_digits = 0, rd = 13.5, rd_digits = 1, unit = "percent",
                 orientation = "as_is")
  expect_false(any(as_is$consistent))
})

test_that("an NNT may be rounded up or to the nearest number", {
  # 1 / RD = 7.43
  expect_equal(risks(nnt = 7, nnt_digits = 0)$verdict, "consistent")
  expect_match(risks(nnt = 8, nnt_digits = 0)$matched_by, "rounded up")
  expect_equal(risks(nnt = -8, nnt_digits = 0)$verdict, "consistent")
  expect_false(risks(nnt = 9, nnt_digits = 0)$consistent)
  expect_false(risks(nnt = 8.2, nnt_digits = 1)$consistent)
  expect_false(isTRUE(all.equal(
    risks(nnt = 8, nnt_digits = 0, nnt_rounding = "nearest")$verdict, "consistent"
  )))
  # equal risks have no NNT
  none <- recalc_risks(events1 = 5, n1 = 50, events2 = 5, n2 = 50, nnt = 20, nnt_digits = 0)
  expect_false(none$consistent)
  expect_error(risks(nnt = 0, nnt_digits = 0), "cannot be 0")
})

test_that("results from rounded percentages are niche unless their decimals are given", {
  # 15/112 = 13.39% and 9/105 = 8.57%: 4.82 points, but 13% - 9% = 4
  args <- list(events1 = 15, n1 = 112, events2 = 9, n2 = 105, rd = 4, rd_digits = 0,
               unit = "percent", rounding = "up_or_down")
  res <- do.call(recalc_risks, args)
  expect_equal(res$verdict, "consistent but niche choices")
  expect_match(res$matched_by, "whole percentages")
  expect_equal(do.call(recalc_risks, c(args, percent_digits = 0))$verdict, "consistent")
  expect_false(do.call(recalc_risks, c(args, percent_digits = 1))$consistent)
  # an NNT of 100 / 5 = 20 from the rounded risk difference; exactly it is 20.7
  args[c("rd", "rd_digits", "unit")] <- NULL
  nnt <- do.call(recalc_risks, c(args, nnt = 20, nnt_digits = 0))
  expect_equal(nnt$verdict, "consistent but niche choices")
  expect_match(nnt$matched_by, "risk difference in whole percentages")
})

test_that("recalc_risks works from percentages and checks the values together", {
  args <- list(prop1 = 0.13, prop2 = 0.27, n1 = 112, n2 = 108, prop_digits = 2)
  res <- do.call(recalc_risks, c(args, rr = 0.48, rr_digits = 2, rd = -14, rd_digits = 0,
                                 unit = "percent"))
  expect_equal(res$verdict, rep("consistent", 3))
  expect_match(res$check[3], "one table")
  # each fits a table, but not the same one: RR .4655 needs 14 events, RD -13.46 needs 15
  apart <- do.call(recalc_risks, c(args, rr = 0.4655, rr_digits = 4, rd = -13.46,
                                   rd_digits = 2, unit = "percent"))
  expect_equal(apart$consistent, c(TRUE, TRUE, FALSE))
  expect_error(recalc_risks(prop1 = 0.13, n1 = 5, prop2 = 0.2, n2 = 5, prop_digits = 2),
               "No whole number")
  expect_error(do.call(recalc_risks, c(args, percent_digits = 0)), "only for")
})

test_that("a group without events is tried with and without a correction", {
  empty <- function(...) recalc_risks(events1 = 0, n1 = 50, events2 = 5, n2 = 50, ...)
  expect_true(empty(rr = 0, rr_digits = 2)$consistent)
  expect_match(empty(rr = 0.09, rr_digits = 2)$matched_by, "0.5 added")
  expect_false(empty(rr = 0.09, rr_digits = 2, zero_cells = "none")$consistent)
  # nobody in group 2: no risk ratio, and no error
  res <- recalc_risks(events1 = 0, n1 = 50, events2 = 0, n2 = 50, rr = 1, rr_digits = 1)
  expect_true(res$consistent)
  expect_false(recalc_risks(0, 50, 0, 50, rr = 2, rr_digits = 1)$consistent)
  # without the correction there is nothing to compare with
  expect_equal(recalc_risks(0, 50, 0, 50, rr = 2, rr_digits = 1,
                            zero_cells = "none")$verdict, "not judged")
})

test_that("other results from the same counts are named but do not clear a value", {
  odds <- risks(rr = 0.42, rr_digits = 2)
  expect_false(odds$consistent)
  expect_equal(odds$matched_by, "would fit the odds ratio")
  relative <- risks(rd = 50, rd_digits = 0, unit = "percent")
  expect_equal(relative$matched_by, "would fit the relative risk reduction")
})

test_that("correct risk results are never inconsistent", {
  set.seed(3)
  half_up <- function(x, digits) sign(x) * floor(abs(x) * 10^digits + 0.5 + 1e-9) / 10^digits
  for (i in 1:25) {
    n <- sample(10:200, 2)
    e <- c(sample(1:(n[1] - 1), 1), sample(1:(n[2] - 1), 1))
    p <- e / n
    if (p[1] == p[2]) next
    values <- list(rr = half_up(p[1] / p[2], 2), rr_digits = 2,
                   rd = half_up(100 * (p[1] - p[2]), 1), rd_digits = 1, unit = "percent",
                   nnt = ceiling(1 / abs(p[1] - p[2]) - 1e-9), nnt_digits = 0)
    from <- list(
      list(events1 = e[1], n1 = n[1], events2 = e[2], n2 = n[2]),
      list(prop1 = half_up(p[1], 2), n1 = n[1], prop2 = half_up(p[2], 2), n2 = n[2],
           prop_digits = 2)
    )
    for (x in from) {
      expect_true(all(do.call(recalc_risks, c(x, values))$verdict == "consistent"))
    }
  }
})

# Diagnostic accuracy ----------------------------------------------------------------

test_that("recalc_diagnostic_accuracy checks the four measures", {
  table <- list(tp = 45, fn = 7, fp = 12, tn = 88)
  check <- function(...) do.call(recalc_diagnostic_accuracy, c(table, list(...)))
  expect_equal(check()$recalculated_lower, 100 * c(45 / 52, 88 / 100, 45 / 57, 88 / 95))
  expect_true(check(sensitivity = 0.87, sensitivity_digits = 2, unit = "proportion")$consistent)
  swapped <- check(sensitivity = 78.9, sensitivity_digits = 1, unit = "percent")
  expect_false(swapped$consistent)
  expect_equal(swapped$matched_by, "would fit PPV")
  expect_error(check(ppv = 78.9, ppv_digits = 1), "unit")
  expect_error(check(ppv = 78.9, unit = "percent"), "ppv_digits")
  # nobody tested positive
  expect_true(is.na(recalc_diagnostic_accuracy(
    tp = 0, fn = 5, fp = 0, tn = 9, ppv = 0, ppv_digits = 0, unit = "percent"
  )$consistent))
})

# Kappa ----------------------------------------------------------------------------

test_that("recalc_kappa agrees with the usual formula for each kind of weights", {
  tab <- matrix(c(10, 3, 1, 2, 8, 4, 0, 3, 9), 3, byrow = TRUE)
  p <- tab / sum(tab)
  steps <- abs(outer(1:3, 1:3, `-`)) / 2
  weights <- list(unweighted = diag(3), linear = 1 - steps, quadratic = 1 - steps^2)
  for (kind in names(weights)) {
    w <- weights[[kind]]
    expected <- outer(rowSums(p), colSums(p))
    kappa <- (sum(w * p) - sum(w * expected)) / (1 - sum(w * expected))
    res <- recalc_kappa(tab, weights = kind)
    expect_equal(res$recalculated_lower, kappa, info = kind)
    expect_equal(res$recalculated_upper, kappa, info = kind)
    args <- list(counts = tab, kappa = round(kappa, 3), kappa_digits = 3)
    expect_equal(do.call(recalc_kappa, args)$verdict,
                 if (kind == "unweighted") "consistent" else "consistent but niche choices")
    expect_equal(do.call(recalc_kappa, c(args, weights = kind))$verdict, "consistent")
  }
  # Fleiss' kappa for two raters: agreement by chance from the pooled shares
  pooled <- sum(((rowSums(p) + colSums(p)) / 2)^2)
  expect_equal(recalc_kappa(tab, weights = "fleiss")$recalculated_lower,
               (sum(diag(p)) - pooled) / (1 - pooled))
  # a vector is read row by row, and swapping the raters changes nothing
  expect_equal(recalc_kappa(c(t(tab))), recalc_kappa(tab))
  expect_equal(recalc_kappa(t(tab)), recalc_kappa(tab))
})

test_that("recalc_kappa handles kappas that do not exist and wrong tables", {
  one <- recalc_kappa(c(10, 0, 0, 0), kappa = 1, kappa_digits = 2)
  expect_equal(one$verdict, "not judged")
  expect_true(is.na(recalc_kappa(c(10, 0, 0, 0))$consistent))
  # raters who never agree, each with one category
  expect_equal(recalc_kappa(c(0, 10, 0, 0), weights = "unweighted")$recalculated_lower, 0)
  expect_false(recalc_kappa(c(20, 5, 10, 15), kappa = 0.6, kappa_digits = 2)$consistent)
  expect_error(recalc_kappa(1:3), "square")
  expect_error(recalc_kappa(matrix(1:6, 2)), "square")
})

# Batches ----------------------------------------------------------------------------

test_that("the checks from counts work in a batch", {
  rows <- data.frame(count = c(23, 28), n = 51, percent = c(45.1, 54.9), table = "1")
  res <- recalc_batch(rows, recalc_percentage, percent_digits = 1, source = "table")
  expect_true(all(res$consistent))
  # 1 / RD = 7.43 and 8.33: the first NNT is rounded up, the second to the nearest number
  trials <- data.frame(events1 = c(15, 10), n1 = c(112, 100), events2 = c(29, 22),
                       n2 = c(108, 100), nnt = c(8, 8), trial = "A")
  res <- recalc_batch(trials, recalc_risks, nnt_digits = 0, percent_digits = 2,
                      rounding = "up_or_down", source = "trial")
  expect_true(all(res$consistent))
  by_choice <- recalc_sources(res, by_choice = TRUE)
  expect_equal(by_choice$uniformity[by_choice$kind == "rounding of the NNT"], "mixed")
  tables <- tibble::tibble(counts = list(c(20, 5, 10, 15), c(30, 5, 4, 21)),
                           kappa = c(0.40, 0.69))
  expect_true(all(recalc_batch(tables, recalc_kappa, kappa_digits = 2)$consistent))
})
