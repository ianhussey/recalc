# Reference values: metafor 4.4-0, rma(d, se^2, ...) and predict()
d <- c(0.42, 0.15, 0.61, 0.08, 0.95, -0.12)
se <- c(0.20, 0.18, 0.24, 0.16, 0.22, 0.19)

check <- function(..., d_values = d) {
  digits <- list(d_digits = 2, se_digits = 2, estimate_digits = 2, ci_digits = 2,
                 p_digits = 3, q_digits = 2, q_p_digits = 3, i2_digits = 1,
                 tau2_digits = 3, tau_digits = 2, prediction_digits = 2,
                 weights_digits = 1)
  given <- list(...)
  digits[names(given)[names(given) %in% names(digits)]] <- NULL
  do.call(recalc_meta_smd, c(list(d = d_values, se = se), given,
                             digits))
}
fitting <- function(res) {
  strategies <- multiverse(res)$strategies
  strategies[strategies$fits_all, ]
}
row_of <- function(res, text) res[res$check == paste0("meta-analysis: ", text), ]
joint <- function(res) row_of(res, "every value from one strategy")

test_that("every estimator of tau-squared agrees with metafor", {
  expected <- c(DL = 0.0997675935, REML = 0.107652566, ML = 0.0818744723,
                PM = 0.110701982, HE = 0.11324, HS = 0.075764072, SJ = 0.11494491)
  for (method in names(expected)) {
    got <- .tau2_estimate(matrix(d, 1), matrix(se^2, 1), method)
    expect_equal(as.numeric(got), expected[[method]], tolerance = 1e-5, label = method)
  }
})

test_that("results of metafor are consistent, and the strategy is found", {
  hk <- check(estimate = 0.33, ci = c(-0.08, 0.74), p = 0.091, q = 18.17, q_p = 0.003,
              i2 = 74.0, tau2 = 0.108, tau = 0.33, prediction = c(-0.61, 1.27),
              weights = c(16.6, 17.5, 14.8, 18.4, 15.7, 17.0))
  expect_true(all(hk$consistent))
  expect_equal(unique(hk$verdict), "consistent")
  expect_true(any(fitting(hk)$tau2_method == "REML" & fitting(hk)$ci_method == "hk" &
                    fitting(hk)$prediction_method == "t_k1_hk"))

  dl <- check(estimate = 0.33, ci = c(0.03, 0.63), p = 0.031, i2 = 72.5, tau2 = 0.100)
  expect_true(all(dl$consistent))
  expect_equal(unique(fitting(dl)$tau2_method), "DL")
  expect_match(joint(dl)$matched_by, "RevMan 5")

  common <- check(estimate = 0.28, ci = c(0.13, 0.44), i2 = 72.5,
                  weights = c(15.6, 19.2, 10.8, 24.3, 12.9, 17.2))
  expect_true(all(common$consistent))
  expect_equal(unique(fitting(common)$tau2_method), "common")
})

test_that("the precision can be an SE, a variance or a confidence interval", {
  results <- list(estimate = 0.33, estimate_digits = 2, ci = c(0.03, 0.63), ci_digits = 2,
                  tau2 = 0.100, tau2_digits = 3)
  variance <- do.call(recalc_meta_smd, c(
    list(d = d, variance = se^2, d_digits = 2, variance_digits = 4), results
  ))
  limits <- do.call(recalc_meta_smd, c(
    list(d = d, d_ci_lower = round(d - 1.959964 * se, 2),
         d_ci_upper = round(d + 1.959964 * se, 2), d_digits = 2, d_ci_digits = 2), results
  ))
  for (res in list(variance, limits)) {
    expect_true(all(res$consistent))
    expect_true("DL" %in% fitting(res)$tau2_method)
  }
  expect_error(do.call(recalc_meta_smd, c(
    list(d = d, se = se, variance = se^2, d_digits = 2, se_digits = 2,
         variance_digits = 4), results
  )), "in one form")
  expect_error(do.call(recalc_meta_smd, c(list(d = d, d_digits = 2), results)),
               "in one form")
})

test_that("choices are not mixed: one strategy must give every value", {
  # DerSimonian-Laird with a Wald CI, and the I-squared of a REML model
  res <- check(estimate = 0.33, ci = c(0.03, 0.63), i2 = 74.0, tau2 = 0.100,
               i2_methods = "tau2", d_digits = 4, se_digits = 4)
  expect_false(joint(res)$consistent)
  expect_match(joint(res)$matched_by, "^nearest: DL.*fits all except I-squared$")
  expect_true(all(res$consistent[res$check != joint(res)$check]))
})

test_that("an impossible value is inconsistent, also if it is the only one", {
  res <- check(estimate = 0.90)
  expect_equal(nrow(res), 1)
  expect_equal(res$verdict, "inconsistent")
  res <- check(estimate = 0.33, ci = c(0.03, 0.63), q = 12.17)
  expect_false(row_of(res, "Q")$consistent)
  expect_true(row_of(res, "pooled effect")$consistent)
  # the sign of one study
  res <- check(estimate = 0.33, ci = c(0.03, 0.63), d_values = c(d[1:4], -d[5], d[6]))
  expect_false(any(res$consistent %in% TRUE))
})

test_that("the user can set the estimator or the software", {
  dl <- list(estimate = 0.33, ci = c(0.03, 0.63), tau2 = 0.100)
  set <- function(...) do.call(check, c(dl, list(...)))
  expect_equal(joint(set(tau2_methods = "DL"))$verdict, "consistent")
  expect_false(all(set(tau2_methods = "REML", d_digits = 4, se_digits = 4)$consistent %in% TRUE))
  # R leaves the package open
  expect_match(joint(set(software = "R"))$matched_by, "metafor, meta")
  expect_equal(joint(set(software = "R"))$verdict, "consistent")
  expect_error(set(software = "Excel"), "must be one of")
  expect_error(set(tau2_methods = "common", ci_methods = "hk"), "No strategy combines")

  hs <- list(estimate = 0.32, ci = c(0.05, 0.60), tau2 = 0.076)
  expect_equal(joint(do.call(check, hs))$verdict, "consistent but niche choices")
  expect_equal(joint(do.call(check, c(hs, tau2_methods = "HS")))$verdict, "consistent")
  # RevMan 5 has no such estimator, and R does
  expect_equal(joint(do.call(check, c(hs, software = "RevMan 5")))$verdict,
               "other software only")
  expect_equal(joint(do.call(check, c(hs, software = "R")))$verdict, "consistent")
})

test_that("an estimator that recalc does not try is not judged", {
  # everything follows from a tau-squared of .05, which no estimator gives
  res <- check(estimate = 0.32, ci = c(0.08, 0.56), tau2 = 0.050)
  expect_false(any(res$consistent %in% FALSE))
  expect_equal(joint(res)$verdict, "not judged")
  expect_length(multiverse(res)$other_tau2, 2)
  # tau instead of tau-squared
  res <- check(estimate = 0.32, ci = c(0.08, 0.56), tau = 0.22)
  expect_false(any(res$consistent %in% FALSE))
  # not if the user says which estimator was used
  res <- check(estimate = 0.32, ci = c(0.08, 0.56), tau2 = 0.050, tau2_methods = "DL")
  expect_true(any(res$consistent %in% FALSE))
})

test_that("a tau printed as tau-squared and a one-tailed p are named", {
  res <- check(estimate = 0.33, ci = c(0.03, 0.63), tau2 = 0.316)
  expect_match(row_of(res, "tau-squared")$matched_by, "if it were tau")
  expect_false(row_of(res, "tau-squared")$consistent)
  res <- check(estimate = 0.33, ci = c(0.03, 0.63), p = 0.015)
  expect_false(joint(res)$consistent)
  expect_equal(joint(res)$verdict, "inconsistent, fits if one-tailed")
})

test_that("rounding or truncation holds for the whole meta-analysis", {
  exact <- list(d = d, se = se, d_digits = 2, se_digits = 2, tau2_methods = "DL")
  # DL exactly: 0.32860, 0.03027 to 0.62693, tau-squared 0.09977
  exact$d_digits <- exact$se_digits <- 6
  run <- function(...) do.call(recalc_meta_smd, c(exact, list(...)))
  cut <- run(estimate = 0.328, estimate_digits = 3, ci = c(0.030, 0.626), ci_digits = 3)
  expect_equal(unique(cut$verdict), "consistent but niche choices")
  # one value only rounded, one only truncated
  mixed <- run(estimate = 0.329, estimate_digits = 3, ci = c(0.030, 0.626), ci_digits = 3)
  expect_true(any(mixed$consistent %in% FALSE))
})

test_that("inequalities, unknown weights and special cases work", {
  expect_true(all(check(p = 0.05, p_op = "lt", p_digits = 2, q_p = 0.01, q_p_op = "lt",
                        q_p_digits = 2)$consistent))
  expect_true(check(weights = c(16.6, NA, NA, NA, NA, 17.0))$consistent)
  same <- recalc_meta_smd(d = rep(0.4, 3), se = rep(0.2, 3), d_digits = 2, se_digits = 2,
                          estimate = 0.40, estimate_digits = 2, i2 = 0, i2_digits = 0,
                          tau2 = 0, tau2_digits = 2)
  expect_true(all(same$consistent))
  expect_error(recalc_meta_smd(d = 0.4, se = 0.2, d_digits = 1, se_digits = 1,
                               estimate = 0.4, estimate_digits = 1), "At least 2 studies")
  expect_error(check(), "at least one reported result")
  expect_error(check(estimate = 0.33, d_values = d[-1]), "same length")
  expect_error(check(estimate = 0.33, d_values = c(d[-1], NA)), "Leave out")
  expect_error(check(ci = c(0.63, 0.03)), "lower limit first")
})

test_that("the order of the studies and the sign of all effects do not matter", {
  results <- list(estimate = 0.33, ci = c(0.03, 0.63), tau2 = 0.100)
  one <- do.call(check, results)
  run <- function(d, se, estimate, ci) {
    recalc_meta_smd(d, se, d_digits = 2, se_digits = 2, estimate = estimate,
                    estimate_digits = 2, ci = ci, ci_digits = 2, tau2 = 0.100,
                    tau2_digits = 3)
  }
  two <- run(rev(d), rev(se), 0.33, c(0.03, 0.63))
  expect_equal(as.data.frame(two), as.data.frame(one))
  three <- run(-d, se, -0.33, c(-0.63, -0.03))
  expect_equal(three$verdict, one$verdict)
})

test_that("recalc_batch() takes the studies from list columns", {
  many <- data.frame(id = 1:2, estimate = c(0.33, 0.90))
  many$d <- list(d, d)
  many$se <- list(se, se)
  res <- recalc_batch(many, recalc_meta_smd, d_digits = 2, se_digits = 2,
                      estimate_digits = 2)
  expect_equal(res$consistent, c(TRUE, FALSE))
})

test_that("the programs' table names only known methods, each with a source", {
  programs <- recalc_meta_software()
  split <- function(x) setdiff(unlist(strsplit(x, ", ")), "")
  expect_in(split(programs$tau2_methods), .tau2_methods)
  expect_in(split(programs$ci_methods), .meta_ci_methods)
  expect_in(split(programs$i2_methods), .i2_methods)
  expect_in(split(programs$prediction_methods), .prediction_methods)
  expect_true(all(nzchar(programs$source)))
})
