test_that("interval_from_digits gives the rounding preimage", {
  expect_equal(interval_from_digits(0.42, 2), c(0.415, 0.425))
  expect_equal(interval_from_digits(120, Inf), c(120, 120))
  expect_equal(interval_from_digits(0.42, 2, rounding = "truncate"),
               c(0.42, 0.43))
  expect_equal(interval_from_digits(0, 2, lo = 0), c(0, 0.005))
  expect_error(
    interval_from_digits(0.001, 2),
    "more decimal places than its digits"
  )
})

test_that("intervals come from roundwork::unround()", {
  for (mode in c("either", "half_up", "bankers", "truncate")) {
    for (v in c(0.42, -1.37, 0)) {
      rw <- roundwork::unround(v, rounding = .rw_mode(mode), digits = 2)
      expect_equal(interval_from_digits(v, 2, rounding = mode),
                   c(rw$lower, rw$upper))
    }
  }
  expect_equal(interval_from_digits(-0.42, 2, rounding = "truncate"),
               c(-0.43, -0.42))
  expect_equal(interval_from_digits(0, 2, rounding = "truncate"),
               c(-0.01, 0.01))
})

test_that(".round_for_report re-rounds with roundwork", {
  expect_equal(.round_for_report(0.125, 2, "bankers"), 0.12)
  expect_equal(.round_for_report(0.125, 2, "half_up"), 0.13)
  expect_equal(.round_for_report(0.129, 2, "truncate"), 0.12)
  # "either": a tie can go whichever way widens the range
  expect_equal(.round_for_report(0.125, 2, "either", "lower"), 0.12)
  expect_equal(.round_for_report(0.125, 2, "either", "upper"), 0.13)
  expect_equal(.round_for_report(c(NA, Inf), 2, "either"), c(NA, Inf))
})

test_that("reported_interval handles inequality operators", {
  expect_equal(reported_interval(0.05, 3, op = "lt"), c(-Inf, 0.05))
  expect_equal(reported_interval(0.05, 3, op = "gt"), c(0.05, Inf))
  expect_equal(reported_interval(NULL, 3), c(NA_real_, NA_real_))
})

test_that("propagate_intervals finds the extremes over the corners", {
  out <- propagate_intervals(function(a, b) a - b,
                                      list(a = c(1, 2), b = c(0, 0.5)))
  expect_equal(unname(out), c(0.5, 2))
})
