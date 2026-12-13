test_that("interval_from_digits gives the rounding preimage", {
  expect_equal(interval_from_digits(0.42, 2), c(0.415, 0.425))
  expect_equal(interval_from_digits(120, Inf), c(120, 120))
  expect_equal(interval_from_digits(0.42, 2, rounding = "truncate"),
               c(0.42, 0.43))
  expect_equal(interval_from_digits(0.001, 2, lo = 0), c(0, 0.006))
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
