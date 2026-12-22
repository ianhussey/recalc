test_that("interval_from_digits gives the rounding preimage", {
  expect_equal(interval_from_digits(0.42, 2), c(0.415, 0.425))
  expect_equal(interval_from_digits(120, Inf), c(120, 120))
  expect_equal(interval_from_digits(0.42, 2, rounding = "trunc"),
               c(0.42, 0.43))
  expect_equal(interval_from_digits(0, 2, lo = 0), c(0, 0.005))
  expect_error(
    interval_from_digits(0.001, 2),
    "more decimal places than its digits"
  )
})

test_that("intervals come from roundwork::unround()", {
  for (mode in .recalc_rounding_choices) {
    for (v in c(0.42, -1.37, 0)) {
      rw <- roundwork::unround(v, rounding = .rw_mode(mode), digits = 2)
      expect_equal(interval_from_digits(v, 2, rounding = mode),
                   c(rw$lower, rw$upper))
    }
  }
  expect_equal(interval_from_digits(-0.42, 2, rounding = "trunc"),
               c(-0.43, -0.42))
  expect_equal(interval_from_digits(0, 2, rounding = "trunc"),
               c(-0.01, 0.01))
})

test_that(".round_for_report re-rounds with roundwork", {
  expect_equal(.round_for_report(0.125, 2, "even"), 0.12)
  expect_equal(.round_for_report(0.125, 2, "up"), 0.13)
  expect_equal(.round_for_report(0.129, 2, "trunc"), 0.12)
  # "up_or_down": a tie can go whichever way widens the range
  expect_equal(.round_for_report(0.125, 2, "up_or_down", "lower"), 0.12)
  expect_equal(.round_for_report(0.125, 2, "up_or_down", "upper"), 0.13)
  expect_equal(.round_for_report(c(NA, Inf), 2, "up_or_down"), c(NA, Inf))
  expect_equal(.round_for_report(0.121, 2, "ceiling_or_floor", "lower"), 0.12)
  expect_equal(.round_for_report(0.121, 2, "ceiling_or_floor", "upper"), 0.13)
})

test_that("pre-0.8.2 rounding names give a pointer to the new name", {
  expect_error(interval_from_digits(0.42, 2, rounding = "either"),
               "use `rounding = \"up_or_down\"`")
  expect_error(
    recalc_independent_t(m1 = 1.1, sd1 = 1.2, n1 = 20, m2 = 1.5, sd2 = 1.1,
                         n2 = 20, m_digits = 1, sd_digits = 1,
                         rounding = "truncate"),
    "use `rounding = \"trunc\"`"
  )
  expect_error(interval_from_digits(0.42, 2, rounding = "nearest"))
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

test_that("propagate_intervals evaluates extra points such as a turning point", {
  sq <- function(x) x^2
  expect_equal(propagate_intervals(sq, list(x = c(-1, 2)))[["lower"]], 1)
  expect_equal(
    propagate_intervals(sq, list(x = .with_zero(c(-1, 2))))[["lower"]], 0
  )
  expect_equal(.with_zero(c(1, 2)), c(1, 2))
})
