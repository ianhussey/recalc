studies <- data.frame(
  study = c("S1", "S2", "S3"),
  m1 = c(10.3, 5.2, 3.10), m2 = c(8.7, 4.9, 2.60),
  sd1 = c(3.1, 1.1, 0.90), sd2 = c(2.8, 1.3, 0.80),
  n1 = c(50, 30, 24), n2 = c(48, 30, 25),
  p = c(0.012, 0.34, NA)
)

test_that("recalc_batch runs the check on every row", {
  res <- recalc_batch(studies, recalc_independent_t_p,
                      m_digits = 1, sd_digits = 1, p_digits = 3)
  expect_s3_class(res, "recalc_tbl")
  expect_equal(res$study, c("S1", "S2", "S3"))
  expect_equal(res$row, 1:3)
  expect_true(all(is.na(res$error)))
  one <- recalc_independent_t_p(m1 = 10.3, m2 = 8.7, sd1 = 3.1, sd2 = 2.8,
                                n1 = 50, n2 = 48, m_digits = 1, sd_digits = 1,
                                p = 0.012, p_digits = 3)
  expect_equal(res$recalculated_lower[1], one$recalculated_lower)
  # NA means not reported, so row 3 has nothing to compare
  expect_true(is.na(res$consistent[3]))
  expect_true(is.na(res$reported[3]))
})

test_that("recalc_batch accepts a function name and list-columns", {
  sg <- tibble::tibble(
    paper = c("A", "B"),
    n = list(c(10, 20), c(5, 5)),
    m = list(c(1.5, 2.5), c(1, 2)),
    overall_n = c(30, 10),
    overall_m = c(2.17, 1.5)
  )
  res <- recalc_batch(sg, "recalc_total_from_subgroups", m_digits = 2)
  expect_equal(nrow(res), 4)
  expect_true(all(res$consistent))
})

test_that("a failing row is reported, not fatal, unless asked", {
  bad <- studies
  bad$sd1[2] <- -1
  res <- recalc_batch(bad, recalc_independent_t_p,
                      m_digits = 1, sd_digits = 1, p_digits = 3)
  expect_equal(res$error[2], "`sd1` must be 0 or more.")
  expect_output(print(summary(res)), "row 2: `sd1` must be 0 or more")
  expect_error(
    recalc_batch(bad, recalc_independent_t_p, m_digits = 1, sd_digits = 1,
                 p_digits = 3, stop_on_error = TRUE),
    "Row 2 of `data`"
  )
})

test_that("recalc_batch rejects unusable input", {
  expect_error(recalc_batch(list(a = 1), recalc_independent_t_p),
               "must be a data frame")
  expect_error(recalc_batch(data.frame(x = 1), recalc_independent_t_p),
               "No column of `data`")
  expect_error(
    recalc_batch(studies, recalc_independent_t_p, bogus = 1),
    "not arguments of recalc_independent_t_p"
  )
})

test_that("the scalar-input error points to recalc_batch", {
  expect_error(
    recalc_independent_t_p(m1 = c(1, 2), m2 = 1, sd1 = 1, sd2 = 1, n1 = 9,
                           n2 = 9, m_digits = 0, sd_digits = 0),
    "recalc_batch"
  )
})
