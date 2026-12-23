# A full regression table, rounded from lm(y ~ x1 + x2) on simulated data
# (n = 200), so every check should pass.
full_table <- list(
  n = 200, k = 2, r2 = 0.379, adj_r2 = 0.373, f = 60.18,
  p_model = 0.001, p_model_op = "lt",
  sd_y = 1.165, sd_x = c(0.965, 1.105),
  b = c(0.540, 0.326), se = c(0.071, 0.062), t = c(7.59, 5.25),
  p = c(0.001, 0.001), p_op = "lt",
  ci_lower = c(0.400, 0.204), ci_upper = c(0.680, 0.449),
  beta = c(0.447, 0.309), r_y = c(0.541, 0.445), r_12 = 0.302,
  sr2 = c(0.182, 0.087), delta_r2_blocks = c(0.292, 0.087),
  predictor_names = c("x1", "x2"),
  r2_digits = 3, adj_r2_digits = 3, f_digits = 2, sd_y_digits = 3,
  sd_x_digits = 3, b_digits = 3, se_digits = 3, t_digits = 2,
  ci_digits = 3, beta_digits = 3, r_y_digits = 3, r_12_digits = 3,
  sr2_digits = 3, delta_r2_blocks_digits = 3
)

test_that("a complete, correct regression table passes every check", {
  res <- do.call(audit_regression, full_table)
  expect_s3_class(res, "recalc_tbl")
  checked <- res[!is.na(res$consistent) & !grepl("^E[0-9]", res$check), ]
  expect_gt(nrow(checked), 15)
  expect_true(all(checked$consistent), info = paste(
    checked$check[!checked$consistent], collapse = "; "
  ))
  # every family of checks ran
  for (prefix in c("A1", "A2", "A3", "A4", "B1", "B2", "B3", "B4", "B5",
                   "C1", "C2", "C4", "C6")) {
    expect_true(any(startsWith(res$check, prefix)), info = prefix)
  }
  expect_true(all(c("x1", "x2") %in% res$predictor))
  expect_output(summarise_audit(res), "MUTUALLY CONSISTENT")
})

test_that("summarise_audit names a labeling error that explains a failure", {
  # b printed in the beta column: the E1 diagnostic should resolve it
  args <- full_table
  args$beta <- args$b
  res <- do.call(audit_regression, args)
  expect_true(any(res$consistent %in% FALSE))
  out <- capture.output(s <- summarise_audit(res))
  expect_true(any(grepl("explain", out)))
})

test_that("summarise_audit names a one-tailed p, with and without diagnostics", {
  for (diagnostics in c(TRUE, FALSE)) {
    res <- audit_regression(n = 203, k = 2, t = 1.85, p = 0.033, t_digits = 2,
                            p_digits = 3, diagnostics = diagnostics)
    s <- summarise_audit(res, quiet = TRUE)
    expect_match(s, "would be consistent under another labeling", fixed = TRUE)
    expect_match(s, "one-tailed")
  }
})

test_that("summarise_audit says when no direct check could run", {
  res <- audit_regression(n = 100, k = 2, r2 = 0.30, r2_digits = 2,
                          diagnostics = FALSE)
  res <- res[is.na(res$consistent), ]
  expect_output(summarise_audit(res), "NO DIRECT CHECKS RUN")
})
