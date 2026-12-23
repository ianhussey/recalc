#' recalc: Recalculate Statistical Results from Reported Summary and Test Statistics
#'
#' Forensic meta-science tools that recalculate statistical results from the
#' summary and test statistics reported in a paper. Because reported numbers are
#' rounded and the analysis that produced them involves choices that are often
#' left unstated, a single reported result is compatible with a range of
#' recalculated values rather than a single one. The `recalc_*()` functions
#' recompute p-values and standardised effect sizes across the multiverse of
#' defensible choices (input/output rounding, Student's versus Welch's t-tests,
#' one- versus two-sided tests, SDs read as SEs, and so on) and report whether
#' the reported value falls inside the resulting interval.
#'
#' @section Conventions:
#' Every check follows the same conventions.
#'
#' **Return value.** Every check returns a tibble with one row per checked
#' quantity and the standard columns `check` (what was recalculated),
#' `reported`, `reported_lower` and `reported_upper` (the interval the
#' reported value could have been rounded from), `recalculated_lower` and
#' `recalculated_upper`, and `consistent` (`TRUE` when the two intervals
#' overlap, `NA` when nothing was reported to compare). Two more columns
#' qualify it: `verdict` says whether a common analytic choice reproduces the
#' value, or only a niche one, or one that the stated `software` does not
#' make, and `matched_by` names the choice (see [recalc_choices()]). Rows that
#' check a p also have `significance`: whether the recalculated p is on the
#' "same" side of .05 as the reported one, "reversed", or "depends" on the
#' choices made. For an inconsistent value, `last_digits_off` is the number of
#' steps in its last printed digit to the nearest value that would fit. Some
#' checks add columns after these (e.g. `predictor`, `label`). Printing a result shows
#' how many reported values were consistent; `summary()` lists the
#' inconsistent ones (see [recalc_summary]). Each check takes one reported
#' result; [recalc_batch()] runs a check on every row of a data frame. The multiverse checks
#' ([recalc_independent_t()], [recalc_chisq()], [recalc_oddsratio()]) attach
#' their full multiverse, which [multiverse()] returns.
#'
#' **Digits.** Each value has a matching `<name>_digits` argument: the number
#' of decimal places it was reported to. Digits have no defaults and are
#' required for every value you supply, because guessing the precision would
#' silently widen or narrow the intervals. Counts (`n`, `k`, degrees of
#' freedom) are the exception: their digits default to `Inf`, meaning exact.
#' A number rounded before the decimal point has negative digits: 1530 rounded to
#' tens has `-1`.
#'
#' **Names.** Means, SDs and sample sizes are `m`, `sd` and `n`: `m1`/`m2`
#' for two groups, vectors `m`/`sd`/`n` for k groups, and `m_pre1`/`m_post1`
#' for pre-post designs. Reported values use the bare name of the quantity
#' (`p`, `d`, `r2`, `betas`).
#'
#' **Options.** `p_op` says how a reported p relates to the true value
#' (`"eq"`, `"lt"`, `"le"`, `"gt"`, `"ge"`; use `"lt"` for p < .001).
#' `alternative` is `"two.sided"` or `"one.sided"` (or `"less"`/`"greater"`
#' where the direction matters, as in [stats::t.test()]). `conf_level` is the
#' confidence level of a CI (default 0.95). Method selectors such as
#' `p_methods` or `ci_methods` default to `NULL`, meaning every method.
#' `rounding` says how values were rounded (see [recalc_rounding]). `quiet =
#' TRUE` silences messages.
#'
#' **Lifecycle.** Checks whose behaviour or interpretation is still being
#' validated carry an *Experimental* badge on their help page: currently the
#' mediation checks ([recalc_mediation()], [recalc_mediation_ab()],
#' [recalc_mediation_p()]). Their arguments and results may change without a
#' deprecation period.
#'
#' **Renamed in 0.7.0.** The 0.6 argument and function names were removed in
#' 0.8.0; `NEWS.md` lists each old name with its replacement.
#'
#' @section Background:
#' The idea of the package comes from Nick Brown's `f_range()`, which found the F and t
#' values that are possible given the rounding of reported means and SDs
#' ([blog post, 2018](https://steamtraen.blogspot.com/2018/01/some-quick-and-dirty-r-code-for.html)).
#' It used the rpsychi package by Yasuyuki Okumura, which is no longer on CRAN.
#'
#' @seealso Useful entry points:
#'   [recalc_independent_t()] (independent-samples t-test), [recalc_chisq()]
#'   (contingency tables), [recalc_regression_from_cor_mat()] and
#'   [audit_regression()] (regression), [recalc_mediation()] (mediation), and
#'   [recalc_missing_subgroup()] (whole-vs-subgroup checks).
#'
#' @keywords internal
"_PACKAGE"
