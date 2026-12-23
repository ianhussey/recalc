# Validation simulations

These files are not part of the installed package. Each `.qmd` renders to the
`.html` beside it. A file that finds a saved `.rds` of its own results loads it,
so delete the `.rds` to run the simulation again.

| Folder | Question |
|---|---|
| `error detection/` | How often does recalc flag correct results, and how often does it catch realistic errors? *t*-test, 2 x 2 table and subgroup checks, with equal and unequal groups |
| `t-test/simulation_p_recalc_vs_reappraised.qmd` | recalc against two versions of reappraised, *t*-test p-values |
| `chi squared/simulation_p_recalc_vs_reappraised.qmd` | recalc against reappraised, 2 x 2 table p-values |
| `t-test/simulation_p_statcheck.qmd` | statcheck on *t*-tests. It does not use recalc |
| `superseded/` | Earlier coverage simulations, kept as a record |

## To do: compare recalc with effectcheck

[effectcheck](https://CRAN.R-project.org/package=effectcheck) (Gilad Feldman) also checks reported
effect sizes against test statistics, so it is the closest package to compare with. This has
not been done yet. The points below come from its documentation (version 0.2.3, read in December
2026) and have not been tested. Check them against the current version first.

- **Rounding.** effectcheck compares a reported effect size with the recalculated one within a fixed
  tolerance (`tol_effect`: 0.02 for *d*, phi and V, 0.005 for *r*). Its documentation does not describe
  using the rounding of the reported numbers. recalc derives the limits from the decimals of every
  input. A fixed tolerance should flag correct values when the inputs are coarse (*t* = 2.1 with a small
  *n*), and miss errors when they are precise (*d* = 0.48 reported as 0.50).
- **Truncation** and other forms of rounding are not described either.
- **Inputs.** effectcheck starts from the test statistic, df and N. It does not list means and SDs as
  inputs, so it assumes a grid of correlations for d_av and d_rm. recalc uses the means and SDs.
- **What effectcheck does and recalc does not.** It finds the results in the text of an article,
  covers more types of effect size, and compares confidence intervals of effect sizes from test
  statistics.

The comparison should use the design of `error detection/`: how many correct results does each flag,
and how many planted errors does each catch, at 1, 2 and 3 decimals and at small and large N?

## Why some files are superseded

The files in `superseded/` measured coverage: whether recalc's interval contains
a correctly reported value. The true inputs always lie within the rounding and the
true method is always among those tried, so coverage near 100% was close to
guaranteed. They also used function and argument names that the package no longer
has, so they stop with an error (or, for whole versus subgroup, load results saved
with an older version).

What they covered is now tested in two places:

- `tests/testthat/test-verdicts.R` and `test-random-inputs.R` check edge cases and
  random correct results on every change to the package.
- `error detection/` measures false flags and errors caught together.

The derivation of the subgroup formulas in
`superseded/whole vs subgroup m sd n/simulation.qmd` is still correct. The text of
its Study 4, which says there are no false positives, does not match its own saved
results at 0 to 3 decimals.
