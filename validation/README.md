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
| `effectcheck comparison/` | How often do recalc and [effectcheck](https://CRAN.R-project.org/package=effectcheck) (Gilad Feldman) flag correct results? 11 types of analysis, with common and extreme data, and common and niche choices and rounding. It does not measure missed errors |
| `superseded/` | Earlier coverage simulations, kept as a record |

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
