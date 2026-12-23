# recalc roadmap / TODO

Development notes moved out of the README. The CRAN-readiness and API
plan for 0.6.6 to 0.7.2 is complete; see NEWS.md for what changed.

- **CIs of the new effect sizes and of a mean: complicated, left for later.** `recalc_paired_d()`,
  `recalc_d_from_t()`, `recalc_v_from_chisq()`, `recalc_p_from_r()`, `recalc_se_from_sd()`
  `recalc_one_sample_t()`, `recalc_percentage()`, `recalc_risks()`, `recalc_diagnostic_accuracy()`
  and `recalc_kappa()` check no confidence intervals. There are many ways to calculate them, and packages differ.
  Ian has work on this elsewhere and will come back to it.
- Compare recalc with effectcheck; see `validation/README.md`.
- **Integrate granularity and bounds tests more generally.** GRIM / GRIMMER-style
  granularity checks (does a reported mean / SD have a denominator that a stated
  N can produce?) and physical-bounds checks (is the reported mean within the
  scale's logical range; is the reported SD within the Bhatia-Davis bound implied
  by the scale endpoints and the reported mean / N) are currently only wired into
  `recalc_missing_subgroup()` (E2). They apply equally to E1's recalculated
  quantities, to `recalc_independent_t()`'s reported group statistics, and to any
  other check whose inputs include means and SDs on a bounded scale. Factor
  `scale_min` / `scale_max` arguments, a shared Bhatia-Davis bound helper, and a
  granularity helper into a common layer used by every reported-descriptive check.

## Tried and dropped

- `recalc_sd_concentration()`, a test of whether subgroup SDs are too similar
  (lower tail of Bartlett's test), was removed in December 2026. Its 5%
  false-positive rate held for normal data (4.8% to 5.2%), but not for uniform
  (8% to 22%) or polarised Likert data (11% to 61%). Adjusting for kurtosis was
  not tried.
