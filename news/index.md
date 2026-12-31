# Changelog

## recalc 0.22.2

- The online apps now run in your browser, with no server, at
  <https://ianhussey.github.io/recalc/app/t-test/> and
  <https://ianhussey.github.io/recalc/app/whole-vs-subgroups/>. Your
  data stays on your computer. The report of the online *t*-test app has
  a plainer layout, because pandoc does not run in the browser.

## recalc 0.22.1

- The apps name every package that they need, so that shinyapps.io
  installs it. The plots of the online *t*-test app, and the scale
  limits of the online subgroups app, gave an error without ‘ggplot2’,
  ‘scales’ and ‘strait’.
- Both apps show which version of recalc they use.

## recalc 0.22.0

- New, and experimental:
  [`recalc_meta_smd()`](https://ianhussey.github.io/recalc/reference/recalc_meta_smd.md)
  recalculates a meta-analysis of *d* or *g* from the effect size of
  each study and its SE, variance or CI. It checks the pooled effect,
  its CI and *p*, Q and its *p*, I-squared, tau-squared, tau, the
  prediction interval and the study weights. Unlike the other checks, it
  does not mix choices: one strategy (the model or estimator, the CI,
  the definition of I-squared and the prediction interval) must give
  every value. The result names the strategies that do, and the software
  known to make them. `software` and `tau2_methods` narrow the search,
  for example to R with any package, or to DL with any software.
- New, and experimental:
  [`recalc_meta_software()`](https://ianhussey.github.io/recalc/reference/recalc_meta_software.md)
  lists which methods ten meta-analysis programs offer, their defaults,
  and the source for each. The entries are from documentation and source
  code.
- [`summary()`](https://rdrr.io/r/base/summary.html) now shows
  `matched_by` for the row that asks whether values fit together.

## recalc 0.21.0

Four new checks for results that follow from counts:

- [`recalc_percentage()`](https://ianhussey.github.io/recalc/reference/recalc_percentage.md)
  checks a percentage against its count and denominator. If it does not
  fit, the output names the denominators that would, because tables
  often leave out that some people did not answer.
- [`recalc_risks()`](https://ianhussey.github.io/recalc/reference/recalc_risks.md)
  checks a risk ratio, risk difference and number needed to treat (NNT),
  from the events in two groups or from percentages and group sizes. A
  whole NNT may be rounded up or to the nearest number. Results that
  authors calculated from their rounded percentages are a niche choice,
  or “consistent” if you give the decimals of those percentages.
- [`recalc_diagnostic_accuracy()`](https://ianhussey.github.io/recalc/reference/recalc_diagnostic_accuracy.md)
  checks sensitivity, specificity and the predictive values.
- [`recalc_kappa()`](https://ianhussey.github.io/recalc/reference/recalc_kappa.md)
  checks Cohen’s kappa. Weighted kappa and Fleiss’ kappa are niche
  choices unless they are named in `weights`.

An inconsistent value that would fit another result from the same
counts, such as an odds ratio reported as a risk ratio, stays
inconsistent, and `matched_by` says so. Confidence intervals are not
checked from the counts; they are left for a later version.

## recalc 0.20.0

- [`recalc_p_from_t_df()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_t_df.md)
  now says when an inconsistent two-sided *p* would fit a one-tailed
  test, with the verdict “inconsistent, fits if one-tailed”. The
  *t*-test checks and the checks of *p* from *z* and *r* already did
  this. `consistent` stays `FALSE`. The new verdict also appears in
  [`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md),
  and
  [`summarise_audit()`](https://ianhussey.github.io/recalc/reference/summarise_audit.md)
  mentions it when the audit was run without the diagnostics.
- The printed summary no longer says “would be consistent with if the
  test were one-tailed”.

## recalc 0.19.0

- The mediation checks `recalc_mediation()`, `recalc_mediation_ab()` and
  `recalc_mediation_p()` are removed. They were marked experimental.
  Most mediation analyses are now bootstrapped, and a bootstrapped *p*
  cannot be recalculated from the paths. The checks are still being
  worked on in the `dev-mediation` branch on GitHub.

## recalc 0.18.0

Five new checks for values that papers often print without the full
statistics:

- [`recalc_paired_d()`](https://ianhussey.github.io/recalc/reference/recalc_paired_d.md)
  checks Cohen’s *d* of a paired *t*-test. It tries d_z, d_av, d_rm and
  *d* divided by one SD, with and without Hedges’ correction, and names
  the ones that fit.
- [`recalc_d_from_t()`](https://ianhussey.github.io/recalc/reference/recalc_d_from_t.md)
  checks *d* from an independent *t* and the group sizes. With unequal
  groups, a *d* that could fit if the SDs differ is “not judged”.
- [`recalc_v_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_v_from_chisq.md)
  checks Cramér’s V or phi from chi-squared and N. In a 2x2 table, a V
  that could fit if the chi-squared has Yates’ correction is “not
  judged”.
- [`recalc_p_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r.md)
  checks *p* from a correlation and N.
- [`recalc_se_from_sd()`](https://ianhussey.github.io/recalc/reference/recalc_se_from_sd.md)
  checks the SE of a mean from its SD and N.

They do not check confidence intervals. There are many ways to calculate
those, and they are left for a later version.

## recalc 0.17.0

- New
  [`recalc_one_sample_t()`](https://ianhussey.github.io/recalc/reference/recalc_one_sample_t.md)
  recalculates *t*, *p* and Cohen’s *d* of a one-sample *t*-test from
  the mean, SD, n and test value. It calculates *t* and *p* with
  [`recalc_paired_t()`](https://ianhussey.github.io/recalc/reference/recalc_paired_t.md),
  because a paired test is a one-sample test of the change scores. *d*
  is checked separately, with the SD of the scores as its denominator,
  and with or without Hedges’ correction. The CI of *d* is not checked
  yet.

## recalc 0.16.0

- New
  [`recalc_twoway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_twoway_anova.md)
  recalculates F, *p* and eta-squared of both main effects and the
  interaction from the mean, SD and n of each cell. If the cells differ
  in size, it tries types I, II and III sums of squares, and asks
  whether one type gives all values.
  [`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md)
  compares the type across rows from one source.
- New
  [`recalc_p_from_z()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_z.md)
  and
  [`recalc_p_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_chisq.md)
  recalculate a *p* from a reported *z*, or from a reported chi-squared
  statistic and its df. They are for papers that do not give the counts,
  and for statistics that do not come from a table of counts. If the
  counts are known,
  [`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md)
  checks more. Contributed by lhdjung (PR 29). As in the other checks, a
  value that fits only if truncated is “consistent but niche choices”,
  and a two-sided *p* from *z* that would fit a one-tailed test is
  “inconsistent, fits if one-tailed”.
- [`recalc_r2_floor_from_correlations()`](https://ianhussey.github.io/recalc/reference/recalc_r2_floor_from_correlations.md)
  finds its limits directly instead of trying every combination of
  rounding limits, which took very long with many correlations. Also by
  lhdjung. The results are the same.
- [`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md)
  and
  [`recalc_oddsratio()`](https://ianhussey.github.io/recalc/reference/recalc_oddsratio.md)
  stop if `chi2` is negative.
- The README and the help pages of the package and of
  [`recalc_oneway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_oneway_anova.md)
  credit Nick Brown’s `f_range()`, on which the idea of recalc is based,
  and the rpsychi package.

## recalc 0.15.0

### Three new checks

- [`recalc_oneway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_oneway_anova.md)
  recalculates F, *p*, the error df and eta-squared from the mean, SD
  and n of each group, for Fisher’s and Welch’s ANOVA.
- [`recalc_estimate_ci_p()`](https://ianhussey.github.io/recalc/reference/recalc_estimate_ci_p.md)
  checks that an estimate, its confidence interval and its *p* agree. It
  works for mean differences, coefficients, and odds, risk and hazard
  ratios, also if they are adjusted for covariates.
- [`recalc_paired_t()`](https://ianhussey.github.io/recalc/reference/recalc_paired_t.md)
  recalculates a paired *t*-test from the mean and SD at each time, and
  shows the pre-post correlation that the reported values imply. By
  default any correlation from -1 to 1 is allowed. Give `r` for the
  correlation in the paper, or `r_range` for a range of your own; values
  that need another correlation are then inconsistent.

### Changes to verdicts

- There is a new verdict, “not judged”, with `consistent = NA`. It is
  used when a ratio does not fit its interval as a Wald interval and the
  paper does not say how the interval was made: a profile-likelihood or
  exact interval could fit.

## recalc 0.14.0

- `recalc_sd_concentration()`, the test of whether subgroup SDs are too
  similar, is removed. It was marked experimental. It should flag 5% of
  correct tables, but it flagged 8% to 22% with uniform data and 11% to
  61% with polarised Likert data. There is no replacement.

## recalc 0.13.0

### Results from one source, compared

- [`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md)
  has a new argument `source`: the name of the column that says which
  rows come from the same article or table. The rows of each source are
  then compared. Can one form of rounding, one test, one formula, one CI
  method and one sign convention explain all of them? One call handles
  many sources.
- [`recalc_sources()`](https://ianhussey.github.io/recalc/reference/recalc_sources.md)
  and [`summary()`](https://rdrr.io/r/base/summary.html) give two
  separate answers for each source: a verdict (“consistent”, “consistent
  but niche choices” or “inconsistent”) and whether its choices are
  “uniform” or “mixed”. Neither changes the verdict on any value, and
  mixed is not an error: authors can have a reason to switch, and one
  wrong row is enough to cause it.
- The verdict “niche choice only” is now called “consistent but niche
  choices”, for single values and for sources. Code that looks for the
  old name needs changing.
- When a value fits only if truncated, `matched_by` now says so if
  another value in the same check fits only if rounded. No single form
  of rounding then explains both. The verdicts are the same as before.

## recalc 0.12.0

The rules behind the verdicts are now written down, in the article “How
recalc decides”, and the checks follow them more closely.

### Fewer correct results flagged

- Truncation counts as a second-tier form of rounding. The default of
  `rounding` is now `NULL`: a value that ordinary rounding does not
  reproduce is checked again as if all the numbers in that check had
  been truncated. If it then fits, its verdict is “niche choice only”.
  `rounding = "up_or_down"` gives the old behaviour.
- The two limits of a confidence interval can have different numbers of
  decimals: `d_ci_digits` and `ci_digits` take one number per limit,
  [`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md)
  and
  [`recalc_oddsratio()`](https://ianhussey.github.io/recalc/reference/recalc_oddsratio.md)
  have `or_ci_digits`, and
  [`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md)
  has `ci_upper_digits`. Odds ratios printed to three significant
  figures were often flagged before. `prop_digits`, `cor_mat_digits`,
  and the digits of
  [`recalc_prepost_r_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r_from_f.md)
  take one number per value too.
- Means, SDs, regression coefficients and SEs that were rounded to tens
  or hundreds can be checked, with negative digits (`b_digits = -1` for
  1530).
- The check of whether p, t and d fit one set of means and SDs searches
  more finely. It could flag correct results when the means were
  reported to many decimals.

### Verdicts

- A choice that you set, such as `rounding = "trunc"` or
  `d_formulas = "glass_sd2"`, is taken as given: a value that fits it is
  “consistent” and no longer “niche choice only”.
- Inconsistent values have a `last_digits_off`: how many steps in the
  last printed digit separate them from the nearest value that would
  fit. [`summary()`](https://rdrr.io/r/base/summary.html) shows it.
- [`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md)
  gives no mean for a missing group of nobody, instead of an infinite
  one.

### App for subgroups

- Uploading a file with another number of subgroups fills in its values
  the first time, and changing the number of subgroups keeps what was
  typed.
- The app asks for the numbers of decimals. They used to default to 2,
  so 2.4 was read as 2.40. The overall values can have their own. The
  t-test app no longer assumes 3 decimals for p and 2 for d either.
- It says what is missing or not allowed (an N of 15.5, one scale limit
  without the other) instead of showing an empty table, and accepts a
  subgroup of one person without an SD.

## recalc 0.11.0

### Fewer correct results flagged

- A reported d, its CI or t that fits only with the opposite sign is
  consistent, and `matched_by` says that the opposite sign was needed.
  Papers often leave the sign out. The default of `direction` in the
  t-test checks is now `NULL`, which allows this; `"m1_minus_m2"` gives
  the old behaviour.
- Values reported to different numbers of decimals can be checked
  together. `m_digits` and `sd_digits` take one number per group or
  subgroup, the digits arguments of
  [`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md)
  and the other regression checks take one per predictor, `d_ci_digits`
  is separate from `d_digits`, and the subgroup checks have
  `overall_m_digits` and `overall_sd_digits`.
- A p or d that was computed from the reported t, as rounded, is
  consistent.

### New checks

- The t-test checks take a reported `t` and `df`, and
  [`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md)
  and
  [`recalc_oddsratio()`](https://ianhussey.github.io/recalc/reference/recalc_oddsratio.md)
  take a chi-squared statistic, `chi2`.
- [`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md)
  asks whether one set of means and SDs can give the reported p, t and d
  together, when at least two are reported and each is consistent on its
  own.
- An inconsistent two-sided p that would fit a one-tailed t-test has the
  verdict “inconsistent, fits if one-tailed”. `consistent` stays
  `FALSE`.
- [`recalc_betas_from_corrs_k2()`](https://ianhussey.github.io/recalc/reference/recalc_betas_from_corrs_k2.md)
  has a third row: whether its three correlations can occur in one
  sample.
  [`recalc_r12_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_r12_from_betas_corrs.md)
  is inconsistent when the implied correlation cannot lie between -1 and
  1.

### Input checks

- [`recalc_alpha_from_cor_sd()`](https://ianhussey.github.io/recalc/reference/recalc_alpha_from_cor_sd.md)
  and
  [`recalc_regression_from_cor_mat()`](https://ianhussey.github.io/recalc/reference/recalc_regression_from_cor_mat.md)
  stop if the correlation matrix is not symmetric or its diagonal is
  not 1. For correlations that cannot all occur in one sample, however
  they were rounded, the first gives a warning and the second an error.
- [`recalc_se_from_ci()`](https://ianhussey.github.io/recalc/reference/recalc_se_from_ci.md)
  stops if the limits are reversed, instead of returning a negative SE.

### Other changes

- The t-test app’s report no longer needs the kableExtra package.
- Tests against independent calculations were added for the
  unstandardised CI from a correlation matrix, the indirect-effect
  formulas, the Wald CI of d, the model p in
  [`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md),
  the doubled mid-p, tables built from proportions and the mid-p CI of
  the odds ratio.

## recalc 0.10.0

### Verdicts

- When nothing else reproduces a reported p or d, the t-test checks now
  always ask whether it would be consistent if the reported SDs were
  SEs. Such a value stays inconsistent. Its verdict is “inconsistent,
  fits if SE”, which replaces “error only”: a fit does not show that the
  SDs are SEs, and the output and documentation no longer suggest a
  cause. The default of `include_se_sd_confusion` is now `NULL`; `TRUE`
  also adds the reading to the multiverse, and `FALSE` does not try it.
  In
  [`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md),
  the tier “error” is now “relabelled”.
- Rows that check a p gain a `significance` column, which says whether
  the recalculated p is on the same side of .05 as the reported one:
  “same”, “reversed” or “depends” on the choices made.
  [`summary()`](https://rdrr.io/r/base/summary.html) counts and marks
  the inconsistent values that are “reversed”.
- [`recalc_prepost_r()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r.md)
  and
  [`recalc_prepost_r_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r_from_f.md)
  return `consistent = FALSE` when the implied correlation cannot lie
  between -1 and 1, even if no r was reported.
- The readings compared by `diagnose_*()` functions are no longer
  counted as failed checks. Printing and
  [`summary()`](https://rdrr.io/r/base/summary.html) list them
  separately.

### Choices added

- Hedges’ g corrected with the unequal-variance degrees of freedom, as
  the effectsize package does for a d that does not use the pooled SD
  (niche).

### Other changes

- [`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md)
  takes one `p_op` per predictor, for tables that mix “p = .04” and “p
  \< .001”.
- [`recalc_total_from_subgroups()`](https://ianhussey.github.io/recalc/reference/recalc_total_from_subgroups.md)
  and
  [`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md)
  are much faster with many subgroups (12 s to 0.1 s with 8).

### Fixes

- [`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md)
  compared the missing subgroup’s SD with the largest possible one at
  the ends of its mean’s range only, although it is larger in between.
  Correct results could be flagged.
- [`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md)
  no longer fails when `ci_methods` leaves some d formulas without a CI,
  as `ci_methods = "nct_unequal"` did.
- Fisher’s exact test on tables larger than 2 x 2. When R could not
  compute the exact p, the method was left out without a message and a
  correct p was called inconsistent. It is now estimated by simulation.
  Values that a program’s own simulation can give are also accepted, as
  a niche choice: about a third of correct ones were flagged in one
  example.
- [`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md)
  returned `consistent = FALSE` when a mean or SD was missing. A missing
  input now gives a missing verdict. The SD of a subgroup of one person
  can be `NA`, there and in
  [`recalc_total_from_subgroups()`](https://ianhussey.github.io/recalc/reference/recalc_total_from_subgroups.md).
- Values given as exact (`digits = Inf`) could be called inconsistent
  because of floating-point error in the last digits.
- `recalc_p_from_t_df(alternative = "one.sided")` flagged a correct p
  above .5, from an effect against the predicted direction.
- `recalc_mediation_p()` flagged about 2% of correct results, those in
  which one path was very strong and reported as p \< .001.
- [`recalc_ci_from_b_se()`](https://ianhussey.github.io/recalc/reference/recalc_ci_from_b_se.md)
  tries b +/- z x SE when the t distribution does not reproduce the CI,
  as a niche choice. The usual b +/- 1.96 x SE was called inconsistent.
- The unpooled z-test for two proportions tries the groups as rows and
  as columns, because entering a table the other way round changes its
  p.
- Numbers read as text or as factors work in
  [`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md),
  and other text gives an error. A p such as “\< .05” used to be dropped
  with a warning. A missing `digits` value for a reported number is an
  error in every check.
- [`summary()`](https://rdrr.io/r/base/summary.html) prints enough
  digits to show that an inconsistent value lies outside its range, and
  names explanations to rule out first.
- [`plot_multiverse_p()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_p.md)
  and
  [`plot_multiverse_d()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_d.md)
  no longer shade the gaps between methods, and no longer say “95%” for
  other confidence levels.
- Results no longer depend on `options(OutDec = ",")`.

## recalc 0.9.0

Results now say what kind of analytic choice was needed to reproduce a
reported value.

### Verdicts by tier and by software

- Every result has a `verdict`: “consistent”, “niche choice only”,
  “other software only”, “error only” or “inconsistent”. `matched_by`
  names the choices that reproduce the value, and the software known to
  make them. `consistent` is `FALSE` for “inconsistent” and for “error
  only”, which is an inconsistent value that a known misreporting would
  explain. Every tier is always run. Printing and
  [`summary()`](https://rdrr.io/r/base/summary.html) count and list the
  qualified values.
- `include_se_sd_confusion = TRUE` can no longer make a value
  consistent. It marks the values that SEs labelled as SDs would explain
  as “error only”, and the recalculated range in the results leaves that
  reading out.
- New `software` argument in the t-test, contingency-table and mediation
  checks, for the program a paper says it used.
- [`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md)
  lists the choices, their tiers, and what is known about 13 programs.

### Choices added

- Cohen’s d: SD with N as the divisor, Glass’s delta with either SD, and
  2t / sqrt(df). d CI: the noncentral-t interval with unequal variances,
  and the standard error of a corrected d as the effsize package
  computes it.
- The noncentral-t CI for a d that does not use the pooled SD is built
  from that d, as jamovi and JASP do. It was built from Student’s t.
- Odds ratio CI: the Baptista-Pike interval, which GraphPad Prism
  recommends.

### Changes to rows

- With a reported odds ratio, a reported p was judged twice, and one of
  the two rows usually called a correct p inconsistent. The “odds ratio:
  Wald p” row is gone; the Wald test is now one of the methods behind
  “chi-squared: p”.
- `recalc_mediation_p()` and `recalc_mediation()` return one row for the
  reported p instead of one per method and distribution, most of which
  called a correct p inconsistent. The rows per method are in
  [`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md).

## recalc 0.8.10

Fixes errors that gave wrong verdicts. Some results change as a result.

### Fixes

- Inequalities such as “p \< .05” are compared with the unrounded
  recalculated p in
  [`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md),
  [`recalc_independent_t_p()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_p.md),
  [`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md)
  and
  [`recalc_oddsratio()`](https://ianhussey.github.io/recalc/reference/recalc_oddsratio.md).
  The recalculated p was rounded first, so .0503 could pass as “p \<
  .05”.
- [`recalc_oddsratio()`](https://ianhussey.github.io/recalc/reference/recalc_oddsratio.md)
  judges a reported CI against each combination of CI method,
  orientation and continuity correction, as
  [`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md)
  already did. Each bound was compared with a range spanning all of
  them, which accepted impossible CIs. When both bounds are reported, a
  new row, “odds ratio: CI (both bounds from one combination)”, says
  whether one combination reproduces both.
  [`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md)
  gains `or_ci_method_intervals`.
- The `"fisher_midp_sas"` p subtracts half the probability of every
  table tied with the observed one, as SAS does, not only of the
  observed table.
- Correct results are no longer flagged where a rounding interval
  contains a turning point or passes a natural limit: a t, or a mean
  difference minus `mu`, that could be 0 (where two-sided p peaks at 1);
  SDs and SEs that round to 0; R^2 and correlations that round to 1;
  correlations that round to 0 in
  [`recalc_r2_floor_from_correlations()`](https://ianhussey.github.io/recalc/reference/recalc_r2_floor_from_correlations.md);
  betas that could be 0 in
  [`recalc_regression_from_cor_mat()`](https://ianhussey.github.io/recalc/reference/recalc_regression_from_cor_mat.md).
  [`recalc_r12_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_r12_from_betas_corrs.md)
  returns an unbounded range when it would divide by a beta that could
  be 0.
- Before a reported value is called inconsistent, the inside of the
  rounding box is searched for inputs that reproduce it, not only its
  corners. This can only clear a flag, and only when it finds such
  inputs.
- [`recalc_alpha_from_cor_sd()`](https://ianhussey.github.io/recalc/reference/recalc_alpha_from_cor_sd.md)
  finds the highest alpha when it lies between the ends of the SD
  intervals. It is also much faster with many items.
- When both SDs of a t-test round to 0, d, its CI and t have no upper
  limit, and correct values are no longer flagged.
- `mu` is the null value of M1 - M2 in both directions. With
  `direction = "m2_minus_m1"` its sign was not reversed.

## recalc 0.8.9

- New hex logo: a pocket calculator with the package name on its
  display. It is drawn by `man/figures/logo.R`, which also draws the
  website’s favicons.

## recalc 0.8.8

Closes the remaining items of the package-upkeep issue
([\#1](https://github.com/ianhussey/recalc/issues/1)).

- [`plot_multiverse_p()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_p.md)
  and
  [`plot_multiverse_d()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_d.md)
  draw the reported value, when there is one, as a dashed red line, as
  the README already said.
- `.data` is imported from ‘rlang’ (now in Imports) instead of being
  declared in
  [`utils::globalVariables()`](https://rdrr.io/r/utils/globalVariables.html).
- The test-coverage workflow no longer uploads to a coverage service. It
  reports coverage in the job summary and, on main, updates a README
  badge from a `badges` branch (as in ‘strait’).

## recalc 0.8.7

- `cran-comments.md` rewritten from today’s local macOS
  `devtools::check(remote = TRUE, manual = TRUE)` run, and explains the
  ‘strait’ Suggests.
- README links statcheck’s CRAN page; the old statcheck.io address
  returns
  404. 
- `inst/WORDLIST` adds the words the macOS spell checker flags.

## recalc 0.8.6

### Changes

- The two Shiny apps now ship with the package. `run_app("t-test")` and
  `run_app("whole-vs-subgroups")` open them, and
  [`list_apps()`](https://ianhussey.github.io/recalc/reference/run_app.md)
  lists them. Their source moved from `apps/` to `inst/apps/`, with
  folder names that have no spaces. ‘shiny’, ‘DT’ and ‘openxlsx’ join
  ‘rmarkdown’ and ‘ggplot2’ in Suggests, and
  [`run_app()`](https://ianhussey.github.io/recalc/reference/run_app.md)
  names any that are missing. The online versions are unchanged.

## recalc 0.8.5

### Fixes

- [`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md)
  works again with the current ‘strait’, which renamed the scale
  arguments of
  [`strait::sd_bounds()`](https://ianhussey.github.io/strait/reference/sd_bounds.html)
  to `scale_min` and `scale_max`. The SD-versus-scale check errored
  before.
- The
  [`?recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md)
  help page no longer shows garbled text where it describes half-open
  rounding intervals.

### CRAN preparation

- Shorter DESCRIPTION Title (under 65 characters): “Recalculation Checks
  for Reported Statistical Results”.
- The “Get started” vignette restores the user’s
  [`options()`](https://rdrr.io/r/base/options.html) when it ends.
- British spellings in the articles, and `inst/WORDLIST` brought up to
  date so
  [`spelling::spell_check_package()`](https://docs.ropensci.org/spelling/reference/spell_check_package.html)
  is clean.

## recalc 0.8.4

### Changes

- [`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md)
  now gets the largest attainable SD for the `scale_min`/`scale_max`
  check from
  [`strait::sd_bounds()`](https://ianhussey.github.io/strait/reference/sd_bounds.html),
  replacing recalc’s own Bhatia-Davis bound. strait’s bound also
  accounts for the group size, so it is sharper for small groups and can
  flag SDs the old bound passed. ‘strait’ is in Suggests: the
  SD-versus-scale check asks you to install it
  (`remotes::install_github("ianhussey/strait")`); everything else works
  without it. GRIM, GRIMMER and other bounds checks belong to ‘strait’
  and are not duplicated in recalc. \# recalc 0.8.3

### Performance

- The t-test multiverse
  ([`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md),
  [`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md),
  [`recalc_independent_t_p()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_p.md))
  is about 3.6 times faster, with bit-identical results: a full
  multiverse with `direction = "both"` takes about 0.3 s instead of 1 s.
  The noncentral-t CI bounds are computed once per distinct t statistic
  and reused across d formulas and Hedges corrections, each
  combination’s CI methods and SE formulas are computed as vectors, and
  the p multiverse no longer builds one data frame per row.

## recalc 0.8.2

### Breaking changes

- The `rounding` argument now takes the mode names of ‘roundwork’, as in
  [`roundwork::unround()`](https://lhdjung.github.io/roundwork/reference/unround.html):
  `"up_or_down"` (default; was `"either"`), `"up"` (was `"half_up"`),
  `"even"` (was `"bankers"`) and `"trunc"` (was `"truncate"`). The old
  names give an error that names the replacement.
- New modes come with it: `"down"`, `"anti_trunc"`, `"ceiling"`,
  `"floor"` and `"ceiling_or_floor"`. See
  [`?recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).
- The Shiny apps use the new names.

## recalc 0.8.1

### Internal changes

- Rounding now comes from ‘roundwork’ throughout. The interval a
  reported value could have been rounded from is
  [`roundwork::unround()`](https://lhdjung.github.io/roundwork/reference/unround.html),
  and recalculated bounds are rounded back to reporting precision with
  [`roundwork::reround()`](https://lhdjung.github.io/roundwork/reference/reround.html).
  recalc’s own offset code and its separate re-rounding helper are gone;
  [`interval_from_digits()`](https://ianhussey.github.io/recalc/reference/interval_from_digits.md)
  and
  [`reported_interval()`](https://ianhussey.github.io/recalc/reference/reported_interval.md)
  are thin wrappers that add clamping, exact counts (`digits = Inf`) and
  inequality operators. Requires ‘roundwork’ \>= 0.2.0.
- `rounding = "bankers"` now re-rounds with true round-half-to-even
  (‘roundwork’) rather than base
  [`round()`](https://rdrr.io/r/base/Round.html), which can misround
  decimal ties because of floating-point representation.
- With `rounding = "either"`, a recalculated range is rounded half down
  at its lower end and half up at its upper end, so an exact tie can go
  either way. This only matters at exact ties.
- The C4 R-squared check and the A6 single-coefficient t bound used a
  fixed half-unit tolerance; they now use the reported value’s interval,
  so `rounding = "truncate"` is honoured there too.
- [`recalc_regression_from_cor_mat()`](https://ianhussey.github.io/recalc/reference/recalc_regression_from_cor_mat.md)
  uses the same corner-enumeration engine as
  [`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md)
  instead of its own grid loop.

### Bug fixes

- A reported value with more decimals than its `digits` argument (e.g.
  `interval_from_digits(0.001, 2)`) is now an error, since the stated
  digits cannot be right.

## recalc 0.8.0

This release prepares recalc for its first CRAN submission: the
deprecated 0.6 names are gone, inputs are validated consistently,
results print a verdict, and
[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md)
checks many results at once.

### Breaking changes

- The 0.6 argument and function names that 0.7.0 deprecated are removed.
  recalc has not been released on CRAN, so the first CRAN release ships
  only the current names. The 0.7.0 entry below lists every old name
  with its replacement; an old argument name is now an “unused argument”
  error.
- [`recalc_prepost_r()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r.md)
  and
  [`recalc_change_sd_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_change_sd_from_r.md)
  take the reported value before the digits, as every other check does:
  `recalc_prepost_r(sd_pre, sd_post, sd_change, r, ...digits)` and
  `recalc_change_sd_from_r(sd_pre, sd_post, r, sd_change, ...digits)`.
  Calls that pass arguments by name are unaffected.
- Every check validates its inputs the same way. A vector where one
  value is expected is now an error that names the argument (before,
  some checks failed with `'length = 2' in coercion to 'logical(1)'` and
  others silently used the whole vector); p-values and R² must lie in
  \[0, 1\], correlations in \[-1, 1\], SDs and SEs must be 0 or more, n
  and df greater than 0, digits whole numbers of 0 or more, and counts
  whole numbers. Vectors that describe several items (subgroups,
  predictors) must have matching lengths.

### New

- [`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md)
  runs any check on every row of a data frame (one row per reported
  result, columns named after the check’s arguments) and stacks the
  results, keeping study or paper id columns. `NA` means “not reported”,
  list-columns pass vectors such as subgroup Ns, and a row that fails
  records its error instead of stopping the batch.
- Results print a one-line verdict in their header (“3 of 4 reported
  values consistent, 1 inconsistent”), and
  [`summary()`](https://rdrr.io/r/base/summary.html) lists only the
  inconsistent rows with the reported value next to the recalculated
  range. Results are still tibbles (class `recalc_tbl`), so dplyr verbs
  work as before.
- [`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md)
  and
  [`recalc_oddsratio()`](https://ianhussey.github.io/recalc/reference/recalc_oddsratio.md)
  gain `fisher_seed`, which makes simulated Fisher p-values
  (`fisher_simulate = TRUE`) reproducible without changing the caller’s
  random-number stream.

### Tests

- Test coverage rises from 85% to 94%: a full regression table checked
  against [`lm()`](https://rdrr.io/r/stats/lm.html) through
  [`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md)
  and
  [`summarise_audit()`](https://ianhussey.github.io/recalc/reference/summarise_audit.md),
  [`recalc_regression_from_cor_mat()`](https://ianhussey.github.io/recalc/reference/recalc_regression_from_cor_mat.md)
  with SDs and reported b, the subgroup SD and Bhatia-Davis paths,
  zero-cell and simulated-Fisher contingency tables, every t-test
  direction and alternative, and the multiverse plots.

### Documentation

- New articles: “Which check do I need?” (from what a paper reports to
  the function to call), “Interpreting recalc results”, and worked
  examples for contingency tables, pre-post designs and reliability, and
  mediation.

## recalc 0.7.2

- The Shiny apps in `apps/` use the 0.7.0 argument names (`p_op`,
  `conf_level`, `n`/`m`/`sd`, `overall_m`, `m_digits`) and show the
  standard result table.
- README: links to the documentation website and the Shiny apps; the
  cross-equation regression checks are no longer listed under mediation.
- `dev/ROADMAP.md` trimmed of finished items.

## recalc 0.7.1

- New documentation website at <https://ianhussey.github.io/recalc/>,
  built with pkgdown and deployed by a GitHub Actions workflow. The
  function reference is grouped by type of check.
- The worked examples for the t-test, the OLS regression checks,
  regression from a correlation matrix and the subgroup checks are now
  website articles, updated to the 0.7.0 API. The old Quarto files and
  their committed HTML outputs were removed from `vignettes/`.

## recalc 0.7.0

This release makes the API consistent across the package. Old argument
and function names still work in this release, with a deprecation
warning, and will be removed in a later one.
[`?recalc`](https://ianhussey.github.io/recalc/reference/recalc-package.md)
summarises the conventions.

### Breaking changes

- **One result shape.**
  [`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md),
  [`recalc_independent_t_p()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_p.md),
  [`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md),
  [`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md)
  and
  [`recalc_oddsratio()`](https://ianhussey.github.io/recalc/reference/recalc_oddsratio.md)
  now return the same tibble as every other check: one row per checked
  quantity with the columns `check`, `reported`, `reported_lower`,
  `reported_upper`, `recalculated_lower`, `recalculated_upper` and
  `consistent`. The list they returned before (`reproduced`,
  `p_results`, `d_results`, the method intervals) is attached to the
  result and returned by the new
  [`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md):
  replace `res$reproduced` with `multiverse(res)$reproduced`.
  [`plot_multiverse_p()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_p.md)
  and
  [`plot_multiverse_d()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_d.md)
  accept the new results.
- **Digits are required for every value supplied.** The regression
  checks
  ([`recalc_t_from_b_se()`](https://ianhussey.github.io/recalc/reference/recalc_t_from_b_se.md),
  [`recalc_f_from_r2()`](https://ianhussey.github.io/recalc/reference/recalc_f_from_r2.md),
  [`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md),
  and the others) used to default to 2 or 3 decimals; like the rest of
  the package, they now ask for the precision of every value you pass.
  Counts keep their exact default. Digits are not needed for a p
  reported as an inequality (`p_op = "lt"`).
  [`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md)
  and
  [`recalc_oddsratio()`](https://ianhussey.github.io/recalc/reference/recalc_oddsratio.md)
  no longer default `or_digits` to 2.
- `rounding` moves to the end of the argument list in the t-test and
  contingency-table checks. Calls that pass arguments by name are
  unaffected.

### Renamed arguments

- `p_operator` (`"equals"`, `"less_than"`, …) is now `p_op` (`"eq"`,
  `"lt"`, `"le"`, `"gt"`, `"ge"`) in the t-test and contingency-table
  checks, as in the other checks.
- `two_tailed` is now `alternative` (`"two.sided"` or `"one.sided"`) in
  [`recalc_p_from_t_df()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_t_df.md),
  `recalc_mediation()` and `recalc_mediation_p()`.
- The CI level is now `conf_level` (default 0.95) everywhere: it
  replaces `level`
  ([`recalc_ci_from_b_se()`](https://ianhussey.github.io/recalc/reference/recalc_ci_from_b_se.md),
  [`recalc_se_from_ci()`](https://ianhussey.github.io/recalc/reference/recalc_se_from_ci.md),
  [`recalc_regression_from_cor_mat()`](https://ianhussey.github.io/recalc/reference/recalc_regression_from_cor_mat.md),
  [`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md)),
  `alpha`
  ([`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md),
  [`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md))
  and `or_alpha`
  ([`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md)).
- Means, SDs and sample sizes are `m`, `sd` and `n`:
  [`recalc_total_from_subgroups()`](https://ianhussey.github.io/recalc/reference/recalc_total_from_subgroups.md),
  [`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md)
  and `recalc_sd_concentration()` take `n`, `m`, `sd`, `overall_m` and
  `m_digits` (were `subgroup_ns`/`reported_ns`,
  `subgroup_means`/`reported_means`, `subgroup_sds`/`reported_sds`,
  `overall_mean`, `mean_digits`);
  [`recalc_prepost_r_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r_from_f.md)
  takes `m_pre1`, `sd_pre1`, `m_post1`, `sd_post1` and the same for
  group 2 (were `m1b`, `sd1b`, `m1p`, `sd1p`, …);
  [`recalc_alpha_from_cor_sd()`](https://ianhussey.github.io/recalc/reference/recalc_alpha_from_cor_sd.md)
  takes `sd` and `sd_digits` (were `sd_vector`, `sd_vector_digits`).
- Reported values use the bare name of the quantity:
  [`recalc_regression_from_cor_mat()`](https://ianhussey.github.io/recalc/reference/recalc_regression_from_cor_mat.md)
  takes `betas`, `b` and `sd` (were `reported_betas`, `reported_b`,
  `sd_vector`),
  [`diagnose_beta_label()`](https://ianhussey.github.io/recalc/reference/diagnose_beta_label.md)
  takes `coef` (was `coef_reported`) and
  [`diagnose_r2_label()`](https://ianhussey.github.io/recalc/reference/diagnose_r2_label.md)
  takes `r2` (was `r2_reported`).
- [`summarise_audit()`](https://ianhussey.github.io/recalc/reference/summarise_audit.md)
  takes `quiet` (was `verbose`).

### Renamed functions

- `recalc_chisq_p()` is now
  [`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md),
  and `recalc_oddsratio_p()` is now
  [`recalc_oddsratio()`](https://ianhussey.github.io/recalc/reference/recalc_oddsratio.md);
  both have full argument lists instead of `...`.
- `recalc_p_model_from_r2()` is now
  [`recalc_p_from_r2()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r2.md)
  (with `p` and `p_digits` instead of `p_model` and `p_model_digits`).
- `recalc_partial_eta_from_f()` is now
  [`recalc_partial_eta2_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_partial_eta2_from_f.md)
  (with `partial_eta2` instead of `eta`).
- `recalc_r12_from_normal_eqs()` is now
  [`recalc_r12_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_r12_from_betas_corrs.md),
  and `recalc_betar_from_f()` is now
  [`recalc_f_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_f_from_betas_corrs.md).

### New

- [`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md)
  returns the full multiverse behind a t-test, chi-squared or odds-ratio
  result.
- [`interval_from_digits()`](https://ianhussey.github.io/recalc/reference/interval_from_digits.md),
  [`reported_interval()`](https://ianhussey.github.io/recalc/reference/reported_interval.md)
  and
  [`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md)
  are exported, so you can build your own rounding-aware checks.
- The mediation checks and `recalc_sd_concentration()` are marked
  experimental on their help pages.
- Help pages are grouped into families (t-tests, contingency tables,
  regression, diagnostics, mediation, reliability, pre-post designs,
  subgroups, helpers), and the regression checks’ arguments are
  documented in full.

### Bug fixes

- [`diagnose_beta_label()`](https://ianhussey.github.io/recalc/reference/diagnose_beta_label.md)
  and
  [`diagnose_p_tails()`](https://ianhussey.github.io/recalc/reference/diagnose_p_tails.md)
  ignored `rounding`; they now pass it on.

## recalc 0.6.8

### Tests

- New tests for the regression checks (model-level, single-coefficient,
  cross-equation, regression from a correlation matrix,
  [`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md)),
  the mislabel diagnostics, mediation, coefficient alpha, and the
  rounding helpers. Each check is tested on values computed from known
  population quantities: correctly rounded values must be consistent and
  clearly wrong ones must not be.

## recalc 0.6.7

### Breaking changes

- Sample sizes, numbers of predictors and degrees of freedom are now
  treated as exact counts by default. `n_digits`, `k_digits`,
  `df_digits`, `df1_digits`, `df2_digits`, `delta_k_digits` and
  `k_full_digits` default to `Inf` instead of `0` in the regression
  checks
  ([`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md),
  [`recalc_f_from_r2()`](https://ianhussey.github.io/recalc/reference/recalc_f_from_r2.md),
  [`recalc_p_from_t_df()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_t_df.md),
  and others), and `n_digits` defaults to `Inf` in
  [`recalc_total_from_subgroups()`](https://ianhussey.github.io/recalc/reference/recalc_total_from_subgroups.md),
  [`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md)
  and `recalc_sd_concentration()` instead of being required. Previously
  a reported N of 120 was treated as anything in \[119.5, 120.5\], which
  widened the recalculated intervals. Pass `n_digits = 0` to get the old
  behaviour.

### Improvements

- `recalc_chisq_p()` and its wrappers gain `quiet`, to suppress the
  messages about methods or the odds-ratio track being skipped for
  tables larger than 2x2.
- ggplot2 and scales move from Imports to Suggests: they are needed only
  by
  [`plot_multiverse_p()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_p.md)
  and
  [`plot_multiverse_d()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_d.md),
  which say so if they are missing. ggstance is no longer used.

## recalc 0.6.6

### CRAN preparation

- Every exported function now has a runnable example, including
  [`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md),
  [`recalc_independent_t_p()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_p.md),
  [`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md),
  [`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md),
  `recalc_chisq_p()`,
  [`recalc_oddsratio()`](https://ianhussey.github.io/recalc/reference/recalc_oddsratio.md),
  `recalc_oddsratio_p()`,
  [`plot_multiverse_p()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_p.md)
  and
  [`plot_multiverse_d()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_d.md).
- Internal helpers are no longer given help pages.
- `citation("recalc")` now works (new `inst/CITATION`); `CITATION.cff`
  is excluded from the build.
- DESCRIPTION: title case, `cph` role, GitHub URL, and references with
  DOIs.
- Declared the column names used by the d CI checks, removing an
  `R CMD check` NOTE.

## recalc 0.6.5

### Bug fixes

- The profile-likelihood CI of the odds ratio was wrong for tables with
  a zero cell. The logistic model is then quasi-completely separated,
  and [`confint()`](https://rdrr.io/r/stats/confint.html) returned `NA`
  for one limit and an arbitrary value for the other, which became a
  lower limit of 0 (e.g. 4/15 vs 0/15). Such tables now get the CI by
  direct inversion of the likelihood-ratio test: a finite limit (1.97 in
  that example) and an infinite one, returned as `NA` like the other CI
  methods. Tables without a zero cell still use
  [`confint()`](https://rdrr.io/r/stats/confint.html); the direct
  inversion agrees with it to within 0.1% on tables where both apply.

## recalc 0.6.4

### New features

- [`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md)
  and
  [`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md)
  now check a reported CI for d. They accepted `d_ci_lower` and
  `d_ci_upper` before but did not use them. A CI depends on every
  analytic choice, including the CI method and the SE formula, so for
  each combination of choices the range of each bound across input
  rounding is rounded to `d_digits`. `ci_lower_inbounds` and
  `ci_upper_inbounds` say whether each bound lies in that range for at
  least one combination, and `ci_inbounds` whether a single combination
  contains both. The per-combination ranges and verdicts are returned as
  `ci_method_intervals`. The t-test Shiny app shows the CI verdict.

### Improvements

- The d multiverse behind
  [`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md)
  and
  [`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md)
  is built once instead of one data frame per combination, making it
  about 8 times faster (e.g. 7,290 combinations: ~2.5 s to ~0.3 s). The
  results are identical.

## recalc 0.6.3

### Bug fixes

- [`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md)
  no longer calls the implied missing-subgroup SD impossible when the
  implied variance is negative at only some corners of the rounding box.
  It propagated the SD, so a single negative-variance corner made both
  bounds `NaN` and the row `FALSE`, even when most roundings gave a
  valid SD (e.g. 52 of 64 corners in the test case). The variance is now
  propagated: the row is `FALSE`, with `NaN` bounds, only if the
  variance is negative at every corner, and an interval that straddles 0
  gives an SD interval starting at 0.
- A missing group of exactly one participant, which has no SD, is now
  checked by whether the sum of squares left for it can be exactly 0,
  rather than by dividing by zero. Its SD bounds are `NA`.
- [`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md)
  gains `na.rm`, to leave out corners where a quantity is undefined.

## recalc 0.6.2

### Improvements

- [`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md),
  which every rounding-aware check uses, drops duplicate corners (an
  input with a zero-width interval contributes one corner, not two) and
  no longer indexes the corner grid row by row. The results are
  unchanged; checks with many inputs are much faster (e.g. six subgroups
  with SDs in
  [`recalc_total_from_subgroups()`](https://ianhussey.github.io/recalc/reference/recalc_total_from_subgroups.md):
  ~17 s to ~0.2 s).

### Documentation

- The subgroup checks
  ([`recalc_total_from_subgroups()`](https://ianhussey.github.io/recalc/reference/recalc_total_from_subgroups.md),
  [`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md),
  `recalc_sd_concentration()`) now recommend `n_digits = Inf`, treating
  sample sizes as the exact counts they are. `n_digits = 0` gives each n
  a +/-0.5 interval, which lets a reported N that differs from the sum
  of the subgroup ns by up to (k + 1)/2 pass as consistent (e.g. 16 + 16
  against a reported N of 33). The examples, the subgroup vignette, and
  the whole-vs-subgroup Shiny app (which gains an “N values are exact
  counts” option, on by default) use exact counts.

## recalc 0.6.1

### New features

- Odds-ratio multiverse for 2x2 tables, as an opt-in companion to the
  contingency-table p-value multiverse. `recalc_chisq_p()` gains an
  `include_or` switch (and auto-enables when a reported `odds_ratio` /
  `or_ci_lower` / `or_ci_upper` is supplied); `recalc_oddsratio_p()` /
  [`recalc_oddsratio()`](https://ianhussey.github.io/recalc/reference/recalc_oddsratio.md)
  are thin wrappers that enable it and list the OR columns first. The
  track reconciles the odds-ratio point estimate (unconditional and
  conditional MLE), its CI (Wald-on-log-OR, Cornfield/exact-conditional,
  mid-p exact, and profile-likelihood), and the Wald-log-OR p-value,
  with continuity correction (`or_cc` / `or_cc_apply`, including the +1
  variant) and an OR/`1/OR` orientation axis. The chi-square association
  p decision is left untouched, and the same gap-aware per-method union
  logic is used for the OR estimate and p.
- `recalc_chisq_p()` now surfaces the chi-square `statistic_min`,
  `statistic_max`, and `df` alongside each method’s p interval in
  `method_intervals`.

## recalc 0.6.0

First public release, prepared for CRAN submission.

### Features

- Independent-samples *t*-test recalculation:
  [`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md),
  [`recalc_independent_t_p()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_p.md),
  and
  [`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md)
  return the multiverse of *p*-values and Cohen’s *d* / Hedges’ *g*
  (with CIs) compatible with reported means, SDs, and *N*s, taking
  input/output rounding, Student’s vs Welch’s *t*, one- vs two-sided
  tests, and SD/SE confusion into account.
- Contingency-table recalculation:
  [`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md)
  / `recalc_chisq_p()` across Pearson, Yates, likelihood-ratio, Fisher,
  and related test variants.
- Regression checks:
  [`recalc_regression_from_cor_mat()`](https://ianhussey.github.io/recalc/reference/recalc_regression_from_cor_mat.md),
  [`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md),
  [`summarise_audit()`](https://ianhussey.github.io/recalc/reference/summarise_audit.md),
  and a family of coefficient-, effect-size-, and model-level
  recalculations
  ([`recalc_r2_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_r2_from_f.md),
  [`recalc_beta_from_b()`](https://ianhussey.github.io/recalc/reference/recalc_beta_from_b.md),
  [`recalc_semipartial_r2_from_t()`](https://ianhussey.github.io/recalc/reference/recalc_semipartial_r2_from_t.md),
  and others), plus label-confusion diagnostics
  ([`diagnose_beta_label()`](https://ianhussey.github.io/recalc/reference/diagnose_beta_label.md),
  [`diagnose_r2_label()`](https://ianhussey.github.io/recalc/reference/diagnose_r2_label.md),
  [`diagnose_p_tails()`](https://ianhussey.github.io/recalc/reference/diagnose_p_tails.md)).
- Mediation: `recalc_mediation()`, `recalc_mediation_ab()`,
  `recalc_mediation_p()`.
- Reliability:
  [`recalc_alpha_from_cor_sd()`](https://ianhussey.github.io/recalc/reference/recalc_alpha_from_cor_sd.md).
- Within-person / pre-post:
  [`recalc_prepost_r()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r.md),
  [`recalc_prepost_r_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r_from_f.md),
  [`recalc_change_sd_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_change_sd_from_r.md).
- Subgroup consistency:
  [`recalc_total_from_subgroups()`](https://ianhussey.github.io/recalc/reference/recalc_total_from_subgroups.md),
  [`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md),
  and the exploratory `recalc_sd_concentration()`.
- Visualisation:
  [`plot_multiverse_p()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_p.md)
  and
  [`plot_multiverse_d()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_d.md).

### Documentation

- Added the
  [`vignette("recalc")`](https://ianhussey.github.io/recalc/articles/recalc.md)
  getting-started guide.
