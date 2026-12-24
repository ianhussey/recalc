# Package index

## Package overview and conventions

- [`recalc`](https://ianhussey.github.io/recalc/reference/recalc-package.md)
  [`recalc-package`](https://ianhussey.github.io/recalc/reference/recalc-package.md)
  : recalc: Recalculate Statistical Results from Reported Summary and
  Test Statistics
- [`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md)
  : Run a check on every row of a data frame
- [`recalc_sources()`](https://ianhussey.github.io/recalc/reference/recalc_sources.md)
  : Do the results from one source share their analytic choices?
- [`summary(`*`<recalc_tbl>`*`)`](https://ianhussey.github.io/recalc/reference/recalc_summary.md)
  [`print(`*`<summary_recalc_tbl>`*`)`](https://ianhussey.github.io/recalc/reference/recalc_summary.md)
  : Print and summarise recalc results
- [`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md)
  : The analytic choices recalc considers, their tiers, and who makes
  them
- [`run_app()`](https://ianhussey.github.io/recalc/reference/run_app.md)
  [`list_apps()`](https://ianhussey.github.io/recalc/reference/run_app.md)
  : Run a recalc Shiny app

## Independent-samples t-tests

p-values, Cohen’s d and its CI from group means, SDs and Ns, across the
multiverse of rounding and analytic choices.

- [`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md)
  : Combined multiverse of p and d for an independent-samples t-test
- [`recalc_independent_t_p()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_p.md)
  : Multiverse of independent-samples t-test p-values from summary
  statistics
- [`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md)
  : Multiverse of Cohen's d / Hedges' g and CIs from summary statistics
- [`plot_multiverse_p()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_p.md)
  : Plot multiverse of p-values
- [`plot_multiverse_d()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_d.md)
  : Plot multiverse of Cohen's d / Hedges' g and 95% CIs

## Other t-tests, ANOVA and confidence intervals

- [`recalc_paired_t()`](https://ianhussey.github.io/recalc/reference/recalc_paired_t.md)
  : Recalculate a paired t-test from the mean, SD and n at each time
- [`recalc_paired_d()`](https://ianhussey.github.io/recalc/reference/recalc_paired_d.md)
  : Recalculate Cohen's d of a paired t-test
- [`recalc_one_sample_t()`](https://ianhussey.github.io/recalc/reference/recalc_one_sample_t.md)
  : Recalculate a one-sample t-test from the mean, SD and n
- [`recalc_oneway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_oneway_anova.md)
  : Recalculate a one-way between-groups ANOVA from group means, SDs and
  Ns
- [`recalc_twoway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_twoway_anova.md)
  : Recalculate a two-way between-groups ANOVA from cell means, SDs and
  Ns
- [`recalc_estimate_ci_p()`](https://ianhussey.github.io/recalc/reference/recalc_estimate_ci_p.md)
  : Check that an estimate, its confidence interval and its p-value
  agree

## p-values and effect sizes from test statistics

Check a reported p or effect size against its statistic. For p from t
and F, see the single-coefficient and model-level checks.

- [`recalc_p_from_z()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_z.md)
  : Recalculate p from a z statistic
- [`recalc_p_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_chisq.md)
  : Recalculate p from a chi-squared statistic and its df
- [`recalc_p_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r.md)
  : Recalculate p from a correlation and its sample size
- [`recalc_d_from_t()`](https://ianhussey.github.io/recalc/reference/recalc_d_from_t.md)
  : Recalculate Cohen's d from an independent-samples t and the group
  sizes
- [`recalc_v_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_v_from_chisq.md)
  : Recalculate Cramer's V, or phi, from a chi-squared statistic

## Results from counts

Percentages, risks, diagnostic accuracy and agreement between two
raters.

- [`recalc_percentage()`](https://ianhussey.github.io/recalc/reference/recalc_percentage.md)
  : Recalculate a percentage from a count and its denominator
- [`recalc_risks()`](https://ianhussey.github.io/recalc/reference/recalc_risks.md)
  : Recalculate a risk ratio, risk difference and number needed to treat
- [`recalc_diagnostic_accuracy()`](https://ianhussey.github.io/recalc/reference/recalc_diagnostic_accuracy.md)
  : Recalculate sensitivity, specificity and predictive values
- [`recalc_kappa()`](https://ianhussey.github.io/recalc/reference/recalc_kappa.md)
  : Recalculate Cohen's kappa from a table of two raters

## Contingency tables

- [`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md)
  : Multiverse of chi-square / contingency-table p-values
- [`recalc_oddsratio()`](https://ianhussey.github.io/recalc/reference/recalc_oddsratio.md)
  : Multiverse of 2x2 odds-ratio estimates, CIs and p-values

## Meta-analysis (experimental)

Pool the reported effect sizes again, and find the method and software
that give all the reported results.

- [`recalc_meta_smd()`](https://ianhussey.github.io/recalc/reference/recalc_meta_smd.md)
  **\[experimental\]** : Recalculate a meta-analysis of standardised
  mean differences
- [`recalc_meta_software()`](https://ianhussey.github.io/recalc/reference/recalc_meta_software.md)
  **\[experimental\]** : Which software can make which kind of
  meta-analysis

## Regression audit

Run every check that a paper’s reported regression quantities allow, and
summarise the verdict.

- [`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md)
  : Run every applicable recalc check on a regression report
- [`summarise_audit()`](https://ianhussey.github.io/recalc/reference/summarise_audit.md)
  : Natural-language summary of an audit_regression() result

## Regression from a correlation matrix

- [`recalc_regression_from_cor_mat()`](https://ianhussey.github.io/recalc/reference/recalc_regression_from_cor_mat.md)
  : Recalculate a linear regression from a reported correlation matrix
- [`triangle_to_cor_matrix()`](https://ianhussey.github.io/recalc/reference/triangle_to_cor_matrix.md)
  : Convert the triangle of a correlation matrix to a full symmetric
  matrix

## Single-coefficient checks

- [`recalc_t_from_b_se()`](https://ianhussey.github.io/recalc/reference/recalc_t_from_b_se.md)
  : Recalculate t from a coefficient and its standard error
- [`recalc_p_from_t_df()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_t_df.md)
  : Recalculate a coefficient p from its t and residual df
- [`recalc_ci_from_b_se()`](https://ianhussey.github.io/recalc/reference/recalc_ci_from_b_se.md)
  : Recalculate a Wald CI from b, SE, and df
- [`recalc_se_from_ci()`](https://ianhussey.github.io/recalc/reference/recalc_se_from_ci.md)
  : Recover SE from a Wald CI and df
- [`recalc_beta_from_b()`](https://ianhussey.github.io/recalc/reference/recalc_beta_from_b.md)
  : Recalculate beta from an unstandardized coefficient and SDs
- [`recalc_t_bound_from_beta()`](https://ianhussey.github.io/recalc/reference/recalc_t_bound_from_beta.md)
  : Upper bound on \|t\| from standardized beta, R^2, N, k
- [`recalc_semipartial_r2_from_t()`](https://ianhussey.github.io/recalc/reference/recalc_semipartial_r2_from_t.md)
  : Recalculate squared semipartial (= Delta R^2) from t, R^2, df

## Model-level checks

- [`recalc_f_from_r2()`](https://ianhussey.github.io/recalc/reference/recalc_f_from_r2.md)
  : Recalculate F from R^2, N, k
- [`recalc_r2_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_r2_from_f.md)
  : Recalculate R^2 from F, N, k
- [`recalc_p_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_f.md)
  : Recalculate omnibus model p from F and df
- [`recalc_p_from_r2()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r2.md)
  : Recover model p from R^2 directly (composition: B1 -\> B2)
- [`recalc_adj_r2()`](https://ianhussey.github.io/recalc/reference/recalc_adj_r2.md)
  : Recalculate adjusted R^2 from R^2, N, k
- [`recalc_delta_f()`](https://ianhussey.github.io/recalc/reference/recalc_delta_f.md)
  : Recalculate Delta F for a hierarchical R^2 increment

## Cross-equation checks

- [`recalc_r2_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_r2_from_betas_corrs.md)
  : Recalculate R^2 from standardized betas and zero-order correlations
- [`recalc_r2_from_blocks()`](https://ianhussey.github.io/recalc/reference/recalc_r2_from_blocks.md)
  : Recalculate R^2 from a sequence of hierarchical Delta R^2 blocks
- [`recalc_r2_floor_from_correlations()`](https://ianhussey.github.io/recalc/reference/recalc_r2_floor_from_correlations.md)
  : Lower bound on R^2 from zero-order correlations
- [`recalc_r12_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_r12_from_betas_corrs.md)
  : Two derivations of r_12 from k = 2 standardized normal equations
- [`recalc_betas_from_corrs_k2()`](https://ianhussey.github.io/recalc/reference/recalc_betas_from_corrs_k2.md)
  : Recalculate k = 2 standardized betas from the three correlations
- [`recalc_f_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_f_from_betas_corrs.md)
  : Cross-check the beta-r decomposition against F (no R^2 needed)

## Label-confusion diagnostics

- [`diagnose_beta_label()`](https://ianhussey.github.io/recalc/reference/diagnose_beta_label.md)
  : Diagnose whether a coefficient column is standardized or
  unstandardized
- [`diagnose_r2_label()`](https://ianhussey.github.io/recalc/reference/diagnose_r2_label.md)
  : Diagnose whether a reported "R^2" is actually adjusted R^2
- [`diagnose_p_tails()`](https://ianhussey.github.io/recalc/reference/diagnose_p_tails.md)
  : Compare one-tailed and two-tailed p interpretations for a reported p

## Descriptive statistics

- [`recalc_se_from_sd()`](https://ianhussey.github.io/recalc/reference/recalc_se_from_sd.md)
  : Recalculate the standard error of a mean from its SD and n

## Whole sample versus subgroups

- [`recalc_total_from_subgroups()`](https://ianhussey.github.io/recalc/reference/recalc_total_from_subgroups.md)
  : Recalculate overall N, mean, and SD from subgroup statistics
- [`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md)
  : Derive the implied N, mean, and SD of an unreported subgroup

## Pre-post designs

- [`recalc_prepost_r()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r.md)
  : Implied pre-post (within-person) correlation from reported SDs
- [`recalc_prepost_r_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r_from_f.md)
  : Implied common pre-post correlation from a 2x2 RM-ANOVA interaction
  F
- [`recalc_change_sd_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_change_sd_from_r.md)
  : Change-score SD expected for a given pre-post correlation (reverse
  direction)
- [`recalc_partial_eta2_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_partial_eta2_from_f.md)
  : Recalculate partial eta-squared from an F statistic

## Reliability

- [`recalc_alpha_from_cor_sd()`](https://ianhussey.github.io/recalc/reference/recalc_alpha_from_cor_sd.md)
  : Recalculate Cronbach's alpha from a correlation matrix and SD vector

## Rounding helpers

- [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md)
  : Rounding modes accepted package-wide

- [`interval_from_digits()`](https://ianhussey.github.io/recalc/reference/interval_from_digits.md)
  :

  Rounding interval implied by a value reported to `digits` decimal
  places

- [`reported_interval()`](https://ianhussey.github.io/recalc/reference/reported_interval.md)
  : Reported interval implied by a value, its digits, and the comparison
  op

- [`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md)
  : Propagate input rounding intervals through a function by corner
  enumeration

- [`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md)
  : Detailed multiverse behind a recalculation
