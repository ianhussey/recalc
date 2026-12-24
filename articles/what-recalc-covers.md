# What recalc covers, and what it does not

This page lists the tests and quantities that recalc can check, and the
common ones that it cannot, with the reason. To find the right check for
a particular result, see [Which check do I
need?](https://ianhussey.github.io/recalc/articles/which-check.md).

A recalculation needs three things:

1.  **The article prints the numbers that the result depends on.** Group
    means, SDs and Ns are usually enough for an independent *t*-test,
    but not for a repeated-measures ANOVA.
2.  **The number of possible methods is small.** recalc tries the
    choices an article leaves open. If there are too many, almost any
    value fits.
3.  **The result can be repeated.** A bootstrapped *p* cannot be
    calculated from summary statistics.

Most of the gaps below come from the first point.

## What recalc can check

### Comparing groups, or one group with a fixed value

| Test or quantity | Values checked | Variants considered | Function |
|----|----|----|----|
| One-sample *t*-test | *t*, *p*, Cohen’s *d* | denominators and small-sample corrections of *d*; the CI of *d* is not checked yet | [`recalc_one_sample_t()`](https://ianhussey.github.io/recalc/reference/recalc_one_sample_t.md) |
| Independent-samples *t*-test | *p*, *t*, df | Student’s, Welch’s | [`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md) |
| Cohen’s *d*, Hedges’ *g*, Glass’s delta | estimate, CI | several denominators, small-sample corrections and CI methods | [`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md) |
| One-way between-groups ANOVA | *F*, *p*, error df, eta-squared | Fisher’s, Welch’s | [`recalc_oneway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_oneway_anova.md) |
| Two-way between-groups ANOVA | *F*, *p*, error df, eta-squared, for each main effect and the interaction | types I, II and III sums of squares; partial or whole eta-squared | [`recalc_twoway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_twoway_anova.md) |

### Repeated measures

| Test or quantity | Values checked | What it needs | Function |
|----|----|----|----|
| Paired *t*-test | *t*, *p*, mean and SD of the change | M and SD at each time, or of the change; the correlation helps but is not required | [`recalc_paired_t()`](https://ianhussey.github.io/recalc/reference/recalc_paired_t.md) |
| Cohen’s *d* of a paired *t*-test | *d*, as d_(z), d_(av), d_(rm) or divided by one SD, with or without Hedges’ correction | *t* and N for d_(z); also the means and SDs for the others | [`recalc_paired_d()`](https://ianhussey.github.io/recalc/reference/recalc_paired_d.md) |
| Pre-post correlation | whether it is possible, and a reported *r* | SDs of pre, post and change | [`recalc_prepost_r()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r.md) |
| Group × time interaction, two groups and two times | the correlation that *F* implies | M and SD at each time, and N, per group | [`recalc_prepost_r_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r_from_f.md) |
| SD of a change score | reported SD | SDs of pre and post, and *r* | [`recalc_change_sd_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_change_sd_from_r.md) |

### Counts and proportions

| Test or quantity | Values checked | Variants considered | Function |
|----|----|----|----|
| Test of association in a table of counts | *p*, chi-squared | Pearson, Yates, likelihood ratio, N − 1, Fisher’s exact and mid-*p*, unpooled *z*-test | [`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md) |
| Odds ratio of a 2x2 table | estimate, CI, *p* | two estimators, five kinds of CI | [`recalc_oddsratio()`](https://ianhussey.github.io/recalc/reference/recalc_oddsratio.md) |
| Percentage | percentage, from a count and its denominator | none; names the denominators that would fit | [`recalc_percentage()`](https://ianhussey.github.io/recalc/reference/recalc_percentage.md) |
| Risk ratio, risk difference, number needed to treat | estimates; the CIs are not checked yet | either order of the groups, calculated from rounded percentages, NNT rounded up, 0.5 added if a group has no events | [`recalc_risks()`](https://ianhussey.github.io/recalc/reference/recalc_risks.md) |
| Diagnostic accuracy | sensitivity, specificity, positive and negative predictive value | none | [`recalc_diagnostic_accuracy()`](https://ianhussey.github.io/recalc/reference/recalc_diagnostic_accuracy.md) |
| Agreement of two raters | Cohen’s kappa | unweighted, linear and quadratic weights, Fleiss’ kappa | [`recalc_kappa()`](https://ianhussey.github.io/recalc/reference/recalc_kappa.md) |

The tests of association, the odds ratio and the risks can also be
checked from two proportions and their Ns.

### Meta-analysis

| Test or quantity | Values checked | Variants considered | Function |
|----|----|----|----|
| Pooled *d* or *g*, from the effect size of each study and its SE, variance or CI (experimental) | estimate, CI, *p*, Q and its *p*, I², τ², τ, prediction interval, study weights | common-effect model and seven estimators of τ²; four kinds of CI, two of I², five of prediction interval | [`recalc_meta_smd()`](https://ianhussey.github.io/recalc/reference/recalc_meta_smd.md) |

One combination of variants has to give all the values.
[`recalc_meta_smd()`](https://ianhussey.github.io/recalc/reference/recalc_meta_smd.md)
names the combinations that do, and the software known to make them. The
effect sizes of the studies are taken as given. Multilevel and Bayesian
models, robust variance estimation, meta-regression and corrections for
publication bias are not covered.

This check is experimental: it was tested on simulated meta-analyses,
but not yet on published ones, and its arguments and results may change.

### Linear regression

| Test or quantity | Values checked | Function |
|----|----|----|
| One coefficient | *t*, *p*, CI, beta, squared semipartial correlation | [`recalc_t_from_b_se()`](https://ianhussey.github.io/recalc/reference/recalc_t_from_b_se.md), [`recalc_p_from_t_df()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_t_df.md), [`recalc_ci_from_b_se()`](https://ianhussey.github.io/recalc/reference/recalc_ci_from_b_se.md), [`recalc_beta_from_b()`](https://ianhussey.github.io/recalc/reference/recalc_beta_from_b.md), [`recalc_t_bound_from_beta()`](https://ianhussey.github.io/recalc/reference/recalc_t_bound_from_beta.md), [`recalc_semipartial_r2_from_t()`](https://ianhussey.github.io/recalc/reference/recalc_semipartial_r2_from_t.md) |
| The model | R², adjusted R², *F*, *p*, change in *F* between blocks | [`recalc_f_from_r2()`](https://ianhussey.github.io/recalc/reference/recalc_f_from_r2.md), [`recalc_r2_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_r2_from_f.md), [`recalc_p_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_f.md), [`recalc_p_from_r2()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r2.md), [`recalc_adj_r2()`](https://ianhussey.github.io/recalc/reference/recalc_adj_r2.md), [`recalc_r2_from_blocks()`](https://ianhussey.github.io/recalc/reference/recalc_r2_from_blocks.md), [`recalc_delta_f()`](https://ianhussey.github.io/recalc/reference/recalc_delta_f.md) |
| Coefficients against the correlations | betas, R², *F* and the correlation between two predictors | [`recalc_r2_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_r2_from_betas_corrs.md), [`recalc_f_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_f_from_betas_corrs.md), [`recalc_r2_floor_from_correlations()`](https://ianhussey.github.io/recalc/reference/recalc_r2_floor_from_correlations.md), [`recalc_betas_from_corrs_k2()`](https://ianhussey.github.io/recalc/reference/recalc_betas_from_corrs_k2.md), [`recalc_r12_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_r12_from_betas_corrs.md) |
| Refitting from a correlation matrix | beta and *b*; also calculates their CIs, *t* and *p* | [`recalc_regression_from_cor_mat()`](https://ianhussey.github.io/recalc/reference/recalc_regression_from_cor_mat.md) |
| Mislabelled columns | *b* as beta, adjusted R² as R², one-tailed *p* as two-tailed | [`diagnose_beta_label()`](https://ianhussey.github.io/recalc/reference/diagnose_beta_label.md), [`diagnose_r2_label()`](https://ianhussey.github.io/recalc/reference/diagnose_r2_label.md), [`diagnose_p_tails()`](https://ianhussey.github.io/recalc/reference/diagnose_p_tails.md) |

[`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md)
runs most of these at once on whatever a regression table reports.

The checks against correlations assume that both tables describe the
same people. If the correlations use all available data and the
regression only complete cases, correct coefficients can be flagged.

### Checks that work for many tests

These need no group statistics, so they also apply to parts of the
analyses that recalc cannot recalculate in full.

| Check | Applies to | Function |
|----|----|----|
| Estimate, CI and *p* agree | mean differences, coefficients, and odds, risk and hazard ratios, also if adjusted for covariates | [`recalc_estimate_ci_p()`](https://ianhussey.github.io/recalc/reference/recalc_estimate_ci_p.md) |
| *p* from *t* and its df | any *t*-test | [`recalc_p_from_t_df()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_t_df.md) |
| *p* from *F* and its two df | any *F*-test, including repeated measures and corrected df | [`recalc_p_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_f.md) |
| *p* from *z* | any *z*-test, such as a Wald *z* or the asymptotic *p* of a rank test | [`recalc_p_from_z()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_z.md) |
| *p* from chi-squared and its df | likelihood-ratio, Wald, Kruskal-Wallis and Friedman tests, the fit of a structural equation model, and tables whose counts are not printed | [`recalc_p_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_chisq.md) |
| *p* from *r* and N | Pearson and partial correlations; Spearman’s if the *p* is not exact. For results written in APA style in the text, [statcheck](https://CRAN.R-project.org/package=statcheck) does this automatically | [`recalc_p_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r.md) |
| Cohen’s *d* from *t* and the group sizes | independent *t*-tests without means and SDs | [`recalc_d_from_t()`](https://ianhussey.github.io/recalc/reference/recalc_d_from_t.md) |
| Cramér’s V or phi from chi-squared and N | tables whose counts are not printed | [`recalc_v_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_v_from_chisq.md) |
| Partial eta-squared from *F* and its df | any effect in an ANOVA | [`recalc_partial_eta2_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_partial_eta2_from_f.md) |

### Descriptive statistics and reliability

| Quantity | Values checked | Function |
|----|----|----|
| Standard error of a mean | SE, from the SD and N | [`recalc_se_from_sd()`](https://ianhussey.github.io/recalc/reference/recalc_se_from_sd.md) |
| Whole sample against its subgroups | overall N, mean and SD | [`recalc_total_from_subgroups()`](https://ianhussey.github.io/recalc/reference/recalc_total_from_subgroups.md) |
| A subgroup that was not reported | whether its N, mean and SD are possible | [`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md) |
| Cronbach’s alpha | alpha, from item correlations and SDs | [`recalc_alpha_from_cor_sd()`](https://ianhussey.github.io/recalc/reference/recalc_alpha_from_cor_sd.md) |

### Several results from one article

[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md)
runs any check on a whole table of results. With its `source` argument
it also asks whether one form of rounding, one test and one formula
explain all the results from an article; see [How recalc
decides](https://ianhussey.github.io/recalc/articles/decision-rules.md).

## What recalc does not check

“Still possible” names the parts of such an analysis that the checks
above do cover.

### The article rarely prints enough

| Analysis | What is usually missing | Still possible |
|----|----|----|
| Repeated-measures ANOVA with three or more times | the correlations between the times | *p* and partial eta-squared from *F* and its df |
| Mixed (between-within) ANOVA beyond two groups and two times, and its main effects | the same correlations, in each group | the same |
| ANCOVA, such as post-test scores adjusted for baseline | the correlation of the covariate with the outcome, and the covariate means if only adjusted means are printed | estimate, CI and *p*; *p* from *F* |
| Mixed (multilevel) models and GEE | the variance components, the correlation structure and how df were calculated | estimate, CI and *p* |
| Regression with covariates, without a correlation matrix | the correlations between the predictors | the checks of each coefficient and of R² and *F* |
| Logistic, Poisson and Cox models with covariates | the individual data, which the model is fitted to | estimate, CI and *p* |
| Kaplan-Meier curves and log-rank tests | the time of each event and dropout | the CI and *p* of a hazard ratio; *p* from the chi-squared of a log-rank test |
| Mann-Whitney, Wilcoxon and Kruskal-Wallis tests | the ranks: medians or means do not determine them | *p* from a printed *z* or chi-squared, unless the *p* is exact |
| McNemar’s test | how many people changed in each direction, if only the two percentages are printed | *p* from a printed chi-squared |
| Cluster-randomised trials | the intraclass correlation, or the cluster sizes | estimate, CI and *p* |
| Factor analysis and structural equation models | the full covariance matrix, for the loadings and paths | *p* of the model fit from its chi-squared |

**Why repeated measures are so hard.** The test depends on how much
people’s *changes* vary, and not on how much people vary at each time.
The two are linked by the correlation between the times:

``` math
SD_{change}^2 = SD_1^2 + SD_2^2 - 2 r \, SD_1 SD_2
```

Articles usually print the SD at each time, and rarely *r* or the SD of
the change. With two times only one number is missing, so
[`recalc_paired_t()`](https://ianhussey.github.io/recalc/reference/recalc_paired_t.md)
can try every correlation from -1 to 1 and show the one that the result
implies. This avoids flagging correct results, but it misses many
errors. In one simulation, a *t* that was 10% too large was caught in 1%
of cases without the correlation and in 52% with it. With three times
there are three unknown correlations, and with four there are six. A
check that allowed every combination would have the same weakness.

Assuming a typical correlation is no solution, because published ones
vary widely; see [Pre-post designs and
reliability](https://ianhussey.github.io/recalc/articles/prepost-and-reliability.md).

### The result cannot be repeated, or depends on too many choices

| Analysis | Why not |
|----|----|
| Bootstrapped and permutation *p*-values and CIs | They are calculated by resampling the individual data |
| Indirect effects in mediation analyses | Most are now tested by bootstrapping. The estimate, CI and *p* of each separate path can still be checked |
| Bayesian estimates and credible intervals | They depend on the prior and the full model, and often on simulation |
| Results after multiple imputation | They combine several filled-in datasets that the article does not show |
| Weighted survey estimates | They depend on each person’s weight |
| Machine-learning results | They depend on the data, the tuning and random splits |

### The numbers are often printed, but there is no check yet

These could be recalculated in principle. Being on this list does not
mean that a check is planned.

| Analysis | Difficulty |
|----|----|
| Between-groups ANOVA with three or more factors | With unequal group sizes, the result depends on the type of sums of squares, and articles rarely print the statistics of every cell |
| Contrasts and post hoc tests after an ANOVA | They can use the error term of the whole ANOVA and one of many corrections for multiple tests. [`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md) covers only separate *t*-tests |
| Confidence intervals of effect sizes for paired designs, of *d* from *t*, of Cramér’s V, of correlations, and of risks, diagnostic accuracy and kappa from counts | There are many ways to calculate them. This is complicated and left for a later version |
| Conversions between types of effect size, such as an odds ratio to *d* | They need assumptions that the article does not test. The [guide by Jané et al.](https://matthewbjane.quarto.pub/) and the effectsize and metaConvert packages cover them |
| Meta-analysis of odds ratios, risk ratios and correlations | Mantel-Haenszel and Peto methods need the counts, and results are pooled on a transformed scale. [`recalc_meta_smd()`](https://ianhussey.github.io/recalc/reference/recalc_meta_smd.md) fits only effect sizes with a symmetric interval |

### Other kinds of check

recalc asks whether reported results follow from each other. It does not
ask whether a mean or SD is possible for its N and scale (GRIM, GRIMMER
and bounds checks), except for a missing subgroup.
[strait](https://github.com/ianhussey/strait) does that. Nor does it
look at raw data, or judge whether the analysis was a good choice.

## A result that is not covered

“Not covered” says nothing about whether a result is right. If the
missing number exists, such as the SD of the change scores, it may be in
a supplement, a table of another article on the same data or the shared
data, or the authors may provide it. A result of a type that recalc
covers can also be outside its reach, for example if the test used fewer
people than the table of means. [Interpreting recalc
results](https://ianhussey.github.io/recalc/articles/interpreting-results.md)
lists such cases.
