# Which check do I need?

Start from what the paper reports. Each row below names the check that
uses those numbers and the smallest set of inputs it needs. Every check
also needs the number of decimals each value was reported to
(`*_digits`); counts such as N are treated as exact. If a result fits no
row, see [What recalc covers, and what it does
not](https://ianhussey.github.io/recalc/articles/what-recalc-covers.md).

| The paper reports | Check | Minimum inputs |
|----|----|----|
| One mean, SD and N, tested against a fixed value such as a scale midpoint | [`recalc_one_sample_t()`](https://ianhussey.github.io/recalc/reference/recalc_one_sample_t.md) | `m`, `sd`, `n`, `mu`, plus `t`, `p` or `d` |
| Two group means, SDs and Ns, with a *p* and/or Cohen’s *d* | [`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md) (or `_p()`, `_d()`) | `m1`, `m2`, `sd1`, `sd2`, `n1`, `n2`, plus `p` or `d` |
| Means, SDs and Ns of three or more groups, with a one-way ANOVA | [`recalc_oneway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_oneway_anova.md) | `m`, `sd`, `n`, plus `f`, `p` or `eta2` |
| Mean, SD and N of every cell of a two-way design, with a between-groups ANOVA | [`recalc_twoway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_twoway_anova.md) | `m`, `sd`, `n` as matrices, plus `f`, `p` or `eta2` |
| Mean and SD at two times (or of the change) and N, with a paired *t*-test | [`recalc_paired_t()`](https://ianhussey.github.io/recalc/reference/recalc_paired_t.md) | `m1`, `m2`, `sd1`, `sd2` (or `m_diff`, `sd_diff`), `n`, plus `t` or `p` |
| Cohen’s *d* with a paired *t*-test | [`recalc_paired_d()`](https://ianhussey.github.io/recalc/reference/recalc_paired_d.md) | `d`, `n`, `t`; plus `m1`, `m2`, `sd1`, `sd2` if known |
| Cohen’s *d*, an independent *t* and the group sizes, but no means and SDs | [`recalc_d_from_t()`](https://ianhussey.github.io/recalc/reference/recalc_d_from_t.md) | `t`, `n1`, `n2`, `d` |
| A mean difference, coefficient or ratio with its CI and *p* | [`recalc_estimate_ci_p()`](https://ianhussey.github.io/recalc/reference/recalc_estimate_ci_p.md) | two of `estimate`, `ci` and `p` (`ci` is needed), `scale` |
| A 2x2 or larger table of counts, or two proportions and Ns, with a *p* | [`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md) | `counts` (or `prop1`, `prop2`, `n1`, `n2`) and `p` |
| A 2x2 table with an odds ratio and CI | [`recalc_oddsratio()`](https://ianhussey.github.io/recalc/reference/recalc_oddsratio.md) | `counts` (or proportions) and `odds_ratio` |
| A count and its percentage | [`recalc_percentage()`](https://ianhussey.github.io/recalc/reference/recalc_percentage.md) | `count`, `n`, `percent` |
| Events and Ns (or percentages and Ns) of two groups, with a risk ratio, risk difference or NNT | [`recalc_risks()`](https://ianhussey.github.io/recalc/reference/recalc_risks.md) | `events1`, `n1`, `events2`, `n2` (or `prop1`, `prop2`), plus `rr`, `rd` or `nnt` |
| True and false positives and negatives, with sensitivity, specificity, PPV or NPV | [`recalc_diagnostic_accuracy()`](https://ianhussey.github.io/recalc/reference/recalc_diagnostic_accuracy.md) | `tp`, `fn`, `fp`, `tn`, plus the reported values |
| A table of two raters with Cohen’s kappa | [`recalc_kappa()`](https://ianhussey.github.io/recalc/reference/recalc_kappa.md) | `counts`, `kappa` |
| A *t* statistic and df with a *p* | [`recalc_p_from_t_df()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_t_df.md) | `t`, `df`, `p` |
| A *z* statistic with a *p* (not an exact *p* from a rank test) | [`recalc_p_from_z()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_z.md) | `z`, `p` |
| A χ² statistic and df with a *p*, but no table of counts | [`recalc_p_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_chisq.md) | `chi2`, `df`, `p` |
| A χ² statistic and N with Cramér’s V or phi, but no table of counts | [`recalc_v_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_v_from_chisq.md) | `chi2`, `n`, `v` (and `n_rows`, `n_cols`) |
| A correlation and N with a *p*, or with stars | [`recalc_p_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r.md) | `r`, `n`, `p` |
| The SD and SE of the same mean, and N | [`recalc_se_from_sd()`](https://ianhussey.github.io/recalc/reference/recalc_se_from_sd.md) | `sd`, `n`, `se` |
| A coefficient and its SE (and *t*, CI) | [`recalc_t_from_b_se()`](https://ianhussey.github.io/recalc/reference/recalc_t_from_b_se.md), [`recalc_ci_from_b_se()`](https://ianhussey.github.io/recalc/reference/recalc_ci_from_b_se.md) | `b`, `se`, and `t` or `ci` |
| An unstandardised *b* and the SDs of X and Y, with a beta | [`recalc_beta_from_b()`](https://ianhussey.github.io/recalc/reference/recalc_beta_from_b.md) | `b`, `sd_x`, `sd_y`, `beta` |
| A model R², N and number of predictors, with *F* or *p* | [`recalc_f_from_r2()`](https://ianhussey.github.io/recalc/reference/recalc_f_from_r2.md), [`recalc_p_from_r2()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r2.md) | `r2`, `n`, `k`, plus `f` or `p` |
| A whole regression table (any subset of b, SE, t, p, CI, beta, R², F, correlations) | [`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md), then [`summarise_audit()`](https://ianhussey.github.io/recalc/reference/summarise_audit.md) | whatever the table reports |
| A correlation matrix and N, with regression coefficients | [`recalc_regression_from_cor_mat()`](https://ianhussey.github.io/recalc/reference/recalc_regression_from_cor_mat.md) | `formula`, `cor_mat`, `n`, plus `betas` (and `sd`, `b`) |
| A correlation matrix and SDs of scale items, with Cronbach’s alpha | [`recalc_alpha_from_cor_sd()`](https://ianhussey.github.io/recalc/reference/recalc_alpha_from_cor_sd.md) | `cor_mat`, `sd`, `alpha` |
| Overall N, M, SD and the same by subgroup | [`recalc_total_from_subgroups()`](https://ianhussey.github.io/recalc/reference/recalc_total_from_subgroups.md) | `n`, `m` (and `sd`), `overall_n`, `overall_m` (and `overall_sd`) |
| Overall statistics and all but one subgroup | [`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md) | `n`, `m`, `overall_n`, `overall_m` |
| A forest plot or table with *d* or *g* of each study, and its SE, variance or CI, with the pooled result (experimental) | [`recalc_meta_smd()`](https://ianhussey.github.io/recalc/reference/recalc_meta_smd.md) | `d`, one of `se`, `variance` or `d_ci_lower` and `d_ci_upper`, plus any of `estimate`, `ci`, `p`, `q`, `i2`, `tau2`, `prediction` |
| Pre, post and change-score SDs | [`recalc_prepost_r()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r.md) | `sd_pre`, `sd_post`, `sd_change` |
| Pre and post M, SD, N per group, with a group × time *F* | [`recalc_prepost_r_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r_from_f.md) | `f`, the pre/post M and SD per group, `n1`, `n2` |

## Checking many results at once

Every check takes one reported result. To check a table of results, put
one result per row in a data frame, with columns named after the check’s
arguments, and use
[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md):

``` r

library(recalc)

studies <- data.frame(
  study = c("Study 1", "Study 2", "Study 3"),
  m1 = c(10.3, 5.2, 3.1), m2 = c(8.7, 4.9, 2.6),
  sd1 = c(3.1, 1.1, 0.9), sd2 = c(2.8, 1.3, 0.8),
  n1 = c(50, 30, 24), n2 = c(48, 30, 25),
  p = c(0.012, 0.034, 0.04)
)

res <- recalc_batch(studies, recalc_independent_t_p,
                    m_digits = 1, sd_digits = 1, p_digits = 3)
summary(res)
#> recalc: 2 of 3 reported values consistent, 1 inconsistent (1 on the other side of p = .05)
#> 
#> Inconsistent:
#>   t-test: p: reported 0.034, recalculated [0.1848, 0.5392]; off by 151 in the last digit; on the other side of p = .05
#> 
#> Before reading these as errors in the paper, check the values you entered, and
#> whether the paper used a smaller n, covariates, weights, corrected p-values or
#> another analysis that recalc does not try.
```

[`summary()`](https://rdrr.io/r/base/summary.html) lists only the
reported values that the recalculation could not reproduce: here Study
2’s *p* = .034, which its means, SDs and Ns cannot produce under any
rounding or choice of t-test. The [interpretation
guide](https://ianhussey.github.io/recalc/articles/interpreting-results.md)
explains what that does and does not mean.

If the data frame holds results from several articles or tables, name
the column that says which. Each source then also gets an answer to
whether one form of rounding, one test and one formula explain all its
rows ([rules 11 to
14](https://ianhussey.github.io/recalc/articles/decision-rules.md)):

``` r

studies$article <- c("A", "B", "A")
recalc_batch(studies, recalc_independent_t_p, source = "article",
             m_digits = 1, sd_digits = 1, p_digits = 3) |>
  recalc_sources()
#> # A tibble: 2 × 7
#>   article  rows values inconsistent verdict      uniformity   mixed_in
#>   <chr>   <int>  <int>        <int> <chr>        <chr>        <chr>   
#> 1 A           2      2            0 consistent   uniform      NA      
#> 2 B           1      1            1 inconsistent not compared NA
```
