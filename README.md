# recalc <a href="https://ianhussey.github.io/recalc/"><img src="man/figures/logo.png" align="right" height="139" alt="recalc website" /></a>

<!-- badges: start -->
[![R-CMD-check](https://github.com/ianhussey/recalc/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/ianhussey/recalc/actions/workflows/R-CMD-check.yaml)
[![Test coverage](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/ianhussey/recalc/badges/coverage.json)](https://github.com/ianhussey/recalc/actions/workflows/test-coverage.yaml)

[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21439896.svg)](https://doi.org/10.5281/zenodo.21439896)
<!-- badges: end -->

`recalc` is a forensic meta-science R package for conducting trustworthiness assessments on reported rounded summary statistics using recalculation checks. 

It recalculates *p*-values and standardised effect sizes (e.g. Cohen's *d*) from reported summary and test statistics, taking into account (a) the rounding of the inputs and outputs and (b) the analytic choices a paper usually leaves unstated (e.g. Student's vs Welch's *t*; whether reported SEs may have been reported as SDs).

## The idea

A reported statistical result is not a single number. It was computed from inputs that are rounded, and via an analysis whose choices a paper rarely states in full. So a reported result is compatible with a *range* of recalculated values, not one.

`recalc` recomputes the result across the multiverse of those choices — the rounding of every input and output, Student's vs Welch's *t*, one- vs two-sided tests, SDs read as SEs, and so on — and reports the resulting interval and whether the value printed in the paper falls inside it. A result that cannot be reproduced under *any* defensible choice is thereby distinguished from one that merely depends on an unstated convention.

As a recalculation method it is conceptually related to
[statcheck](https://CRAN.R-project.org/package=statcheck).

### Where it comes from

The intellectual basis of `recalc` is Nick Brown's `f_range()` function, from his 2018 blog post
[Some quick and dirty R code for checking between-subjects F (and t) statistics](https://steamtraen.blogspot.com/2018/01/some-quick-and-dirty-r-code-for.html).
It asked which *F* or *t* values are possible once the rounding of the reported means and SDs is
taken into account. `recalc` extends that question to more statistics and to unstated analytic choices.

`f_range()` in turn used the `rpsychi` R package by Yasuyuki Okumura (v0.8, no longer on
CRAN), which calculates *t*-tests and ANOVAs from published means, SDs and sample sizes.

## Installation

`recalc` is currently available from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("ianhussey/recalc")
```

## Usage

See `vignette("recalc")` for a worked introduction, and
[Which check do I need?](https://ianhussey.github.io/recalc/articles/which-check.html)
to find the check that fits what a paper reports, and
[What recalc covers](https://ianhussey.github.io/recalc/articles/what-recalc-covers.html)
for the tests it can and cannot check, and why. The documentation website,
<https://ianhussey.github.io/recalc/>, has the full function reference and
worked examples for the t-test, regression, correlation-matrix and subgroup
checks.

### Independent-samples *t*-test

Give the reported group means, SDs, and *N*s (with the number of decimals each was reported to). The function returns the range of *p*-values and Cohen's *d* values compatible with those inputs, and checks the reported *p* and *d* against it.

``` r
library(recalc)

res <- recalc_independent_t(
  m1 = 10.3, m2 = 8.7,
  sd1 = 3.1, sd2 = 2.8,
  n1 = 50,   n2 = 48,
  m_digits  = 1,
  sd_digits = 1,
  d = 0.55, d_ci_lower = 0.20, d_ci_upper = 0.90, d_digits = 2,
  p = 0.0024, p_digits = 4
)

res                     # one row per checked quantity, with a `consistent` verdict
multiverse(res)         # every combination of choices behind it
plot_multiverse_p(res)  # every recalculated p against the reported one
plot_multiverse_d(res)
```

When nothing else reproduces a value, the check also asks whether it would be consistent if the reported SDs were SEs. Such a value is still inconsistent, with the verdict "inconsistent, fits if SE". That does not show that the SDs are SEs, because a value that is wrong for another reason can fit too. A *p* that would fit a one-tailed test is reported in the same way.

The sign of *d* or *t* depends on which mean is subtracted from which, and many papers leave it out, so a *d* that fits only with the opposite sign is consistent, and the output says so. If the paper reports *t* and its *df*, add them (`t`, `t_digits`, `df`, `df_digits`): the check then also asks whether one set of means and SDs can give *p*, *t* and *d* together.

### Many results at once

`recalc_batch()` runs a check on every row of a data frame, with columns
named after the check's arguments:

``` r
studies <- data.frame(
  study = c("Study 1", "Study 2"),
  m1 = c(10.3, 5.2), m2 = c(8.7, 4.9), sd1 = c(3.1, 1.1), sd2 = c(2.8, 1.3),
  n1 = c(50, 30), n2 = c(48, 30), p = c(0.012, 0.34)
)
res <- recalc_batch(studies, recalc_independent_t_p,
                    m_digits = 1, sd_digits = 1, p_digits = 3)
summary(res)  # which reported values were inconsistent
```

One table can hold results from many articles. Name the column that says which rows
belong together, and recalc also asks whether each article used one form of rounding,
one test and one formula throughout:

``` r
res <- recalc_batch(all_results, recalc_independent_t_p, source = "article")
recalc_sources(res)  # one row per article: its verdict, and uniform or mixed
```

### Known failure case: false precision from Excel

The digits arguments say how many decimals the article printed. If they are too large, the rounding ranges become too narrow and a correct result can come out as `inconsistent`. Excel makes this mistake easy, **above all if your own code counts the digits to fill in `m_digits`, `sd_digits`, `p_digits` and so on**, for example as columns for `recalc_batch()`.

Excel can store 3.40 as `3.3999999999999999`, although the cell shows 3.4. The extra digits appear when the value is read as text, for example with `readxl::read_excel(col_types = "text")`, or when a column mixes numbers with text such as "< .001". Code that counts digits then finds 16 or 17 decimals instead of 2.

``` r
# A correct result: means of 3.40 and 3.16, SDs of 0.83 and 0.96, p = .185
check <- function(m_digits, sd_digits) {
  recalc_independent_t_p(
    m1 = 3.40, m2 = 3.16, sd1 = 0.83, sd2 = 0.96, n1 = 50, n2 = 48,
    m_digits = m_digits, sd_digits = sd_digits, p = 0.185, p_digits = 3
  )$verdict
}
check(m_digits = 2, sd_digits = 2)
#> [1] "consistent"

# The same values with all the digits that Excel can store
m  <- sprintf("%.17g", c(3.40, 3.16))
sd <- sprintf("%.17g", c(0.83, 0.96))
m
#> [1] "3.3999999999999999" "3.1600000000000001"
count_digits <- function(x) max(nchar(sub("^[^.]*\\.?", "", x)))
check(m_digits = count_digits(m), sd_digits = count_digits(sd))   # wrong
#> [1] "inconsistent"

# Drop the false digits before counting
count_digits(as.character(signif(as.numeric(m), 15)))
#> [1] 2
```

The *t*-test checks warn that the digits are "larger than the apparent precision", as they do here. Most other checks give no warning. To avoid the problem:

- **Take the digits from the article**, not from the file, and pass them explicitly: `m_digits = 2`. The false digits in the values themselves do no harm.
- **If you must count digits**, round to 15 significant digits first, as above, and look at the result. More than three or four decimals is rare in an article.
- **Remember that Excel also drops zeros at the end**: 3.40 becomes 3.4. A count is then too low, which makes the check more lenient, so it can miss an error. Zeros can be kept by formatting the cells as text before typing the values.

### Contingency tables

``` r
counts <- matrix(c(30, 20,
                   15, 35), nrow = 2, byrow = TRUE)

recalc_chisq(counts = counts, p = 0.002, p_digits = 3)
```

All checks share the same conventions (argument names, required digits, and a
result tibble with a `consistent` column); see `?recalc`.

## Function reference

| function | purpose |
|---|---|
| **Independent-samples *t*-test** | |
| `recalc_independent_t()` | combined multiverse of *p* and *d* for an independent-samples *t*-test |
| `recalc_independent_t_p()` | *p*-value multiverse only |
| `recalc_independent_t_d()` | Cohen's *d* / Hedges' *g* and CI multiverse only |
| `plot_multiverse_p()`, `plot_multiverse_d()` | plot the *p* / *d* multiverse against the reported value |
| **Other *t*-tests and ANOVA** | |
| `recalc_paired_t()` | paired *t*-test from the mean and SD at each time, and the pre-post correlation it implies |
| `recalc_paired_d()` | Cohen's *d* of a paired *t*-test: d_z, d_av, d_rm and others |
| `recalc_one_sample_t()` | *t*, *p* and Cohen's *d* of a one-sample *t*-test, from the mean, SD, n and test value |
| `recalc_oneway_anova()` | *F*, *p* and eta-squared of a one-way ANOVA (Fisher's or Welch's) from group means, SDs and Ns |
| `recalc_twoway_anova()` | *F*, *p* and eta-squared of the main effects and interaction of a two-way between-groups ANOVA, from cell means, SDs and Ns |
| `recalc_estimate_ci_p()` | whether an estimate, its confidence interval and its *p* agree |
| **Results from counts** | |
| `recalc_percentage()` | a percentage, from its count and denominator |
| `recalc_risks()` | risk ratio, risk difference and number needed to treat, from the events or percentages in two groups |
| `recalc_diagnostic_accuracy()` | sensitivity, specificity, PPV and NPV |
| `recalc_kappa()` | Cohen's kappa, unweighted or weighted, and Fleiss' kappa, from a table of two raters |
| **Test statistics** | |
| `recalc_p_from_z()`, `recalc_p_from_chisq()` | *p*-value from a reported *z*, or from a χ² and its df (for *t* and *F*, see Regression) |
| `recalc_p_from_r()` | *p*-value from a correlation and N |
| `recalc_d_from_t()`, `recalc_v_from_chisq()` | Cohen's *d* from an independent *t* and the group sizes, and Cramér's V or phi from a χ² and N |
| **Contingency tables** | |
| `recalc_chisq()` | multiverse of chi-squared / association-test *p*-values (Pearson, Yates, likelihood-ratio, Fisher, …) |
| `recalc_oddsratio()` | multiverse of 2x2 odds ratios, their CIs and *p*-values |
| **Meta-analysis** (experimental) | |
| `recalc_meta_smd()` | pooled effect, CI, *p*, heterogeneity and prediction interval of a meta-analysis of *d* or *g*, and which method and software give all of them |
| `recalc_meta_software()` | which methods each meta-analysis program offers |
| **Regression** | |
| `recalc_regression_from_cor_mat()` | refit a linear regression from a reported correlation matrix |
| `audit_regression()`, `summarise_audit()` | run every applicable regression check and summarise it |
| `recalc_r2_from_f()`, `recalc_f_from_r2()`, `recalc_adj_r2()`, `recalc_delta_f()` | convert between R², *F*, adjusted R², and ΔF |
| `recalc_r2_from_betas_corrs()`, `recalc_r2_from_blocks()`, `recalc_r2_floor_from_correlations()` | recompute / bound R² from betas, correlations, or hierarchical blocks |
| `recalc_beta_from_b()`, `recalc_t_from_b_se()`, `recalc_ci_from_b_se()`, `recalc_se_from_ci()`, `recalc_p_from_t_df()` | coefficient-level conversions |
| `recalc_semipartial_r2_from_t()`, `recalc_p_from_f()`, `recalc_p_from_r2()` | effect-size and model-level recalculations |
| `diagnose_beta_label()`, `diagnose_r2_label()`, `diagnose_p_tails()` | flag mislabeled coefficients / R² / tail conventions |
| **Cross-equation regression** | |
| `recalc_r12_from_betas_corrs()`, `recalc_betas_from_corrs_k2()`, `recalc_f_from_betas_corrs()`, `recalc_delta_f()` | cross-equation checks |
| **Reliability** | |
| `recalc_alpha_from_cor_sd()` | recalculate Cronbach's alpha from a correlation matrix and SDs |
| **Within-person / pre-post** | |
| `recalc_prepost_r()`, `recalc_prepost_r_from_f()`, `recalc_change_sd_from_r()` | implied pre-post correlation / change-score SD |
| `recalc_partial_eta2_from_f()` | partial eta-squared from *F* |
| **Descriptive statistics and subgroups** | |
| `recalc_se_from_sd()` | standard error of a mean from its SD and N |
| `recalc_total_from_subgroups()`, `recalc_missing_subgroup()` | recover overall or missing-subgroup N / M / SD |
| **Helpers** | |
| `triangle_to_cor_matrix()` | expand a correlation triangle to a full symmetric matrix |
| `recalc_batch()` | run any check on every row of a data frame |
| `recalc_sources()` | ask whether the rows from one article or table share their rounding, test and formula |
| `recalc_choices()` | the analytic choices each check considers, how common each is, and which software makes it |
| `multiverse()` | the full multiverse behind a *t*-test, chi-squared, odds-ratio or meta-analysis result |
| `interval_from_digits()`, `reported_interval()`, `propagate_intervals()` | rounding-interval building blocks for your own checks |

## Shiny apps

Two point-and-click apps are built on the package. Online, they run entirely in your browser, so your data stays on your computer. They take a moment to start:

- Independent *t*-test: <https://ianhussey.github.io/recalc/app/t-test/>
- Whole sample versus subgroups: <https://ianhussey.github.io/recalc/app/whole-vs-subgroups/>

Both also ship with the package, so you can run them on your own computer with `run_app("t-test")` or `run_app("whole-vs-subgroups")`. They need a few suggested packages (e.g. 'shiny'); `run_app()` tells you which are missing.

## Related projects

- Mark Bolland's [`reappraised`](https://reappraised.shinyapps.io/check_p_vals_cont/) R package and Shiny app aim to do the same as this package, with different degrees of analytic flexibility.
- Different versions of between-groups Cohen's *d*: <https://rpubs.com/metinbulus/welch>
- Different versions of within-subjects Cohen's *d*: <https://github.com/ianhussey/versions-of-cohens-d>
- Extracting pre-post correlations from summary statistics <https://matthewbjane.quarto.pub/pre-post-correlations/>
- Lisa DeBruine's [`faux`](https://github.com/debruine/faux) package has some error-detection functions.
- Lisa DeBruine's [`within`](https://github.com/debruine/within) repo assesses the plausibility of a within-subject *t*-test by showing the range of possible between-timepoint correlations given the reported results.

## Suggested citation

Hussey, I. (2026). *recalc*: Trustworthiness assessments for summary statistics using recalculation checks. [Computer software]. <https://github.com/ianhussey/recalc>
[doi:10.5281/zenodo.21439896](https://doi.org/10.5281/zenodo.21439896)

## License

Code is MIT licensed © Ian Hussey (2024-2026).

Text and images are CC BY 4.0.
