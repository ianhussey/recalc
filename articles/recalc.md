# Getting started with recalc

``` r

library(recalc)
```

## The idea

A reported statistical result is not a single number. The inputs it was
computed from are rounded, and the analysis that produced it involved
choices that a paper usually does not state (Student’s vs Welch’s *t*,
one- vs two-sided, and so on). `recalc` recomputes the result across the
*multiverse* of those choices and reports the resulting interval, then
checks whether the value printed in the paper falls inside it.

## Independent-samples *t*-test

Given the reported group means, SDs, and *N*s (with the number of
decimals each was reported to),
[`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md)
returns the range of *p*-values and Cohen’s *d* values compatible with
those inputs, and compares them against the reported *p* and *d*.

``` r

res <- recalc_independent_t(
  m1 = 10.3, m2 = 8.7,
  sd1 = 3.1, sd2 = 2.8,
  n1 = 50,   n2 = 48,
  m_digits  = 1,
  sd_digits = 1,
  d = 0.55, d_ci_lower = 0.20, d_ci_upper = 0.90, d_digits = 2,
  p = 0.0024, p_digits = 4
)

res
#> # A tibble: 5 × 11
#> # recalc:   3 of 5 reported values consistent (1 only with a niche choice), 2
#> #   inconsistent (1 would be consistent if the test were one-tailed)
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 t-test: p              0.0024        0.00235        0.00245            0.00463
#> 2 t-test: d              0.55          0.545          0.555              0.469  
#> 3 t-test: d CI lower     0.2           0.195          0.205              0.0658 
#> 4 t-test: d CI upper     0.9           0.895          0.905              0.844  
#> 5 t-test: d CI (both …  NA             0.2            0.9               NA      
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
```

Every check in the package returns a tibble like this one, with one row
per checked quantity. `reported_lower` and `reported_upper` give the
interval the reported value could have been rounded from,
`recalculated_lower` and `recalculated_upper` the range of values the
multiverse produces, and `consistent` says whether the two overlap. The
full multiverse behind the rows (every combination of choices and its
value) is available with `multiverse(res)`.

If you only care about one side,
[`recalc_independent_t_p()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_p.md)
and
[`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md)
return the *p*-value and effect-size multiverses on their own.

### Visualising the multiverse

[`plot_multiverse_p()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_p.md)
and
[`plot_multiverse_d()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_d.md)
show every recalculated value against the reported one, so a result that
is only reproducible under a narrow set of choices is easy to spot.

``` r

plot_multiverse_p(res)
```

![](recalc_files/figure-html/plots-1.png)

``` r

plot_multiverse_d(res)
```

![](recalc_files/figure-html/plots-2.png)

### Sign, mixed decimals, and *t*

Papers often print *d* or *t* without its sign. If a value does not fit
mean 1 minus mean 2, the check also tries the other order. A value that
then fits is consistent, and `matched_by` begins with “opposite sign”.
Set `direction` if the paper says which mean was subtracted.

`m_digits` and `sd_digits` take one number for each group when the
groups have different decimals. When *t* is reported, add it: it is
often the most precise number in the paper. With at least two of *p*,
*t* and *d*, the last row asks whether one set of means and SDs can give
all of them:

``` r

recalc_independent_t(
  m1 = 8.7, m2 = 10.25,
  sd1 = 2.8, sd2 = 3.1,
  n1 = 48,   n2 = 50,
  m_digits  = c(1, 2),
  sd_digits = 1,
  t = 2.59, t_digits = 2, df = 96, df_digits = 0,
  p = 0.011, p_digits = 3,
  d = 0.52, d_digits = 2
)
#> # A tibble: 7 × 11
#> # recalc:   5 of 5 reported values consistent (2 with the opposite sign); 2
#> #   rows with no reported value
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 t-test: t               2.59          2.58           2.60              2.46   
#> 2 t-test: df             96            95.5           97                95.2    
#> 3 t-test: p               0.011         0.0105         0.0115            0.00737
#> 4 t-test: d               0.52          0.515          0.525             0.467  
#> 5 t-test: d CI lower     NA            NA             NA                 0.0643 
#> 6 t-test: d CI upper     NA            NA             NA                 0.842  
#> 7 t-test: p, t and d …   NA            NA             NA                NA      
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
```

### If the SDs were SEs

A common source of irreproducible *t*-tests is a table that labels
standard errors as standard deviations. When nothing else reproduces a
value, the check reads the reported SDs as SEs, converts them with
`SD = SE * sqrt(n)`, and tries again. A value that then fits has the
`verdict` “inconsistent, fits if SE”: it is inconsistent with the SDs as
reported, and would be consistent if they were SEs. That is not evidence
that they are SEs, because a value that is wrong for another reason can
fit too. In the same way, a two-sided *p* that would fit a one-tailed
test has the verdict “inconsistent, fits if one-tailed”.

``` r

res_se <- recalc_independent_t(
  m1 = 10.3, m2 = 8.7,
  sd1 = 3.1, sd2 = 2.8,
  n1 = 50,   n2 = 48,
  m_digits  = 1,
  sd_digits = 1,
  p = 0.7034, p_digits = 4
)

summary(res_se)
#> recalc: 0 of 1 reported value consistent, 1 inconsistent (1 would be consistent if the SDs were SEs, 1 on the other side of p = .05); 3 rows with no reported value
#> 
#> Inconsistent:
#>   t-test: p: reported 0.7034, recalculated [0.004627, 0.01533]; off by 6,881 in the last digit; on the other side of p = .05; would be consistent with Welch's t (unequal variances), if the SDs were SEs; Student's t (equal variances), if the SDs were SEs
#> 
#> Before reading these as errors in the paper, check the values you entered, and
#> whether the paper used a smaller n, covariates, weights, corrected p-values or
#> another analysis that recalc does not try.
```

## Contingency tables

[`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md)
does the same for a chi-squared / association test. Give it the counts
(or reconstructed counts from reported proportions and group sizes) and,
optionally, the reported *p*; it recomputes the *p*-value across test
variants (Pearson, Yates, likelihood ratio, Fisher, and others) and
checks the reported value against the interval.

``` r

counts <- matrix(c(30, 20,
                   15, 35),
                 nrow = 2, byrow = TRUE)

recalc_chisq(counts = counts, p = 0.002, p_digits = 3)
#> # A tibble: 1 × 11
#> # recalc:   1 of 1 reported value consistent
#>   check          reported reported_lower reported_upper recalculated_lower
#>   <chr>             <dbl>          <dbl>          <dbl>              <dbl>
#> 1 chi-squared: p    0.002         0.0015         0.0025            0.00153
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
```

## Other checks

The package includes further `recalc_*()` families, each following the
same report-an-interval-and-check pattern:

- [`recalc_regression_from_cor_mat()`](https://ianhussey.github.io/recalc/reference/recalc_regression_from_cor_mat.md)
  refits an OLS regression from a reported correlation matrix and
  recomputes coefficients, CIs, and *p*-values.
- [`recalc_mediation()`](https://ianhussey.github.io/recalc/reference/recalc_mediation.md)
  recalculates indirect-effect estimates and *p*-values (experimental).
- [`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md)
  checks whole-sample against subgroup descriptives.

All of them follow the same conventions for argument names, digits, and
results; see
[`?recalc`](https://ianhussey.github.io/recalc/reference/recalc-package.md)
for a summary, and the function reference
([`help(package = "recalc")`](https://ianhussey.github.io/recalc/reference))
for the full list.
