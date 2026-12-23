# Recalculate a one-way between-groups ANOVA from group means, SDs and Ns

Recalculates F, its *p*, the error df and eta-squared from the mean, SD
and n of each group, and compares them with the reported values. Both
Fisher's ANOVA (equal variances) and Welch's ANOVA are tried, because
papers often do not say which was used.

## Usage

``` r
recalc_oneway_anova(
  m,
  sd,
  n,
  m_digits = NULL,
  sd_digits = NULL,
  f = NULL,
  f_digits = NULL,
  df2 = NULL,
  df2_digits = NULL,
  p = NULL,
  p_digits = NULL,
  p_op = "eq",
  eta2 = NULL,
  eta2_digits = NULL,
  p_methods = NULL,
  software = NULL,
  rounding = NULL
)
```

## Arguments

- m, sd, n:

  Numeric vectors with one value per group: means, SDs and sample sizes.
  The sizes are exact.

- m_digits, sd_digits:

  Decimal places the means and SDs were reported to: one number, or one
  per group. Required.

- f, p, eta2:

  Reported F, *p* and eta-squared (all optional).

- f_digits, p_digits, eta2_digits, df2_digits:

  Decimal places of each. Required for each value given, except a *p*
  reported as an inequality.

- df2:

  Reported error (denominator) df (optional).

- p_op:

  How *p* was reported: `"eq"`, `"lt"`, `"le"`, `"gt"` or `"ge"`.

- p_methods:

  Tests to consider: `"classic_f"` (Fisher's ANOVA) and `"welch_f"`.
  `NULL` (default) tries both.

- software:

  Optional name of the program the paper used; see
  [`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md).

- rounding:

  See
  [recalc_rounding](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

A tibble with the standard columns (see
[recalc](https://ianhussey.github.io/recalc/reference/recalc-package.md)):
one row for F and one for *p*, and rows for `df2` and `eta2` if they
were given. Without reported values the rows show the recalculated
ranges.

## Details

Every mean and SD can lie anywhere in its rounding interval. For
Fisher's ANOVA with up to 12 groups the recalculated range of F is
exact. For Welch's ANOVA, and for more groups, it is slightly wider than
the exact range, never narrower.

Eta-squared is the between-groups share of the total sum of squares, for
both tests. In a one-way design it equals partial eta-squared. A *p* or
eta-squared that is exactly what the reported, rounded F gives is
consistent.

If several of F, *p* and eta-squared are reported and each is
consistent, a last row asks whether one F gives them all.

The result does not apply to weighted data, to ANOVAs with covariates or
further factors, or if the group statistics and the test are from
different people, for example because of missing data.

The check follows Nick Brown's (2018) `f_range()`, which found the
possible values of F from rounded means and SDs. That function was built
on the rpsychi package (Okumura).

## References

Brown, N. J. L. (2018). *Some quick and dirty R code for checking
between-subjects F (and t) statistics*.
<https://steamtraen.blogspot.com/2018/01/some-quick-and-dirty-r-code-for.html>

Okumura, Y. *rpsychi: Statistics for psychiatric research* (version
0.8). R package, no longer on CRAN.

Welch, B. L. (1951). On the comparison of several mean values: An
alternative approach. *Biometrika*, 38(3/4), 330-336.

## See also

Other t-tests and ANOVA:
[`recalc_estimate_ci_p()`](https://ianhussey.github.io/recalc/reference/recalc_estimate_ci_p.md),
[`recalc_one_sample_t()`](https://ianhussey.github.io/recalc/reference/recalc_one_sample_t.md),
[`recalc_paired_d()`](https://ianhussey.github.io/recalc/reference/recalc_paired_d.md),
[`recalc_paired_t()`](https://ianhussey.github.io/recalc/reference/recalc_paired_t.md),
[`recalc_twoway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_twoway_anova.md)

## Examples

``` r
recalc_oneway_anova(
  m = c(5.21, 4.87, 6.02), sd = c(1.32, 1.18, 1.41), n = c(30, 32, 29),
  m_digits = 2, sd_digits = 2,
  f = 6.08, f_digits = 2, p = 0.003, p_digits = 3
)
#> # A tibble: 3 × 11
#> # recalc:   3 of 3 reported values consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 one-way ANOVA: F        6.08          6.08           6.08              5.75   
#> 2 one-way ANOVA: p        0.003         0.0025         0.0035            0.00267
#> 3 one-way ANOVA: F, p…   NA            NA             NA                NA      
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
```
