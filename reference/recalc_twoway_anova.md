# Recalculate a two-way between-groups ANOVA from cell means, SDs and Ns

Recalculates F, *p* and eta-squared of both main effects and the
interaction from the mean, SD and n of each cell, and compares them with
the reported values. If the cells differ in size, the main effects
depend on the type of sums of squares, which papers rarely state, so
types I, II and III are all tried.

## Usage

``` r
recalc_twoway_anova(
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
  ss_types = NULL,
  eta2_types = NULL,
  software = NULL,
  rounding = NULL
)
```

## Arguments

- m, sd:

  Matrices of the cell means and SDs, with one row per level of the
  first factor and one column per level of the second. If the dimnames
  are named, the names of the factors are used in the results.

- n:

  Matrix of the cell sizes, or one number if they are all equal. Exact.

- m_digits, sd_digits:

  Decimal places the means and SDs were reported to: one number, or a
  matrix with one per cell. Required.

- f, p, eta2:

  Reported F, *p* and (partial) eta-squared: three values each, for the
  row factor, the column factor and the interaction, with `NA` for any
  that was not reported (all optional).

- f_digits, p_digits, eta2_digits, df2_digits:

  Decimal places of each: one number, or one per effect. Required for
  each value given, except a *p* reported as an inequality.

- df2:

  Reported error (denominator) df (optional).

- p_op:

  How *p* was reported: `"eq"`, `"lt"`, `"le"`, `"gt"` or `"ge"`; one
  for all effects or one for each.

- ss_types:

  Types of sums of squares to consider: `"type1_rows"` (row factor
  first), `"type1_columns"`, `"type2"` and `"type3"`. `NULL` (default)
  tries all.

- eta2_types:

  What `eta2` can be: `"partial"`, `"listed"` (share of all rows in the
  ANOVA table) or `"total"` (share of the corrected total). `NULL`
  (default) tries all.

- software:

  Optional name of the program the paper used; see
  [`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md).

- rounding:

  See
  [recalc_rounding](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

A tibble with the standard columns (see
[recalc](https://ianhussey.github.io/recalc/reference/recalc-package.md)):
for each effect one row for F and one for *p*, and one for eta-squared
if it was given. Without reported values the rows show the recalculated
ranges.

## Details

Every mean and SD can lie anywhere in its rounding interval. With up to
12 cells the recalculated range of F is exact. With more cells it can be
slightly wider than the exact range, never narrower.

With equal cell sizes all types of sums of squares are the same.
Otherwise:

- Type I takes the factors in order, so there is one version with the
  row factor first and one with the column factor first. It is the
  default of [`aov()`](https://rdrr.io/r/stats/aov.html) in R.

- Type II adjusts each main effect for the other.

- Type III also adjusts them for the interaction. It is the default of
  SPSS, SAS, Stata, jamovi, JASP and Prism.

The interaction is the same in all of them.

A value called eta-squared may be partial eta-squared, the share of the
corrected total sum of squares, or the share of the sum of all rows in
the ANOVA table. The last two differ only for unequal cells. A *p* or
partial eta-squared that is exactly what the reported, rounded F gives
is consistent.

If two or more of the values are reported and each is consistent, a last
row asks whether one type of sums of squares, with one F per effect,
gives them all.

The check follows Nick Brown's (2018) `f_range()`, which did this for
one-way and two-way designs and was built on the rpsychi package
(Okumura). `f_range()` treats unequal cells approximately. This check
uses the sums of squares that statistics programs report.

## When a correct result does not fit

The model is a between-groups ANOVA with both main effects and their
interaction. The check does not apply to a model without the
interaction, with covariates or a third factor, with repeated measures
or with weighted data, or if the cell statistics and the test are from
different people, for example because of missing data. An F reported as
"F \< 1" is not F = 1: leave it out (`NA`).

## References

Brown, N. J. L. (2018). *Some quick and dirty R code for checking
between-subjects F (and t) statistics*.
<https://steamtraen.blogspot.com/2018/01/some-quick-and-dirty-r-code-for.html>

Okumura, Y. *rpsychi: Statistics for psychiatric research* (version
0.8). R package, no longer on CRAN.

## See also

Other t-tests and ANOVA:
[`recalc_estimate_ci_p()`](https://ianhussey.github.io/recalc/reference/recalc_estimate_ci_p.md),
[`recalc_one_sample_t()`](https://ianhussey.github.io/recalc/reference/recalc_one_sample_t.md),
[`recalc_oneway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_oneway_anova.md),
[`recalc_paired_d()`](https://ianhussey.github.io/recalc/reference/recalc_paired_d.md),
[`recalc_paired_t()`](https://ianhussey.github.io/recalc/reference/recalc_paired_t.md)

## Examples

``` r
# 2 x 2 design: treatment in rows, sex in columns
recalc_twoway_anova(
  m = rbind(c(5.21, 4.87), c(6.02, 6.55)),
  sd = rbind(c(1.32, 1.18), c(1.41, 1.25)),
  n = rbind(c(30, 24), c(29, 35)),
  m_digits = 2, sd_digits = 2,
  f = c(26.75, 0.15, 3.18), f_digits = 2,
  p = c(0.001, 0.70, 0.077), p_op = c("lt", "eq", "eq"), p_digits = c(3, 2, 3)
)
#> # A tibble: 7 × 11
#> # recalc:   7 of 7 reported values consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 two-way ANOVA: F (r…   26.8          26.7           26.8          25.8        
#> 2 two-way ANOVA: p (r…    0.001      -Inf              0.001         0.000000605
#> 3 two-way ANOVA: F (c…    0.15          0.145          0.155         0.124      
#> 4 two-way ANOVA: p (c…    0.7           0.695          0.705         0.261      
#> 5 two-way ANOVA: F (i…    3.18          3.18           3.18          3.09       
#> 6 two-way ANOVA: p (i…    0.077         0.0765         0.0775        0.0660     
#> 7 two-way ANOVA: F, p…   NA            NA             NA            NA          
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
```
