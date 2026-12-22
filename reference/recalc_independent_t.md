# Combined multiverse of p and d for an independent-samples t-test

Convenience wrapper that calls both
[`recalc_independent_t_p`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_p.md)
and
[`recalc_independent_t_d`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md)
and merges their outputs into a single result list.

## Usage

``` r
recalc_independent_t(
  m1,
  m2,
  sd1,
  sd2,
  n1,
  n2,
  m_digits = NULL,
  sd_digits = NULL,
  p = NULL,
  p_digits = NULL,
  p_op = "eq",
  p_methods = NULL,
  alternative = "two.sided",
  mu = 0,
  d = NULL,
  d_ci_lower = NULL,
  d_ci_upper = NULL,
  d_digits = NULL,
  d_formulas = NULL,
  hedges_correction = NULL,
  ci_methods = NULL,
  se_formulas = NULL,
  conf_level = 0.95,
  direction = NULL,
  include_se_sd_confusion = NULL,
  software = NULL,
  d_ci_digits = NULL,
  t = NULL,
  t_digits = NULL,
  df = NULL,
  df_digits = NULL,
  rounding = NULL
)
```

## Arguments

- m1, m2:

  Numeric. Group means.

- sd1, sd2:

  Numeric. Group SDs.

- n1, n2:

  Numeric. Group sample sizes.

- m_digits, sd_digits:

  Integer. Number of decimal places to which the means / SDs were
  reported. One number for both groups, or one per group, e.g.
  `sd_digits = c(1, 2)`. A negative number means rounding before the
  decimal point: `-1` for 1530 rounded to tens. Required.

- p:

  Numeric. Reported p-value to compare against (optional).

- p_digits:

  Integer. Number of decimal places the reported p uses. Required if `p`
  is non-NULL.

- p_op:

  Character. How the reported p relates to the true value: one of `"eq"`
  (default; p = .012), `"lt"` (p \< .05), `"le"`, `"gt"` or `"ge"`. For
  the inequalities, `p` is a threshold taken at face value and compared
  with the unrounded recalculated p: a recalculated .0503 is not
  consistent with "p \< .05".

- p_methods:

  Character vector. Subset of `c("student_t", "welch_t")`. NULL
  (default) uses both.

- alternative:

  Character vector. Subset of `c("two.sided", "less", "greater")`.
  Default `"two.sided"`. Passing a vector iterates the multiverse over
  all of them.

- mu:

  Numeric. The null value for the mean difference, i.e. the hypothesised
  \\\mu_1 - \mu_2\\. Default `0` (the usual test of no difference). It
  is always stated for M1 - M2, whatever `direction` is: for M2 - M1 the
  null value is \\-\mu\\, so the two-sided p is the same in both
  directions. A non-zero value gives \\t = (\text{difference} -
  \text{null})/SE\\ for non-inferiority / equivalence / TOST-style
  reports where the disclosed null is a margin rather than zero. A
  single finite number.

- d:

  Numeric. Reported standardised effect size (optional).

- d_ci_lower, d_ci_upper:

  Numeric. Reported CI bounds for d (optional).

- d_digits:

  Integer. Number of decimal places d / its CI use. Required if `d` is
  non-NULL.

- d_formulas:

  Character vector. Subset of
  `c("pooled_df", "pooled_n", "simple_avg", "n_divisor", "glass_sd1", "glass_sd2", "from_t")`.
  NULL (default) uses all of them.

- hedges_correction:

  Character vector. Subset of
  `c("none", "approx", "exact", "exact_unequal")`. NULL (default) uses
  all of them. `"exact_unequal"` applies only to the `d_formulas` that
  do not assume equal variances. Logical `TRUE`/`FALSE` are also
  accepted for back-compat (`TRUE` -\> all but `"none"`, `FALSE` -\>
  `"none"`).

- ci_methods:

  Character vector. Subset of
  `c("wald_t", "wald_z", "welch_t", "nct", "nct_unequal")`. NULL
  (default) uses all of them.

- se_formulas:

  Character vector. Subset of
  `c("hedges_olkin", "cumming", "uncorrected", "hedges_olkin_j")`. NULL
  (default) uses all of them. Only used by the Wald CI methods.

- conf_level:

  Numeric. Confidence level of the CI. Default 0.95.

- direction:

  Character. `NULL` (default) computes M1 - M2. Papers often report the
  size of d or t without its sign, or subtract the other way round, so
  if a reported d, its CI or t is inconsistent, M2 - M1 is tried too. A
  value that then fits is consistent, and `matched_by` begins with
  `"opposite sign (M2 - M1)"`. `"m1_minus_m2"` and `"m2_minus_m1"` allow
  only that direction, so use them when the paper states which it is.
  `"both"` puts both in the multiverse. One-sided p-values always refer
  to the direction given, M1 - M2 for `NULL`.

- include_se_sd_confusion:

  Logical, or NULL (default). A value that is inconsistent with the SDs
  as reported, but would be consistent if they were SEs, has the verdict
  `"inconsistent, fits if SE"` rather than `"inconsistent"`. This does
  not show that the SDs are SEs: a value that is wrong for another
  reason can fit too. `consistent` is `FALSE` either way, and the
  recalculated range leaves this reading out. By default this reading is
  tried only when a value is inconsistent, and is not part of
  [`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md).
  TRUE also adds it to the multiverse; FALSE does not look for it.

- software:

  Character. The program the paper says it used, one of `"SPSS"`,
  `"SAS"`, `"Stata"`, `"R"`, `"jamovi"`, `"JASP"`, `"Prism"`, `"NCSS"`,
  `"MedCalc"`, `"Python"`, `"MATLAB"`, `"OpenEpi"` or
  `"web calculator"`. It changes only the `verdict`: a value that this
  program is known not to produce, but others do, is marked
  `"other software only"`. Several can be given. `NULL` (default) means
  not stated. See
  [`recalc_choices`](https://ianhussey.github.io/recalc/reference/recalc_choices.md).

- d_ci_digits:

  Integer. Number of decimal places the CI of d uses, if it differs from
  `d_digits`. One number for both limits, or one for each, e.g.
  `c(2, 3)` for a CI from 0.46 to 0.941.

- t:

  Numeric. Reported t statistic (optional).

- t_digits, df_digits:

  Integer. Number of decimal places `t` and `df` were reported to.
  Required if they are supplied. If p or d does not fit the means and
  SDs but is what the reported t gives as rounded, it is consistent, and
  `matched_by` says so.

- df:

  Numeric. Reported degrees of freedom of the t-test (optional). A whole
  number may be Welch's df, rounded or cut off.

- rounding:

  How the reported values were rounded; see
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

A tibble with the rows of
[`recalc_independent_t_p`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_p.md)
and
[`recalc_independent_t_d`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md)
and the standard columns.

If at least two of p, t and d are reported and each is consistent on its
own, a further row,
`"t-test: p, t and d from one set of means and SDs"`, says whether they
are possible together. Each value alone may fit through different
unrounded means and SDs, although no single set gives all of them. The
row also allows for a d that the authors computed from the rounded means
and SDs or from the rounded t, and for a p looked up from the rounded t.
The CI of d and the df are not part of it.

The full multiverse returned by
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md)
is a list with elements `reproduced` (one row, combining the d and p
summaries, where `d_inbounds` / `p_inbounds` are the default union
decisions and `d_inbounds_hull` / `p_inbounds_hull` the convex-hull
fallbacks, and `ci_inbounds` the CI decision described in
[`recalc_independent_t_d`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md)),
`d_results`, `p_results`, `d_method_intervals`, `p_method_intervals`,
and `ci_method_intervals`.

## See also

Other t-tests:
[`plot_multiverse_d()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_d.md),
[`plot_multiverse_p()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_p.md),
[`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md),
[`recalc_independent_t_p()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_p.md)

## Examples

``` r
res <- recalc_independent_t(
  m1 = 10.3, m2 = 8.7, sd1 = 3.1, sd2 = 2.8, n1 = 50, n2 = 48,
  m_digits = 1, sd_digits = 1,
  p = 0.012, p_digits = 3,
  d = 0.54, d_ci_lower = 0.13, d_ci_upper = 0.94, d_digits = 2
)
res
#> # A tibble: 6 × 11
#> # recalc:   6 of 6 reported values consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 t-test: p               0.012         0.0115         0.0125            0.00463
#> 2 t-test: d               0.54          0.535          0.545             0.469  
#> 3 t-test: d CI lower      0.13          0.125          0.135             0.0658 
#> 4 t-test: d CI upper      0.94          0.935          0.945             0.844  
#> 5 t-test: d CI (both …   NA             0.13           0.94             NA      
#> 6 t-test: p, t and d …   NA            NA             NA                NA      
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
```
