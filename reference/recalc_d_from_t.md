# Recalculate Cohen's d from an independent-samples t and the group sizes

For papers that report *t* and *d* but not the group means and SDs. If
the means and SDs are known,
[`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md)
checks more.

## Usage

``` r
recalc_d_from_t(
  t,
  n1,
  n2,
  d = NULL,
  test = NULL,
  t_digits = NULL,
  d_digits = NULL,
  hedges_correction = NULL,
  software = NULL,
  rounding = NULL
)
```

## Arguments

- t:

  Reported *t*.

- n1, n2:

  Group sizes. Exact.

- d:

  Reported Cohen's *d* or Hedges' *g* (optional).

- test:

  `NULL` (default) if it is not known whether the test was Student's, or
  `"student"`.

- t_digits, d_digits:

  Decimal places of each. Required for each value given.

- hedges_correction:

  Corrections to try: `"none"`, `"approx"`, `"exact"`, or `NULL`
  (default) for all of them.

- software:

  Optional: the software the paper used; see
  [`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md).

- rounding:

  See
  [recalc_rounding](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

One-row tibble with the standard columns (see
[recalc](https://ianhussey.github.io/recalc/reference/recalc-package.md)).

## Details

\$\$d = t \sqrt{1/n_1 + 1/n_2}\$\$

This is exact for Student's *t* and the pooled SD, and with equal groups
also for Welch's *t* and the root mean of the two variances. The
shortcut \\2t / \sqrt{df}\\ is tried too, as a niche choice.

**Unequal groups.** With Welch's *t*, or with the root mean of the
variances, *d* depends on how much the two SDs differ, which *t* does
not show. A *d* that fits only for some ratio of the SDs is therefore
"not judged". Set `test = "student"` if the paper says that it used
Student's *t* and the pooled SD: such a *d* is then inconsistent.

**Glass's delta** cannot be checked here, because *t* does not determine
it. Use
[`recalc_paired_d()`](https://ianhussey.github.io/recalc/reference/recalc_paired_d.md)
for a paired or one-sample *t*.

The CI of *d* is not checked yet; see
[`recalc_paired_d()`](https://ianhussey.github.io/recalc/reference/recalc_paired_d.md).

## See also

Other test statistics:
[`recalc_p_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_chisq.md),
[`recalc_p_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r.md),
[`recalc_p_from_z()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_z.md),
[`recalc_v_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_v_from_chisq.md)

## Examples

``` r
recalc_d_from_t(t = 2.68, n1 = 50, n2 = 48, d = 0.54, t_digits = 2, d_digits = 2)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check    reported reported_lower reported_upper recalculated_lower
#>   <chr>       <dbl>          <dbl>          <dbl>              <dbl>
#> 1 d from t     0.54          0.535          0.545              0.536
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
