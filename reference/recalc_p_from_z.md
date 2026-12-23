# Recalculate p from a z statistic

Identity: \\p = 2(1 - \Phi(\|z\|))\\. For any statistic that was
compared with the standard normal distribution, such as a Wald z from a
logistic or mixed model, or the z of a rank test. Use `p_op = "lt"` for
reports of the form `p < .001`.

## Usage

``` r
recalc_p_from_z(
  z,
  p = NULL,
  p_op = "eq",
  alternative = "two.sided",
  z_digits = NULL,
  p_digits = NULL,
  rounding = NULL
)
```

## Arguments

- z:

  Numeric. Reported z.

- p:

  Numeric. Reported p (optional).

- p_op:

  One of `"eq"`, `"lt"`, `"le"`, `"gt"`, `"ge"`.

- alternative:

  `"two.sided"` (default) or `"one.sided"` (p from \|z\| in one tail). A
  two-sided p that would fit only a one-tailed test is inconsistent, and
  its `verdict` says so.

- z_digits, p_digits:

  Integer. Number of decimal places each value was reported to. Required
  for every value supplied (no defaults).

- rounding:

  How the reported values were rounded; see
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

One-row tibble.

## When a correct p does not fit its z

- **Exact p from a rank test.** In small samples, software often gives z
  and an exact p for the Mann-Whitney U or Wilcoxon signed-rank test.
  The exact p does not come from z, so use this check only if the p is
  known to be asymptotic.

- **Corrections.** A p that was corrected for multiple comparisons does
  not fit its z, nor does a p with a continuity correction if z has
  none.

- **Another distribution.** A statistic called z may have been compared
  with a t distribution. Use
  [`recalc_p_from_t_df`](https://ianhussey.github.io/recalc/reference/recalc_p_from_t_df.md)
  then.

## See also

[`recalc_p_from_t_df`](https://ianhussey.github.io/recalc/reference/recalc_p_from_t_df.md)
and
[`recalc_p_from_f`](https://ianhussey.github.io/recalc/reference/recalc_p_from_f.md)
for t and F.

Other test statistics:
[`recalc_d_from_t()`](https://ianhussey.github.io/recalc/reference/recalc_d_from_t.md),
[`recalc_p_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_chisq.md),
[`recalc_p_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r.md),
[`recalc_v_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_v_from_chisq.md)

## Examples

``` r
recalc_p_from_z(z = 2.10, z_digits = 2, p = 0.036, p_digits = 3)
#> # A tibble: 1 × 11
#> # recalc:   1 of 1 reported value consistent
#>   check    reported reported_lower reported_upper recalculated_lower
#>   <chr>       <dbl>          <dbl>          <dbl>              <dbl>
#> 1 p from z    0.036         0.0355         0.0365             0.0353
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
recalc_p_from_z(z = -4.52, z_digits = 2, p = 0.001, p_op = "lt")
#> # A tibble: 1 × 11
#> # recalc:   1 of 1 reported value consistent
#>   check    reported reported_lower reported_upper recalculated_lower
#>   <chr>       <dbl>          <dbl>          <dbl>              <dbl>
#> 1 p from z    0.001           -Inf          0.001         0.00000604
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
```
