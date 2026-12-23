# Recalculate p from a correlation and its sample size

Identity: \\t = r \sqrt{df / (1 - r^2)}\\ with \\df = n - 2\\. Mainly
for correlation tables. For results written as "r(48) = .31, p = .03" in
the text of an article, the statcheck package finds and checks them
automatically.

## Usage

``` r
recalc_p_from_r(
  r,
  n = NULL,
  df = NULL,
  p = NULL,
  p_op = "eq",
  type = "pearson",
  alternative = "two.sided",
  r_digits = NULL,
  p_digits = NULL,
  rounding = NULL
)
```

## Arguments

- r:

  Numeric. Reported correlation.

- n:

  Numeric. Number of pairs of values. Exact. Give `n` or `df`.

- df:

  Numeric. Degrees of freedom, if reported instead of `n`.

- p:

  Numeric. Reported p (optional).

- p_op:

  One of `"eq"`, `"lt"`, `"le"`, `"gt"`, `"ge"`. Use `"lt"` for a table
  that marks `p < .05` with a star.

- type:

  `"pearson"` (default; also point-biserial and phi treated as r) or
  `"spearman"`.

- alternative:

  `"two.sided"` (default) or `"one.sided"`. A two-sided p that would fit
  only a one-tailed test is inconsistent, and its `verdict` says so.

- r_digits, p_digits:

  Integer. Number of decimal places each value was reported to. Required
  for every value supplied (no defaults).

- rounding:

  How the reported values were rounded; see
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

One-row tibble.

## When a correct p does not fit its r

- **Missing data.** In a table that uses all available pairs, n differs
  from cell to cell. Use the n of that correlation.

- **Partial correlations.** They have one df fewer for each variable
  controlled for. Give `df` then.

- **Rank correlations.** In small samples, or with ties, software may
  give an exact or adjusted p for Spearman's rho. With
  `type = "spearman"`, a p that does not fit is therefore "not judged".
  Kendall's tau needs another formula and cannot be checked.

- **Corrections** for multiple comparisons, and correlations adjusted
  for clustering or weights.

## See also

Other test statistics:
[`recalc_d_from_t()`](https://ianhussey.github.io/recalc/reference/recalc_d_from_t.md),
[`recalc_p_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_chisq.md),
[`recalc_p_from_z()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_z.md),
[`recalc_v_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_v_from_chisq.md)

## Examples

``` r
recalc_p_from_r(r = 0.31, n = 50, r_digits = 2, p = 0.03, p_digits = 2)
#> # A tibble: 1 × 11
#> # recalc:   1 of 1 reported value consistent
#>   check    reported reported_lower reported_upper recalculated_lower
#>   <chr>       <dbl>          <dbl>          <dbl>              <dbl>
#> 1 p from r     0.03          0.025          0.035             0.0259
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
# a table that marks p < .05 with a star
recalc_p_from_r(r = 0.18, n = 50, r_digits = 2, p = 0.05, p_op = "lt")
#> # A tibble: 1 × 11
#> # recalc:   0 of 1 reported value consistent, 1 inconsistent (1 on the other
#> #   side of p = .05)
#>   check    reported reported_lower reported_upper recalculated_lower
#>   <chr>       <dbl>          <dbl>          <dbl>              <dbl>
#> 1 p from r     0.05           -Inf           0.05              0.198
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
```
