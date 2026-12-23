# Compare one-tailed and two-tailed p interpretations for a reported p

A reported p that fails A2 under the default two-tailed assumption may
be consistent with a one-tailed test; the verdict of
[`recalc_p_from_t_df()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_t_df.md)
then says so. Runs A2 under both tail conventions and reports both
intervals; if exactly one is consistent, the tail convention is the
issue.

## Usage

``` r
diagnose_p_tails(
  t,
  df,
  p,
  p_op = "eq",
  t_digits = NULL,
  df_digits = Inf,
  p_digits = NULL,
  rounding = "up_or_down"
)
```

## Arguments

- t, df:

  Numeric. Reported t and its degrees of freedom.

- p:

  Numeric. Reported p.

- p_op, t_digits, df_digits, p_digits:

  As in
  [`recalc_p_from_t_df()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_t_df.md).

- rounding:

  How the reported values were rounded; see
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

Two-row tibble.

## See also

Other diagnostics:
[`diagnose_beta_label()`](https://ianhussey.github.io/recalc/reference/diagnose_beta_label.md),
[`diagnose_r2_label()`](https://ianhussey.github.io/recalc/reference/diagnose_r2_label.md)

## Examples

``` r
diagnose_p_tails(t = 1.85, df = 200, p = 0.033, t_digits = 2, p_digits = 3)
#> # A tibble: 2 × 11
#> # recalc:   1 of 2 possible readings of a label fit
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 E3 (Interp A): one-…    0.033         0.0325         0.0335             0.0325
#> 2 E3 (Interp B): two-…    0.033         0.0325         0.0335             0.0651
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
```
