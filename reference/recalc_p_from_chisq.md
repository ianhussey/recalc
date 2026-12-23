# Recalculate p from a chi-squared statistic and its df

Identity: \\p = 1 - F\_{\chi^2}(\chi^2; \text{df})\\. For any statistic
that was compared with a chi-squared distribution: a test of
association, a likelihood-ratio or Wald test, a Kruskal-Wallis or
Friedman test, or the fit of a structural equation model. Use
`p_op = "lt"` for reports of the form `p < .001`.

## Usage

``` r
recalc_p_from_chisq(
  chi2,
  df,
  p = NULL,
  p_op = "eq",
  chi2_digits = NULL,
  df_digits = Inf,
  p_digits = NULL,
  rounding = NULL
)
```

## Arguments

- chi2, df:

  Numeric. Reported chi-squared statistic and its degrees of freedom.

- p:

  Numeric. Reported p (optional).

- p_op:

  One of `"eq"`, `"lt"`, `"le"`, `"gt"`, `"ge"`.

- chi2_digits, df_digits, p_digits:

  Integer. Number of decimal places each value was reported to. Required
  for every value supplied (no defaults). `df_digits` defaults to `Inf`:
  counts are exact.

- rounding:

  How the reported values were rounded; see
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

One-row tibble.

## Details

This takes the statistic as reported and says nothing about whether it
follows from the data. If the cell counts of a contingency table are
reported, use
[`recalc_chisq`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md)
instead: it recalculates the statistic and p from the counts with every
common method.

## When a correct p does not fit its chi-squared

- **Another test.** The p may come from Fisher's exact test, an exact or
  simulated version of the test, or a chi-squared with Yates' correction
  printed next to one without.

- **Corrections.** A p that was corrected for multiple comparisons does
  not fit its statistic.

- **Halved p.** A likelihood-ratio test of a variance, such as that of a
  random effect, is often reported with half the usual p.

## See also

[`recalc_p_from_t_df`](https://ianhussey.github.io/recalc/reference/recalc_p_from_t_df.md)
and
[`recalc_p_from_f`](https://ianhussey.github.io/recalc/reference/recalc_p_from_f.md)
for t and F.

Other test statistics:
[`recalc_d_from_t()`](https://ianhussey.github.io/recalc/reference/recalc_d_from_t.md),
[`recalc_p_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r.md),
[`recalc_p_from_z()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_z.md),
[`recalc_v_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_v_from_chisq.md)

## Examples

``` r
recalc_p_from_chisq(chi2 = 6.25, df = 2, chi2_digits = 2,
                    p = 0.044, p_digits = 3)
#> # A tibble: 1 × 11
#> # recalc:   1 of 1 reported value consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 p from chi-squared …    0.044         0.0435         0.0445             0.0438
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
recalc_p_from_chisq(chi2 = 31.8, df = 4, chi2_digits = 1,
                    p = 0.001, p_op = "lt")
#> # A tibble: 1 × 11
#> # recalc:   1 of 1 reported value consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 p from chi-squared …    0.001           -Inf          0.001         0.00000205
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
```
