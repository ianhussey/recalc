# Recalculate Cramer's V, or phi, from a chi-squared statistic

For papers that report chi-squared, N and an effect size, but not the
counts.

## Usage

``` r
recalc_v_from_chisq(
  chi2,
  n,
  n_rows = 2,
  n_cols = 2,
  v = NULL,
  yates = NULL,
  v_formulas = NULL,
  chi2_digits = NULL,
  v_digits = NULL,
  software = NULL,
  rounding = NULL
)
```

## Arguments

- chi2:

  Reported chi-squared statistic.

- n:

  Total number of people in the table. Exact.

- n_rows, n_cols:

  Size of the table. Both 2 by default.

- v:

  Reported Cramer's V, phi or Cohen's *w* of a 2x2 table (optional). The
  sign is ignored.

- yates:

  `NULL` (default) if it is not known whether `chi2` has Yates'
  correction, or `FALSE`.

- v_formulas:

  Formulas to try: `"plain"`, `"bias_corrected"`, or `NULL` (default)
  for both.

- chi2_digits, v_digits:

  Decimal places of each. Required for each value given.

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

\$\$V = \sqrt{\frac{\chi^2}{N (\min(rows, cols) - 1)}}\$\$

In a 2x2 table this is the size of phi. The version with a bias
correction (Bergsma, 2013), which effectsize gives by default, is tried
as a niche choice.

**Yates' correction.** Software usually calculates V from the
uncorrected chi-squared, also when the paper reports the one with Yates'
correction. V is then larger than the reported chi-squared gives, by at
least \\2/N\\. For a 2x2 table such a V is "not judged". Set
`yates = FALSE` if the paper says that it used no correction.

`chi2` must be a Pearson chi-squared. V from a likelihood-ratio
chi-squared differs a little.

## References

Bergsma, W. (2013). A bias-correction for Cramér's V and Tschuprow's T.
*Journal of the Korean Statistical Society, 42*(3), 323-328.
[doi:10.1016/j.jkss.2012.10.002](https://doi.org/10.1016/j.jkss.2012.10.002)

## See also

Other test statistics:
[`recalc_d_from_t()`](https://ianhussey.github.io/recalc/reference/recalc_d_from_t.md),
[`recalc_p_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_chisq.md),
[`recalc_p_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r.md),
[`recalc_p_from_z()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_z.md)

## Examples

``` r
recalc_v_from_chisq(chi2 = 9.42, n = 150, v = 0.25, chi2_digits = 2, v_digits = 2)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 Cramer's V from chi…     0.25          0.245          0.255              0.238
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
recalc_v_from_chisq(chi2 = 12.8, n = 210, n_rows = 3, n_cols = 4, v = 0.17,
                    chi2_digits = 1, v_digits = 2)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 Cramer's V from chi…     0.17          0.165          0.175              0.127
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
