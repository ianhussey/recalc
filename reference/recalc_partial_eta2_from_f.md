# Recalculate partial eta-squared from an F statistic

\\\eta_p^2 = (F\\ df\_{effect}) / (F\\ df\_{effect} + df\_{error})\\.
For a 1-df effect this also pins the total N implied by the test
(\\df\_{error} = N - \\groups\\), a useful cross-check against the
reported sample size.

## Usage

``` r
recalc_partial_eta2_from_f(
  f,
  df_effect,
  df_error,
  partial_eta2 = NULL,
  f_digits = NULL,
  partial_eta2_digits = NULL,
  rounding = NULL
)
```

## Arguments

- f:

  Numeric. Reported F.

- df_effect, df_error:

  Numeric. Effect and error degrees of freedom (treated as exact).

- partial_eta2, partial_eta2_digits:

  Optional reported partial eta-squared to check, and its decimal
  places.

- f_digits:

  Integer. Decimal places F was reported to. Required.

- rounding:

  See
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

One-row tibble with the standard columns (see
[`recalc`](https://ianhussey.github.io/recalc/reference/recalc-package.md)).

## See also

Other pre-post designs:
[`recalc_change_sd_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_change_sd_from_r.md),
[`recalc_prepost_r()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r.md),
[`recalc_prepost_r_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r_from_f.md)

## Examples

``` r
recalc_partial_eta2_from_f(f = 117.055, df_effect = 1, df_error = 76,
                           partial_eta2 = 0.606,
                           f_digits = 3, partial_eta2_digits = 3)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 partial eta^2 = (F …    0.606          0.606          0.606              0.606
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
