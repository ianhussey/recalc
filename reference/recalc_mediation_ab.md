# Verify a reported indirect effect against the product of path coefficients

**\[experimental\]**

## Usage

``` r
recalc_mediation_ab(
  a,
  b,
  ab = NULL,
  a_digits = NULL,
  b_digits = NULL,
  ab_digits = NULL,
  rounding = NULL
)
```

## Arguments

- a, b:

  Numeric. Path coefficients.

- ab:

  Numeric. Reported indirect effect (optional).

- a_digits, b_digits, ab_digits:

  Integer. Number of decimal places each value was reported to. No
  defaults: the caller must specify the precision of every value they
  supply. `ab_digits` is required only when `ab` is provided.

- rounding:

  See
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md)
  for the accepted values.

## Value

One-row tibble.

## Details

Identity: \\ab = a \cdot b\\. Catches transcription errors in the
reported indirect effect by checking whether the rounding interval of
the reported \\ab\\ overlaps the interval implied by the rounding
intervals of \\a\\ and \\b\\.

## See also

Other mediation:
[`recalc_mediation()`](https://ianhussey.github.io/recalc/reference/recalc_mediation.md),
[`recalc_mediation_p()`](https://ianhussey.github.io/recalc/reference/recalc_mediation_p.md)

## Examples

``` r
recalc_mediation_ab(a = 0.268, b = -0.279, ab = -0.075,
                    a_digits = 3, b_digits = 3, ab_digits = 3)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check          reported reported_lower reported_upper recalculated_lower
#>   <chr>             <dbl>          <dbl>          <dbl>              <dbl>
#> 1 M1: ab = a * b   -0.075        -0.0755        -0.0745            -0.0750
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
