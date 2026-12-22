# Recalculate a mediation indirect effect and its Sobel-family p-value

**\[experimental\]**

## Usage

``` r
recalc_mediation(
  a,
  p_a,
  b,
  p_b,
  ab = NULL,
  p = NULL,
  a_digits = NULL,
  p_a_digits = NULL,
  b_digits = NULL,
  p_b_digits = NULL,
  ab_digits = NULL,
  p_digits = NULL,
  p_a_op = "eq",
  p_b_op = "eq",
  p_op = "eq",
  alternative = "two.sided",
  df_t = NULL,
  method = NULL,
  label = NULL,
  software = NULL,
  rounding = NULL
)
```

## Arguments

- a, b:

  Numeric. Path coefficients.

- p_a, p_b:

  Numeric. Reported per-path p-values.

- ab:

  Numeric. Reported indirect effect (optional).

- p:

  Numeric. Reported indirect-effect p-value (optional).

- a_digits, p_a_digits, b_digits, p_b_digits, ab_digits, p_digits:

  Integer. Number of decimal places each value was reported to. No
  defaults: the caller must specify the precision of every value they
  supply. `ab_digits` is required only when `ab` is provided; `p_digits`
  only when `p` is provided.

- p_a_op, p_b_op, p_op:

  Comparison operator for the corresponding reported p-value; see
  [`recalc_mediation_p()`](https://ianhussey.github.io/recalc/reference/recalc_mediation_p.md).

- alternative:

  `"two.sided"` (default) or `"one.sided"`: whether the reported
  per-path p-values are two- or one-tailed.

- df_t:

  Numeric vector or `NULL`. Reference distributions for the Sobel p; see
  [`recalc_mediation_p()`](https://ianhussey.github.io/recalc/reference/recalc_mediation_p.md).

- method:

  Character vector of methods to run, any subset of
  `c("sobel", "aroian", "goodman")`. `NULL` (the default) runs all
  three.

- label:

  Optional string included as a `label` column.

- software:

  Character. The program the paper says it used, one of `"SPSS"`,
  `"SAS"`, `"Stata"`, `"R"`, `"jamovi"`, `"JASP"`, `"Prism"`, `"NCSS"`,
  `"MedCalc"`, `"Python"`, `"MATLAB"`, `"OpenEpi"` or
  `"web calculator"`. It changes only the `verdict`: a value that this
  program is known not to produce, but others do, is marked
  `"other software only"`. Several can be given. `NULL` (default) means
  not stated. See
  [`recalc_choices`](https://ianhussey.github.io/recalc/reference/recalc_choices.md).

- rounding:

  See
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md)
  for the accepted values.

## Value

A tibble with one M1 row and one M2 row. The multiverse of the second is
attached; see
[`recalc_mediation_p()`](https://ianhussey.github.io/recalc/reference/recalc_mediation_p.md).

## Details

Convenience wrapper that binds the row from
[`recalc_mediation_ab()`](https://ianhussey.github.io/recalc/reference/recalc_mediation_ab.md)
(the \\ab = a \cdot b\\ identity check) with the row from
[`recalc_mediation_p()`](https://ianhussey.github.io/recalc/reference/recalc_mediation_p.md)
(the Sobel p-value check across reference distributions and variants).
See those functions for the underlying identities and caveats.

## See also

Other mediation:
[`recalc_mediation_ab()`](https://ianhussey.github.io/recalc/reference/recalc_mediation_ab.md),
[`recalc_mediation_p()`](https://ianhussey.github.io/recalc/reference/recalc_mediation_p.md)

## Examples

``` r
# Rutherford et al. 2017, HAM-D outcome - all three Sobel variants
recalc_mediation(a = 0.268, p_a = 0.038,
                 b = -0.279, p_b = 0.005,
                 ab = -0.075, p = 0.046,
                 df_t = c(32, 47),
                 a_digits = 3, p_a_digits = 3,
                 b_digits = 3, p_b_digits = 3,
                 ab_digits = 3, p_digits = 3,
                 label = "HAM-D")
#> # A tibble: 2 × 12
#> # recalc:   1 of 2 reported values consistent, 1 inconsistent (1 on the other
#> #   side of p = .05)
#>   check          reported reported_lower reported_upper recalculated_lower
#>   <chr>             <dbl>          <dbl>          <dbl>              <dbl>
#> 1 M1: ab = a * b   -0.075        -0.0755        -0.0745            -0.0750
#> 2 M2: Sobel p       0.046         0.0455         0.0465             0.0756
#> # ℹ 7 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>,
#> #   label <chr>
```
