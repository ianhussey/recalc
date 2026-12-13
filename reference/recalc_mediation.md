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
  rounding = "either",
  ...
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

  Numeric vector or `NULL`. Reference distributions for the Sobel rows;
  see
  [`recalc_mediation_p()`](https://ianhussey.github.io/recalc/reference/recalc_mediation_p.md).

- method:

  Character vector of methods to run, any subset of
  `c("sobel", "aroian", "goodman")`. `NULL` (the default) runs all
  three.

- label:

  Optional string included as a `label` column.

- rounding:

  See
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md)
  for the accepted values.

- ...:

  Deprecated argument names (`two_tailed`), accepted with a warning.

## Value

Tibble: one M1 row plus one M2 row per method \\\times\\ reference
distribution.

## Details

Convenience wrapper that binds the row from
[`recalc_mediation_ab()`](https://ianhussey.github.io/recalc/reference/recalc_mediation_ab.md)
(the \\ab = a \cdot b\\ identity check) with the rows from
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
#> # A tibble: 10 × 11
#>    check               reported reported_lower reported_upper recalculated_lower
#>    <chr>                  <dbl>          <dbl>          <dbl>              <dbl>
#>  1 M1: ab = a * b        -0.075        -0.0755        -0.0745            -0.0750
#>  2 M2: Sobel p (sobel)    0.046         0.0455         0.0465             0.0933
#>  3 M2: Sobel p (sobel)    0.046         0.0455         0.0465             0.0863
#>  4 M2: Sobel p (sobel)    0.046         0.0455         0.0465             0.0885
#>  5 M2: Sobel p (aroia…    0.046         0.0455         0.0465             0.106 
#>  6 M2: Sobel p (aroia…    0.046         0.0455         0.0465             0.0970
#>  7 M2: Sobel p (aroia…    0.046         0.0455         0.0465             0.0999
#>  8 M2: Sobel p (goodm…    0.046         0.0455         0.0465             0.0800
#>  9 M2: Sobel p (goodm…    0.046         0.0455         0.0465             0.0756
#> 10 M2: Sobel p (goodm…    0.046         0.0455         0.0465             0.0770
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>, method <chr>,
#> #   reference <chr>, df_t <dbl>, label <chr>
```
