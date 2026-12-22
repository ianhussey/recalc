# Recalculate the Sobel-family p-value for an indirect effect

**\[experimental\]**

## Usage

``` r
recalc_mediation_p(
  a,
  p_a,
  b,
  p_b,
  p = NULL,
  a_digits = NULL,
  p_a_digits = NULL,
  b_digits = NULL,
  p_b_digits = NULL,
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

- p:

  Numeric. Reported indirect-effect p-value (optional).

- a_digits, p_a_digits, b_digits, p_b_digits, p_digits:

  Integer. Number of decimal places each value was reported to. No
  defaults: the caller must specify the precision of every value they
  supply. `p_digits` is required only when `p` is provided.

- p_a_op, p_b_op, p_op:

  One of `"eq"`, `"lt"`, `"le"`, `"gt"`, `"ge"`. Use `"lt"` for reports
  of the form `p < .001`.

- alternative:

  `"two.sided"` (default) or `"one.sided"`: whether the reported
  per-path p-values are two- or one-tailed.

- df_t:

  Numeric vector or `NULL`. If `NULL`, only the normal distribution is
  used. Otherwise also a t distribution with each of these degrees of
  freedom.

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

A one-row tibble. `verdict` says which kind of choice reproduces the
reported p (see
[`recalc_choices`](https://ianhussey.github.io/recalc/reference/recalc_choices.md)).
The range for each method and reference distribution is in the
`p_results` element returned by
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md).

## Details

Identity: \\p = 2(1 - F(\|ab\| / SE\_{ab}))\\ with \\SE\_{ab}^2 = b^2
SE_a^2 + a^2 SE_b^2\\ (Sobel; `method` chooses Aroian or Goodman
variants). Each path's SE is recovered by inverting its reported
p-value, so this is a consistency check on what the original paper would
have computed under Sobel - not an endorsement over bootstrap or
Monte-Carlo CIs, which are now the field standard for indirect-effect
inference.

Bounds on the recalculated p-value are obtained by corner enumeration of
the joint rounding intervals of \\a\\, \\p_a\\, \\b\\, \\p_b\\ (via
[`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md)).
The reported p is checked once, against every requested method and
reference distribution; the normal distribution is always included.

## See also

Other mediation:
[`recalc_mediation()`](https://ianhussey.github.io/recalc/reference/recalc_mediation.md),
[`recalc_mediation_ab()`](https://ianhussey.github.io/recalc/reference/recalc_mediation_ab.md)

## Examples

``` r
# Rutherford et al. 2017, HAM-D outcome - all three Sobel variants
recalc_mediation_p(a = 0.268, p_a = 0.038,
                   b = -0.279, p_b = 0.005,
                   p = 0.046, df_t = c(32, 47),
                   a_digits = 3, p_a_digits = 3,
                   b_digits = 3, p_b_digits = 3, p_digits = 3,
                   label = "HAM-D")
#> # A tibble: 1 × 12
#> # recalc:   0 of 1 reported value consistent, 1 inconsistent (1 on the other
#> #   side of p = .05)
#>   check       reported reported_lower reported_upper recalculated_lower
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>
#> 1 M2: Sobel p    0.046         0.0455         0.0465             0.0756
#> # ℹ 7 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>,
#> #   label <chr>
```
