# Diagnose whether a reported "R^2" is actually adjusted R^2

Tests two interpretations: (A) the value is raw R^2 - apply B4 directly;
(B) the value is adjusted R^2 - back out the implied raw R^2 via
\\R^2\_\text{raw} = 1 - (1 - R^2\_\text{adj})(N - k - 1)/(N - 1)\\ and
test that against B4.

## Usage

``` r
diagnose_r2_label(
  r2,
  betas,
  r_y,
  n,
  k,
  r2_digits = NULL,
  betas_digits = NULL,
  r_y_digits = NULL,
  n_digits = Inf,
  k_digits = Inf,
  rounding = "up_or_down"
)
```

## Arguments

- r2:

  Numeric. Reported value labelled R^2.

- betas:

  Numeric vector.

- r_y:

  Numeric vector.

- n, k:

  Numeric. Sample size and number of predictors.

- r2_digits, betas_digits, r_y_digits, n_digits, k_digits:

  Integer. Number of decimal places each value was reported to. Required
  for every value supplied (no defaults). `n_digits`, `k_digits` default
  to `Inf`: counts are exact.

- rounding:

  How the reported values were rounded; see
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

Two-row tibble.

## See also

Other diagnostics:
[`diagnose_beta_label()`](https://ianhussey.github.io/recalc/reference/diagnose_beta_label.md),
[`diagnose_p_tails()`](https://ianhussey.github.io/recalc/reference/diagnose_p_tails.md)

## Examples

``` r
diagnose_r2_label(
  r2 = 0.41,
  betas = c(-0.39, 0.47), r_y = c(-0.53, 0.61),
  n = 1923, k = 2,
  r2_digits = 2, betas_digits = 2, r_y_digits = 2
)
#> # A tibble: 2 × 10
#> # recalc:   0 of 2 possible readings of a label fit
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 E2 (Interp A): repo…     0.41          0.405          0.415              0.483
#> 2 E2 (Interp B): repo…    NA             0.406          0.416              0.483
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
