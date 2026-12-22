# Diagnose whether a coefficient column is standardized or unstandardized

Tests two interpretations of a coefficient column reported as "beta":
(A) the values are true betas; (B) the values are unstandardized b's
mislabeled as beta. Returns the recalculated-R^2 interval under each
interpretation so the user can see which (if either) is consistent with
the reported R^2.

## Usage

``` r
diagnose_beta_label(
  coef,
  r_y,
  sd_x,
  sd_y,
  r2,
  coef_digits = NULL,
  r_y_digits = NULL,
  sd_x_digits = NULL,
  sd_y_digits = NULL,
  r2_digits = NULL,
  rounding = "up_or_down"
)
```

## Arguments

- coef:

  Numeric vector. Reported values from the column labeled "beta" (or
  "b").

- r_y:

  Numeric vector. Zero-order correlations of predictors with Y.

- sd_x:

  Numeric vector. Predictor SDs (one per predictor).

- sd_y:

  Numeric scalar. Outcome SD.

- r2:

  Numeric. Reported model R^2.

- coef_digits, r_y_digits, sd_x_digits, sd_y_digits, r2_digits:

  Integer. Number of decimal places each value was reported to. Required
  for every value supplied (no defaults).

- rounding:

  How the reported values were rounded; see
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

Two-row tibble: one row per interpretation.

## Details

If only one is consistent, the reported R^2 fits that reading and not
the other. This does not show that the column is mislabeled: values that
are wrong for another reason can fit a reading too. If neither is
consistent, a label cannot account for the gap.

## See also

Other diagnostics:
[`diagnose_p_tails()`](https://ianhussey.github.io/recalc/reference/diagnose_p_tails.md),
[`diagnose_r2_label()`](https://ianhussey.github.io/recalc/reference/diagnose_r2_label.md)

## Examples

``` r
diagnose_beta_label(
  coef = c(-0.39, 0.47),
  r_y = c(-0.53, 0.61),
  sd_x = c(1.2, 0.5),
  sd_y = 1.4,
  r2 = 0.41,
  coef_digits = 2, r_y_digits = 2, sd_x_digits = 1, sd_y_digits = 1,
  r2_digits = 2
)
#> # A tibble: 2 × 10
#> # recalc:   0 of 2 possible readings of a label fit
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 E1 (Interp A): colu…     0.41          0.405          0.415              0.483
#> 2 E1 (Interp B): colu…     0.41          0.405          0.415              0.248
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
