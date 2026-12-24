# Recalculate sensitivity, specificity and predictive values

For a test with two outcomes, compared with a reference standard.

## Usage

``` r
recalc_diagnostic_accuracy(
  tp,
  fn,
  fp,
  tn,
  sensitivity = NULL,
  specificity = NULL,
  ppv = NULL,
  npv = NULL,
  unit = NULL,
  sensitivity_digits = NULL,
  specificity_digits = NULL,
  ppv_digits = NULL,
  npv_digits = NULL,
  rounding = NULL
)
```

## Arguments

- tp, fn:

  People with the condition who tested positive (`tp`) and negative
  (`fn`).

- fp, tn:

  People without the condition who tested positive (`fp`) and negative
  (`tn`).

- sensitivity, specificity, ppv, npv:

  Reported values (each optional).

- unit:

  `"percent"` or `"proportion"`: how the values are printed. Required if
  any is given.

- sensitivity_digits, specificity_digits, ppv_digits, npv_digits:

  Decimal places of each. Required for each value given.

- rounding:

  See
  [recalc_rounding](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

A tibble with the standard columns (see
[recalc](https://ianhussey.github.io/recalc/reference/recalc-package.md)):
one row per reported value, or all four if none is given.

## Details

\$\$sensitivity = \frac{TP}{TP + FN}, \quad specificity = \frac{TN}{TN +
FP}\$\$ \$\$PPV = \frac{TP}{TP + FP}, \quad NPV = \frac{TN}{TN + FN}\$\$

**Predictive values** depend on how common the condition is. If the
paper calculated them for another prevalence than the one in the table,
as case-control studies should, they cannot be checked here.

If a value does not fit, `matched_by` says if it would fit another of
the four measures, for example because the rows and columns of the table
were read the wrong way round. The value stays inconsistent.

The confidence intervals are not checked; that is left for a later
version.

## See also

Other results from counts:
[`recalc_kappa()`](https://ianhussey.github.io/recalc/reference/recalc_kappa.md),
[`recalc_percentage()`](https://ianhussey.github.io/recalc/reference/recalc_percentage.md),
[`recalc_risks()`](https://ianhussey.github.io/recalc/reference/recalc_risks.md)

## Examples

``` r
recalc_diagnostic_accuracy(
  tp = 45, fn = 7, fp = 12, tn = 88, sensitivity = 86.5, specificity = 88.0,
  unit = "percent", sensitivity_digits = 1, specificity_digits = 1
)
#> # A tibble: 2 × 10
#> # recalc:   2 of 2 reported values consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 diagnostic accuracy…     86.5           86.4           86.6               86.5
#> 2 diagnostic accuracy…     88             88.0           88.0               88  
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
