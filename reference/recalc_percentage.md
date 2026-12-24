# Recalculate a percentage from a count and its denominator

For entries such as "23 (45.1%)" in a table of participants.

## Usage

``` r
recalc_percentage(
  count,
  n,
  percent = NULL,
  percent_digits = NULL,
  rounding = NULL
)
```

## Arguments

- count:

  Number of people or events. Exact.

- n:

  The denominator: the number of people that the percentage is based on.
  Exact.

- percent:

  Reported percentage (optional).

- percent_digits:

  Decimal places of `percent`. Required if it is given.

- rounding:

  See
  [recalc_rounding](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

One-row tibble with the standard columns (see
[recalc](https://ianhussey.github.io/recalc/reference/recalc-package.md)).

## Details

\$\$percentage = 100 \times count / n\$\$

**Missing data.** Give the number of people that the percentage is based
on. In many tables that is not the size of the group, because some
people did not answer. If the percentage does not fit `n`, `matched_by`
names the denominators that would fit. The value stays inconsistent,
because some denominator fits many wrong percentages too.

**Not for** weighted or adjusted percentages, or percentages adjusted to
add up to 100.

For a proportion, move the decimal point: .451 is a `percent` of 45.1
with `percent_digits = 1`.

## See also

Other results from counts:
[`recalc_diagnostic_accuracy()`](https://ianhussey.github.io/recalc/reference/recalc_diagnostic_accuracy.md),
[`recalc_kappa()`](https://ianhussey.github.io/recalc/reference/recalc_kappa.md),
[`recalc_risks()`](https://ianhussey.github.io/recalc/reference/recalc_risks.md)

## Examples

``` r
recalc_percentage(count = 23, n = 51, percent = 45.1, percent_digits = 1)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 percentage = count …     45.1           45.0           45.2               45.1
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
# 23 of 51 is not 46.9%, but 23 of 49 is
recalc_percentage(count = 23, n = 51, percent = 46.9, percent_digits = 1)
#> # A tibble: 1 × 10
#> # recalc:   0 of 1 reported value consistent, 1 inconsistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 percentage = count …     46.9           46.8           47.0               45.1
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
