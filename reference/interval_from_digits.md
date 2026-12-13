# Rounding interval implied by a value reported to `digits` decimal places

Optional `lo`/`hi` clamping is useful for naturally bounded quantities
(e.g. `p` values reported to 3 dp near 0 or 1).

## Usage

``` r
interval_from_digits(value, digits, lo = -Inf, hi = Inf, rounding = "either")
```

## Arguments

- value:

  Numeric. The reported value.

- digits:

  Integer. Number of decimal places it was reported to.

- lo, hi:

  Numeric. Clamping bounds for naturally bounded quantities.

- rounding:

  One of `"either"`, `"half_up"`, `"bankers"`, `"truncate"`. See
  [recalc_rounding](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

A length-2 numeric vector `c(lower, upper)`.

## See also

Other helpers:
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md),
[`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md),
[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md),
[`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md),
[`recalc_summary`](https://ianhussey.github.io/recalc/reference/recalc_summary.md),
[`reported_interval()`](https://ianhussey.github.io/recalc/reference/reported_interval.md)

## Examples

``` r
# 0.42 reported to 2 decimals could be anything in [0.415, 0.425]
interval_from_digits(0.42, 2)
#> [1] 0.415 0.425
# Counts are exact
interval_from_digits(120, Inf)
#> [1] 120 120
# A p-value cannot go below 0
interval_from_digits(0.001, 2, lo = 0)
#> [1] 0.000 0.006
```
