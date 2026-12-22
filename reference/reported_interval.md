# Reported interval implied by a value, its digits, and the comparison op

Use `op = "lt"` for reports of the form `p < .001`. The `rounding`
argument is honored only when `op == "eq"`; for the inequality
operators, the threshold is taken at face value.

## Usage

``` r
reported_interval(value, digits, op = "eq", rounding = "up_or_down")
```

## Arguments

- value:

  Numeric. The reported value.

- digits:

  Integer. Number of decimal places it was reported to.

- op:

  One of `"eq"`, `"lt"`, `"le"`, `"gt"`, `"ge"`.

- rounding:

  How the value was rounded; see
  [recalc_rounding](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

A length-2 numeric vector `c(lower, upper)`; `c(NA, NA)` when `value` is
`NULL` or `NA`.

## See also

Other helpers:
[`interval_from_digits()`](https://ianhussey.github.io/recalc/reference/interval_from_digits.md),
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md),
[`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md),
[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md),
[`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md),
[`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md),
[`recalc_sources()`](https://ianhussey.github.io/recalc/reference/recalc_sources.md),
[`recalc_summary`](https://ianhussey.github.io/recalc/reference/recalc_summary.md)

## Examples

``` r
reported_interval(0.042, 3)
#> [1] 0.0415 0.0425
reported_interval(0.001, 3, op = "lt")
#> [1]  -Inf 0.001
```
