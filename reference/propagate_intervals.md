# Propagate input rounding intervals through a function by corner enumeration

Returns the min and max of `fn` over the Cartesian product of input
intervals. Exact when `fn` is monotone in each input over the interval.
Where it is not, add the turning point to that input's vector, e.g.
`c(lower, upper, 0)` for a function of `abs(x)` when 0 is inside the
interval: `fn` is evaluated at every value given.

## Usage

``` r
propagate_intervals(fn, inputs, na.rm = FALSE)
```

## Arguments

- fn:

  Function of the named inputs, returning a single number.

- inputs:

  Named list of `c(lower, upper)` intervals, each optionally with
  further values to try.

- na.rm:

  Logical. Leave out corners where `fn` returns `NA`.

## Value

A named numeric vector `c(lower = , upper = )`.

## Details

The checks in this package go one step further. When the corners alone
say that a reported value is inconsistent, they search the inside of the
box for inputs that reproduce it before returning that verdict.

## See also

Other helpers:
[`interval_from_digits()`](https://ianhussey.github.io/recalc/reference/interval_from_digits.md),
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md),
[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md),
[`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md),
[`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md),
[`recalc_sources()`](https://ianhussey.github.io/recalc/reference/recalc_sources.md),
[`recalc_summary`](https://ianhussey.github.io/recalc/reference/recalc_summary.md),
[`reported_interval()`](https://ianhussey.github.io/recalc/reference/reported_interval.md)

## Examples

``` r
# Range of a / b when a = 1.2 and b = 0.4 were each reported to 1 decimal
propagate_intervals(
  function(a, b) a / b,
  list(a = interval_from_digits(1.2, 1), b = interval_from_digits(0.4, 1))
)
#>    lower    upper 
#> 2.555556 3.571429 
```
