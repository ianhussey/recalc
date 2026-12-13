# Rounding modes accepted package-wide

Every check that propagates input rounding takes a `rounding` argument.
recalc does not implement rounding itself: the interval a reported value
could have been rounded from comes from
[`roundwork::unround()`](https://lhdjung.github.io/roundwork/reference/unround.html),
and recalculated bounds are rounded back to reporting precision with
[`roundwork::reround()`](https://lhdjung.github.io/roundwork/reference/reround.html).
The accepted values are roundwork's names:

## Details

- `"up_or_down"` (default): rounded to the nearest value, with ties
  going up or down. Covers round half up, half down and half to even,
  which all give the closed interval `[value - ULP/2, value + ULP/2]`.

- `"up"`: round half up. Interval `[value - ULP/2, value + ULP/2)`.

- `"down"`: round half down. Interval `(value - ULP/2, value + ULP/2]`.

- `"even"`: round half to even ("bankers' rounding").

- `"trunc"`: truncated toward zero. The interval is asymmetric:
  `[value, value + ULP)` for `value > 0`, `(value - ULP, value]` for
  `value < 0`, and `(-ULP, ULP)` for 0.

- `"anti_trunc"`: rounded away from zero.

- `"ceiling"`, `"floor"`: always rounded up or down.

- `"ceiling_or_floor"`: either of the two.

`ULP = 10^(-digits)` is the unit of least precision implied by the digit
count. Values with `digits = Inf` (exact counts) have no interval.
recalc treats every interval as closed, so the open or closed ends only
matter for exact ties.

Before 0.8.2 the values were `"either"`, `"half_up"`, `"bankers"` and
`"truncate"`; use `"up_or_down"`, `"up"`, `"even"` and `"trunc"`.

\[value - ULP/2, value + ULP/2)\`.

- `"down"`: round half down. Interval
  `(value - ULP/2, value + ULP/2]: R:value%20-%20ULP/2,%20value%20+%20ULP/2)%60.%0A*%20%60%22down%22%60:%20round%20half%20down.%20Interval%20%60(value%20-%20ULP/2,%20value%20+%20ULP/2 [value, value + ULP)`
  for `value > 0`, \`(value - ULP, value\]:
  R:value,%20value%20+%20ULP)%60%20for%20%60value%20%3E%200%60,%20%60(value%20-%20ULP,%20value

## See also

Other helpers:
[`interval_from_digits()`](https://ianhussey.github.io/recalc/reference/interval_from_digits.md),
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md),
[`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md),
[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md),
[`recalc_summary`](https://ianhussey.github.io/recalc/reference/recalc_summary.md),
[`reported_interval()`](https://ianhussey.github.io/recalc/reference/reported_interval.md)
