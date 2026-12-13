# Rounding modes accepted package-wide

Every check that propagates input rounding takes a `rounding` argument.
recalc does not implement rounding itself: the interval a reported value
could have been rounded from comes from
[`roundwork::unround()`](https://lhdjung.github.io/roundwork/reference/unround.html),
and recalculated bounds are rounded back to reporting precision with
[`roundwork::reround()`](https://lhdjung.github.io/roundwork/reference/reround.html).

## Details

- `"either"` (default): the value was rounded half up or half to even.
  Both give the closed interval `[value - ULP/2, value + ULP/2]`
  (roundwork's `"up_or_down"`).

- `"half_up"`: round half up (roundwork's `"up"`). Same interval.

- `"bankers"`: round half to even (roundwork's `"even"`). Same interval.

- `"truncate"`: truncated toward zero (roundwork's `"trunc"`). The
  interval is asymmetric: `[value, value + ULP]` for `value > 0`,
  `[value - ULP, value]` for `value < 0`, and `[-ULP, ULP]` for 0.

`ULP = 10^(-digits)` is the unit of least precision implied by the digit
count. Values with `digits = Inf` (exact counts) have no interval.

## See also

Other helpers:
[`interval_from_digits()`](https://ianhussey.github.io/recalc/reference/interval_from_digits.md),
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md),
[`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md),
[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md),
[`recalc_summary`](https://ianhussey.github.io/recalc/reference/recalc_summary.md),
[`reported_interval()`](https://ianhussey.github.io/recalc/reference/reported_interval.md)
