# Rounding modes accepted package-wide

Functions in `{recalc}` that propagate input rounding accept a
`rounding` argument with one of the following values:

## Details

- `"either"` (default) - assume the reported value came from either
  round-half-up *or* bankers (round-half-to-even) rounding. Both produce
  the same closed preimage interval `[value - 1/2ULP, value + 1/2ULP]`,
  since the two methods agree everywhere except on the measure-zero tie
  set.

- `"half_up"` - same closed interval. Use when you want to be explicit
  that the source used round-half-up specifically.

- `"bankers"` - same closed interval. Use when you want to be explicit
  that the source used round-half-to-even specifically.

- `"truncate"` - assume the reported value was truncated toward zero.
  The preimage interval is **asymmetric**: `[value, value + ULP]` for
  `value > 0`, `[value - ULP, value]` for `value < 0`, and
  `[-ULP, +ULP]` for `value == 0`.

Where `ULP = 10^(-digits)` is the unit of least precision implied by the
digit count.

## See also

Other helpers:
[`interval_from_digits()`](https://ianhussey.github.io/recalc/reference/interval_from_digits.md),
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md),
[`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md),
[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md),
[`recalc_summary`](https://ianhussey.github.io/recalc/reference/recalc_summary.md),
[`reported_interval()`](https://ianhussey.github.io/recalc/reference/reported_interval.md)
