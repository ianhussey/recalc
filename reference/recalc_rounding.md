# Rounding modes accepted package-wide

Every check that propagates input rounding takes a `rounding` argument.
recalc does not implement rounding itself: the interval a reported value
could have been rounded from comes from
[`roundwork::unround()`](https://lhdjung.github.io/roundwork/reference/unround.html),
and recalculated bounds are rounded back to reporting precision with
[`roundwork::reround()`](https://lhdjung.github.io/roundwork/reference/reround.html).

## Details

With the default, `NULL`, a value is checked with `"up_or_down"`. If it
is inconsistent, it is checked again as if every number had been
truncated. A value that fits only then has the verdict "consistent but
niche choices", because truncation is a form of rounding, but not one
that reporting guidelines recommend. Setting `rounding` uses that form
of rounding alone, and a fit is then plain "consistent".

The accepted values are roundwork's names:

- `"up_or_down"`: rounded to the nearest value, with ties going up or
  down. Covers round half up, half down and half to even, which all give
  the closed interval from `value - ULP/2` to `value + ULP/2`.

- `"up"`: round half up. The interval includes `value - ULP/2` but not
  `value + ULP/2`.

- `"down"`: round half down. The interval includes `value + ULP/2` but
  not `value - ULP/2`.

- `"even"`: round half to even ("bankers' rounding").

- `"trunc"`: truncated toward zero. The interval is asymmetric: from
  `value` up to (not including) `value + ULP` for `value > 0`, from
  `value - ULP` (not included) up to `value` for `value < 0`, and
  strictly between `-ULP` and `ULP` for 0.

- `"anti_trunc"`: rounded away from zero.

- `"ceiling"`, `"floor"`: always rounded up or down.

- `"ceiling_or_floor"`: either of the two.

`ULP = 10^(-digits)` is the unit of least precision implied by the digit
count. Values with `digits = Inf` (exact counts) have no interval.
recalc treats every interval as closed, so the open or closed ends only
matter for exact ties.

Before 0.8.2 the values were `"either"`, `"half_up"`, `"bankers"` and
`"truncate"`; use `"up_or_down"`, `"up"`, `"even"` and `"trunc"`.

## See also

Other helpers:
[`interval_from_digits()`](https://ianhussey.github.io/recalc/reference/interval_from_digits.md),
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md),
[`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md),
[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md),
[`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md),
[`recalc_sources()`](https://ianhussey.github.io/recalc/reference/recalc_sources.md),
[`recalc_summary`](https://ianhussey.github.io/recalc/reference/recalc_summary.md),
[`reported_interval()`](https://ianhussey.github.io/recalc/reference/reported_interval.md)
