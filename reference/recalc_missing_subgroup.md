# Derive the implied N, mean, and SD of an unreported subgroup

Given the overall N, M, and (optionally) SD and the reported subgroups,
invert the aggregation identities used by
[`recalc_total_from_subgroups()`](https://ianhussey.github.io/recalc/reference/recalc_total_from_subgroups.md)
to recover what an unreported \\k\\-th subgroup would have to be for the
reported totals to be consistent.

## Usage

``` r
recalc_missing_subgroup(
  n,
  m,
  sd = NULL,
  overall_n,
  overall_m,
  overall_sd = NULL,
  scale_min = NULL,
  scale_max = NULL,
  n_digits = Inf,
  m_digits = NULL,
  sd_digits = NULL,
  overall_m_digits = NULL,
  overall_sd_digits = NULL,
  rounding = NULL
)
```

## Arguments

- n, m:

  Numeric vectors. Statistics for the \\k - 1\\ reported subgroups.

- sd:

  Numeric vector (optional).

- overall_n, overall_m, overall_sd:

  Numeric. Reported overall values. `overall_sd` is required to derive
  the SD row.

- scale_min, scale_max:

  Numeric. Optional logical endpoints of the measurement scale (e.g. `1`
  and `7` for a 7-point Likert). When supplied, the `M_miss` row is
  checked against `[scale_min, scale_max]` and the `SD_miss` row is
  additionally checked against the largest attainable SD from
  [`strait::sd_bounds()`](https://ianhussey.github.io/strait/reference/sd_bounds.html),
  which needs the 'strait' package. Both must be supplied together.

- n_digits, m_digits, sd_digits:

  Integer. Number of decimal places each value was reported to.
  `m_digits` and `sd_digits` have no defaults: the caller must specify
  the precision of every value they supply. `sd_digits` is required only
  when `sd` and `overall_sd` are provided. Sample sizes are exact
  counts, so `n_digits` defaults to `Inf` (a zero-width interval).
  `n_digits = 0` treats each n as rounded to the nearest integer
  (+/-0.5), which lets a reported N that differs from the sum of the
  subgroup ns by up to (k + 1)/2 pass as consistent, and doubles the
  number of rounding corners per n. `m_digits` and `sd_digits` take one
  number for all subgroups, or one per subgroup.

- overall_m_digits, overall_sd_digits:

  Integer. Number of decimal places `overall_m` and `overall_sd` were
  reported to, if it differs from the subgroups. By default `m_digits`
  and `sd_digits` are used.

- rounding:

  See
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md)
  for the accepted values.

## Value

Tibble with one row per derived quantity. The `consistent` column
reports the feasibility verdicts described in Details; `reported`
columns remain `NA` (there is no reported missing-group value).

## Details

\$\$n\_\star = N - \sum_g n_g\$\$ \$\$M\_\star = (N M - \sum_g n_g M_g)
/ n\_\star\$\$ \$\$s\_\star^2 = \big((N - 1) \text{SD}^2 - \sum_g
(n_g - 1) s_g^2 - n\_\star (M\_\star - M)^2 - \sum_g n_g (M_g -
M)^2\big) / (n\_\star - 1)\$\$

The `consistent` column reports physical-feasibility checks on the
implied missing-subgroup statistics:

- `n_miss`:

  `TRUE` iff the recalculated interval reaches \\\geq 1\\ (i.e. some
  rounding makes the missing group non-empty); `FALSE` if the reported
  subgroup Ns already saturate or exceed `overall_n`.

- `M_miss`:

  When `scale_min` and `scale_max` are supplied, `TRUE` iff the
  recalculated interval intersects `[scale_min, scale_max]`. `NA` when
  scale endpoints are not supplied (no bound to check).

- `SD_miss`:

  The implied variance (not the SD) is propagated over the rounding box.
  `FALSE`, with `NaN` bounds, if the implied variance is negative at
  every corner, so no real subgroup reconciles the reported values. If
  it is negative at only some corners, a variance of 0 is attainable,
  and the SD interval starts at 0. A missing group of exactly one
  participant has no SD (bounds `NA`); it is `TRUE` if the leftover sum
  of squares can be exactly 0, which a single participant requires. When
  `scale_min` and `scale_max` are supplied, additionally `FALSE` if the
  implied SD exceeds the largest SD attainable over the rounding box by
  any sample of \\n\_\star\\ values on `[scale_min, scale_max]` with
  mean \\M\_\star\\, as computed by
  [`strait::sd_bounds()`](https://ianhussey.github.io/strait/reference/sd_bounds.html).
  This bound is sharper than the Bhatia-Davis bound (Bhatia &
  Davis, 2000) used before recalc 0.8.4. It needs the 'strait' package.

## References

Bhatia, R., & Davis, C. (2000). A better bound on the variance.
*American Mathematical Monthly*, 107(4), 353-357.

## See also

Other subgroups:
[`recalc_sd_concentration()`](https://ianhussey.github.io/recalc/reference/recalc_sd_concentration.md),
[`recalc_total_from_subgroups()`](https://ianhussey.github.io/recalc/reference/recalc_total_from_subgroups.md)

## Examples

``` r
# 7-point Likert: bound checks via the scale endpoints (needs 'strait')
if (requireNamespace("strait", quietly = TRUE)) {
  recalc_missing_subgroup(
    n = 50,
    m = 3.50,
    sd = 1.40,
    overall_n = 100, overall_m = 4.50, overall_sd = 1.50,
    scale_min = 1, scale_max = 7,
    n_digits = Inf, m_digits = 2, sd_digits = 2
  )
}
#> # A tibble: 3 × 10
#> # recalc:   3 of 3 reported values consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 E2: n_miss = N - su…       NA             NA             NA             50    
#> 2 E2: M_miss = (N M -…       NA             NA             NA              5.48 
#> 3 E2: SD_miss = sqrt(…       NA             NA             NA              0.678
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
