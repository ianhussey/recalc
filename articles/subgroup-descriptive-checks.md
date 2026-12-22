# Descriptive-Statistic Consistency between Whole Sample and Subgroups

## Purpose

Papers that report a Table 1 (whole sample) and demographic / cell
breakdowns (subgroups) leak more information than is usually exploited.
The aggregation identities are hard mathematical relationships:

- $`N`$ across cells must sum to the total $`N`$.
- Subgroup means must combine, weighted by cell size, to the overall
  mean.
- Subgroup SDs and means together must combine to the overall SD via the
  total-variance decomposition.

Failures of any one of these are not “rounding noise”: they are evidence
that a subgroup is missing or misreported, that overall and cell counts
were not computed from the same observations, or that the table was
hand-assembled.

This vignette catalogues two checks (`E1` and `E2`) for
descriptive-statistic consistency between whole sample and subgroups.

**Inputs are rounded.** As with every other identity in
[recalc](https://ianhussey.github.io/recalc/), each numeric input is
paired with a `*_digits` argument specifying its reported precision.
Rounding is propagated through the identity by corner enumeration;
checks pass iff reported and recalculated intervals overlap.

**Notation.** $`N = \sum_g n_g`$ is the overall sample size, $`M`$ the
overall mean, $`\text{SD}`$ the overall SD; $`n_g`$, $`M_g`$, $`s_g`$
are subgroup statistics for $`g = 1, \ldots, k`$.

``` r

library(recalc)
```

## E1. Whole-sample N, M, SD from subgroups

Three identities, all simultaneously testable from a Table 1:

``` math
N = \sum_g n_g
```
``` math
M = \sum_g n_g M_g \,/\, N
```
``` math
\text{SD}^2 = \big[\sum_g (n_g - 1) s_g^2 + \sum_g n_g (M_g - M)^2\big] \,/\, (N - 1)
```

The SD identity is the **total-variance decomposition** (within +
between sums of squares). The textbook “pooled SD”

``` math
\text{SD}_\text{pooled} = \sqrt{\sum_g (n_g - 1) s_g^2 / \sum_g (n_g - 1)}
```

is only equal to the total SD when subgroup means coincide; using it as
the check would false-flag any paper whose subgroup means differ.
[`recalc_total_from_subgroups()`](https://ianhussey.github.io/recalc/reference/recalc_total_from_subgroups.md)
uses the correct decomposition.

``` r

recalc_total_from_subgroups(
  n = c(40, 40),
  m = c(4.71, 5.20),
  sd = c(2.04, 2.32),
  overall_n  = 80,
  overall_m  = 4.96,
  overall_sd = 2.18,
  m_digits = 2, sd_digits = 2
)
#> # A tibble: 3 × 10
#> # recalc:   3 of 3 reported values consistent
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 E1: N = su…    80             80             80                 80                 80    TRUE       consis… NA        
#> 2 E1: M = (s…     4.96           4.96           4.96               4.95               4.96 TRUE       consis… NA        
#> 3 E1: SD = s…     2.18           2.17           2.18               2.18               2.19 TRUE       consis… NA        
#> # ℹ 1 more variable: last_digits_off <dbl>
```

Sample sizes are counts, not rounded values, so `n_digits` defaults to
`Inf`, which gives each $`n_g`$ and $`N`$ a rounding interval of width
zero. Passing `n_digits = 0` would instead treat each of them as rounded
to the nearest whole number ($`\pm 0.5`$). Summed over $`k`$ subgroups,
that tolerance is $`\pm k/2`$, and a reported $`N`$ that differs from
$`\sum_g n_g`$ by up to $`(k + 1)/2`$ participants would pass: with two
subgroups of 16, a reported $`N`$ of 33 would be judged consistent.
Exact counts also keep the computation fast, because an input with a
zero-width interval adds no corners to the rounding box.

If the paper reports only $`N`$ and means by subgroup, omit `sd` (and
`overall_sd`); the function returns the $`N`$ and $`M`$ rows only.

A mismatch is the forensic signal. Below, the reported overall SD has
been replaced with an implausible value:

``` r

recalc_total_from_subgroups(
  n = c(40, 40),
  m = c(4.71, 5.20),
  sd = c(2.04, 2.32),
  overall_n  = 80,
  overall_m  = 4.96,
  overall_sd = 5.00,
  m_digits = 2, sd_digits = 2
)
#> # A tibble: 3 × 10
#> # recalc:   2 of 3 reported values consistent, 1 inconsistent
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 E1: N = su…    80             80             80                 80                 80    TRUE       consis… NA        
#> 2 E1: M = (s…     4.96           4.96           4.96               4.95               4.96 TRUE       consis… NA        
#> 3 E1: SD = s…     5              5.00           5.00               2.18               2.19 FALSE      incons… NA        
#> # ℹ 1 more variable: last_digits_off <dbl>
```

The `SD` row’s `consistent` column is `FALSE`: the reported
$`\text{SD} = 5.00`$ lies far outside the recalculated interval.

## E2. Implied N, M, SD of an unreported subgroup

When the paper reports the overall statistics and only $`k - 1`$ of
$`k`$ subgroups, the missing subgroup is determined by inverting E1:

``` math
n_\star = N - \sum_g n_g
```
``` math
M_\star = (N M - \sum_g n_g M_g) \,/\, n_\star
```
``` math
s_\star^2 = \big[(N - 1)\,\text{SD}^2 - \sum_g (n_g - 1) s_g^2 - n_\star (M_\star - M)^2 - \sum_g n_g (M_g - M)^2\big] \,/\, (n_\star - 1)
```

[`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md)
returns the implied $`n_\star`$, $`M_\star`$, $`s_\star`$ as
rounding-aware intervals. The `reported` column is always `NA` (there is
no reported missing-group value); the `consistent` column reports
**physical-feasibility** checks on the implied statistics, not the
standard reported-vs-recalculated overlap.

``` r

recalc_missing_subgroup(
  n = 40,
  m = 4.71,
  sd = 2.04,
  overall_n  = 80,
  overall_m  = 4.96,
  overall_sd = 2.18,
  m_digits = 2, sd_digits = 2
)
#> # A tibble: 3 × 10
#> # recalc:   2 of 2 reported values consistent; 1 row with no reported value
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 E2: n_miss…       NA             NA             NA              40                 40    TRUE       NA      NA        
#> 2 E2: M_miss…       NA             NA             NA               5.19               5.22 NA         NA      NA        
#> 3 E2: SD_mis…       NA             NA             NA               2.29               2.33 TRUE       NA      NA        
#> # ℹ 1 more variable: last_digits_off <dbl>
```

The output says: an unreported second subgroup of exactly 40 people,
with mean around 5.2 and SD around 2.3, would reconcile the reported
totals with the reported first group. If the paper later reveals a
missing group with statistics far outside these intervals, the table is
inconsistent.

### Feasibility on the `consistent` column

With no scale supplied, the `consistent` verdicts are:

- `n_miss` — `TRUE` iff the recalculated interval reaches $`\geq 1`$
  (some rounding makes the missing group non-empty); `FALSE` if the
  reported subgroups already saturate or exceed `overall_n`.
- `M_miss` — `NA` (no bound to check against).
- `SD_miss` — the implied *variance* is propagated through the rounding
  box, and the SD interval is its square root. `FALSE`, with `NaN`
  bounds, if the implied variance is negative everywhere in the box, so
  that no real subgroup can reconcile the reported values; `TRUE`
  otherwise. If the variance is negative in only part of the box, a
  variance of exactly 0 is attainable (it is continuous in the inputs),
  so the SD interval starts at 0. A missing group of exactly one
  participant has no SD, so its bounds are `NA`; it is `TRUE` if the sum
  of squares left for it can be exactly 0, which a single participant
  requires.

For example, shrinking the reported overall SD to an implausible 0.10
makes the implied variance for the missing group negative everywhere in
the rounding box — the SD row’s bounds become `NaN` and `consistent` is
`FALSE`:

``` r



recalc_missing_subgroup(
  n = 40,
  m = 4.71,
  sd = 2.04,
  overall_n  = 80,
  overall_m  = 4.96,
  overall_sd = 0.10,
  m_digits = 2, sd_digits = 2
)
#> # A tibble: 3 × 10
#> # recalc:   1 of 2 reported values consistent, 1 inconsistent; 1 row with no reported value
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 E2: n_miss…       NA             NA             NA              40                 40    TRUE       NA      NA        
#> 2 E2: M_miss…       NA             NA             NA               5.19               5.22 NA         NA      NA        
#> 3 E2: SD_mis…       NA             NA             NA             NaN                NaN    FALSE      NA      NA        
#> # ℹ 1 more variable: last_digits_off <dbl>
```

### Supplying scale endpoints sharpens the check

If the measurement scale has known logical endpoints — a Likert response
anchored 1–7, a percentage 0–100, an age in years — pass them via
`scale_min` and `scale_max`. The function then checks two additional
bounds:

1.  **Mean must lie within the scale.** $`M_\star \in [a, b]`$.
2.  **SD cannot exceed the largest attainable SD.** For a sample of
    $`n_\star`$ values on $`[a, b]`$ with mean $`M_\star`$, only SDs up
    to a maximum are possible. recalc gets that maximum from
    [`strait::sd_bounds()`](https://github.com/ianhussey/strait), which
    accounts for $`n_\star`$ as well as the scale and the mean, so it is
    sharper than the Bhatia-Davis bound
    $`\sqrt{\frac{n_\star}{n_\star - 1}(M_\star - a)(b - M_\star)}`$
    (Bhatia & Davis, 2000) for small groups.

The SD check needs the ‘strait’ package
(`remotes::install_github("ianhussey/strait")`). For GRIM, GRIMMER and
other bounds checks on reported means and SDs, use strait directly.

When endpoints are supplied, `consistent` for `M_miss` becomes
`TRUE`/`FALSE` and the SD row additionally checks the largest attainable
SD. Here is a configuration where the implied missing-group SD exceeds
what is physically achievable on a tight $`[3, 5]`$ scale:

``` r

recalc_missing_subgroup(
  n = 50,
  m = 4.00,
  sd = 0.50,
  overall_n  = 100, overall_m = 4.00, overall_sd = 1.50,
  scale_min = 3, scale_max = 5,
  m_digits = 2, sd_digits = 2
)
#> # A tibble: 3 × 10
#> # recalc:   2 of 3 reported values consistent, 1 inconsistent
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 E2: n_miss…       NA             NA             NA              50                 50    TRUE       NA      NA        
#> 2 E2: M_miss…       NA             NA             NA               3.98               4.01 TRUE       NA      NA        
#> 3 E2: SD_mis…       NA             NA             NA               2.06               2.08 FALSE      NA      NA        
#> # ℹ 1 more variable: last_digits_off <dbl>
```

The reported overall SD of 1.50 forces the unreported group to carry the
missing variance — but the maximum SD achievable for any $`n = 50`$
sample on $`[3, 5]`$ with mean 4 is about 1.01, well below the implied
$`\approx 2.07`$. The SD row is `FALSE`.

And a case where the implied missing mean lands outside the scale:

``` r



recalc_missing_subgroup(
  n = 50,
  m = 3.00,
  sd = 1.40,
  overall_n  = 100, overall_m = 6.00, overall_sd = 1.50,
  scale_min = 1, scale_max = 7,
  m_digits = 2, sd_digits = 2
)
#> # A tibble: 3 × 10
#> # recalc:   1 of 3 reported values consistent, 2 inconsistent
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 E2: n_miss…       NA             NA             NA              50                 50    TRUE       NA      NA        
#> 2 E2: M_miss…       NA             NA             NA               8.98               9.02 FALSE      NA      NA        
#> 3 E2: SD_mis…       NA             NA             NA             NaN                NaN    FALSE      NA      NA        
#> # ℹ 1 more variable: last_digits_off <dbl>
```

The implied missing mean is around 9, outside $`[1, 7]`$. Both the M and
SD rows flag — the SD row because no real bounded subgroup can have a
mean outside the scale.

## Summary

The package’s `E` group covers two checks on the relationship between
whole-sample and subgroup descriptive statistics. Both are exact
mathematical identities.

[`recalc_total_from_subgroups()`](https://ianhussey.github.io/recalc/reference/recalc_total_from_subgroups.md)
(E1) checks $`N`$, $`M`$, and $`\text{SD}`$ of the overall sample
against the corresponding subgroup statistics using the correct
total-variance decomposition; mismatch implies the overall row and
subgroup rows were not computed from the same observations.
[`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md)
(E2) inverts the identity to recover what an unreported $`k`$-th
subgroup would have to be, returning rounding-aware intervals and `NaN`
bounds when the implied SD is strictly infeasible. Both are
deterministic: they pass or fail on arithmetic, and rounding propagation
has well-defined semantics.

Each function follows the package convention: every reported value pairs
with a `*_digits` argument, rounding is propagated through the identity,
and the recalculated interval is returned as `[lower, upper]`. Checks
pass iff the reported and recalculated intervals overlap.
