# Implied common pre-post correlation from a 2x2 RM-ANOVA interaction F

For two timepoints the Group x Time interaction \\F\\ of a 2 (group) x 2
(time) repeated-measures ANOVA equals \\t^2\\ of an independent-samples
test on the change scores, so \\F\\ fixes the pooled change-score SD
\$\$SD\_{pool} = \|\bar{d}\_1 - \bar{d}\_2\| / (\sqrt{F}\\\sqrt{1/n_1 +
1/n_2}),\$\$ where \\\bar{d}\_g\\ is the group-\\g\\ mean change.
Assuming a single common within-person \\r\\ across groups, the pooled
change variance is linear in \\r\\ and is solved in closed form. As with
[`recalc_prepost_r`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r.md),
an \\r\\ outside \\\[-1, 1\]\\ signals an \\F\\ incompatible with the
reported means and SDs, and `consistent` is then `FALSE` even if no `r`
was reported.

## Usage

``` r
recalc_prepost_r_from_f(
  f,
  m_pre1,
  sd_pre1,
  m_post1,
  sd_post1,
  n1,
  m_pre2,
  sd_pre2,
  m_post2,
  sd_post2,
  n2,
  r = NULL,
  f_digits = NULL,
  m_digits = NULL,
  sd_digits = NULL,
  r_digits = NULL,
  rounding = NULL
)
```

## Arguments

- f:

  Numeric. Reported Group x Time interaction F.

- m_pre1, sd_pre1, m_post1, sd_post1, n1:

  Numeric. Group 1 pre (baseline) and post means and SDs, and its n.

- m_pre2, sd_pre2, m_post2, sd_post2, n2:

  Numeric. Group 2 pre and post means and SDs, and its n.

- r, r_digits:

  Optional reported r to check, and its decimal places.

- f_digits, m_digits, sd_digits:

  Integer. Decimal places F, the means, and the SDs were reported to.
  Required. `m_digits` and `sd_digits` take one number for all four
  values, or one for each, in the order pre 1, post 1, pre 2, post 2.
  `n1`, `n2` are treated as exact.

- rounding:

  See
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

One-row tibble with the standard columns (see
[`recalc`](https://ianhussey.github.io/recalc/reference/recalc-package.md)).

## See also

Other pre-post designs:
[`recalc_change_sd_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_change_sd_from_r.md),
[`recalc_partial_eta2_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_partial_eta2_from_f.md),
[`recalc_prepost_r()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r.md)

## Examples

``` r
# Pu et al. (2026) HAMD-17: F(1,76) = 117.055 -> r ~ 0.885
recalc_prepost_r_from_f(
  f = 117.055,
  m_pre1 = 24.71, sd_pre1 = 4.137, m_post1 = 8.96,  sd_post1 = 5.237,
  n1 = 52,
  m_pre2 = 24.81, sd_pre2 = 3.774, m_post2 = 15.95, sd_post2 = 5.714,
  n2 = 26,
  f_digits = 3, m_digits = 2, sd_digits = 3)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 implied common pre-…       NA             NA             NA              0.884
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
