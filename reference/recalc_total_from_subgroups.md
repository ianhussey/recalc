# Recalculate overall N, mean, and SD from subgroup statistics

Identities: \$\$N = \sum_g n_g\$\$ \$\$M = \sum_g n_g M_g / N\$\$
\$\$\text{SD}^2 = \big(\sum_g (n_g - 1) s_g^2 + \sum_g n_g (M_g -
M)^2\big) / (N - 1)\$\$

## Usage

``` r
recalc_total_from_subgroups(
  n,
  m,
  sd = NULL,
  overall_n = NULL,
  overall_m = NULL,
  overall_sd = NULL,
  n_digits = Inf,
  m_digits = NULL,
  sd_digits = NULL,
  overall_m_digits = NULL,
  overall_sd_digits = NULL,
  rounding = NULL
)
```

## Arguments

- n:

  Integer vector of subgroup sample sizes.

- m:

  Numeric vector of subgroup means.

- sd:

  Numeric vector of subgroup SDs (optional; if `NULL` the SD row is
  omitted).

- overall_n, overall_m, overall_sd:

  Reported overall values (optional).

- n_digits, m_digits, sd_digits:

  Integer. Number of decimal places each value was reported to.
  `m_digits` and `sd_digits` have no defaults: the caller must specify
  the precision of every value they supply. `sd_digits` is required only
  when `sd` is provided. Sample sizes are exact counts, so `n_digits`
  defaults to `Inf` (a zero-width interval). `n_digits = 0` treats each
  n as rounded to the nearest integer (+/-0.5), which lets a reported N
  that differs from the sum of the subgroup ns by up to (k + 1)/2 pass
  as consistent, and doubles the number of rounding corners per n.
  `m_digits` and `sd_digits` take one number for all subgroups, or one
  per subgroup.

- overall_m_digits, overall_sd_digits:

  Integer. Number of decimal places `overall_m` and `overall_sd` were
  reported to, if it differs from the subgroups. By default `m_digits`
  and `sd_digits` are used.

- rounding:

  See
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md)
  for the accepted values.

## Value

Tibble with one row per checked quantity.

## Details

The SD identity is the total-variance decomposition (within + between
SS). The textbook "pooled SD" formula \\\sqrt{\sum_g (n_g - 1) s_g^2 /
\sum_g (n_g - 1)}\\ equals total SD only when subgroup means coincide;
using it as a check would false-flag any paper whose subgroup means
differ.

Mismatch is a forensic signal: subgroup statistics were not computed
from the same observations as the overall statistics, a subgroup is
missing or misreported, or rounding was applied differently across rows.

## See also

Other subgroups:
[`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md),
[`recalc_sd_concentration()`](https://ianhussey.github.io/recalc/reference/recalc_sd_concentration.md)

## Examples

``` r
recalc_total_from_subgroups(
  n    = c(16, 16),
  m = c(4.50, 4.90),
  sd   = c(2.30, 2.50),
  overall_n = 32, overall_m = 4.70, overall_sd = 2.42,
  n_digits = Inf, m_digits = 2, sd_digits = 2
)
#> # A tibble: 3 × 10
#> # recalc:   2 of 3 reported values consistent, 1 inconsistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 E1: N = sum n_g         32             32             32                 32   
#> 2 E1: M = (sum n_g M_…     4.7            4.70           4.70               4.70
#> 3 E1: SD = sqrt((sum …     2.42           2.42           2.42               2.37
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
