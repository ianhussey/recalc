# Implied pre-post (within-person) correlation from reported SDs

For a pre/post (repeated-measures) design the change-score variance is
tied to the pre and post SDs and the within-person correlation \\r\\ by
\$\$Var(change) = SD\_{pre}^2 + SD\_{post}^2 - 2 r\\ SD\_{pre}
SD\_{post},\$\$ so a reported change SD pins down \\r\\: \$\$r =
(SD\_{pre}^2 + SD\_{post}^2 - SD\_{change}^2) / (2\\ SD\_{pre}
SD\_{post}).\$\$

## Usage

``` r
recalc_prepost_r(
  sd_pre,
  sd_post,
  sd_change,
  r = NULL,
  sd_pre_digits = NULL,
  sd_post_digits = NULL,
  sd_change_digits = NULL,
  r_digits = NULL,
  rounding = NULL
)
```

## Arguments

- sd_pre, sd_post, sd_change:

  Numeric. Reported pre, post, and change-score SDs.

- r:

  Numeric. A reported pre-post correlation to check (optional).

- sd_pre_digits, sd_post_digits, sd_change_digits:

  Integer. Decimal places each SD was reported to. Required.

- r_digits:

  Integer. Decimal places `r` was reported to; required only when `r` is
  supplied.

- rounding:

  How the reported values were rounded; see
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

One-row tibble with the standard columns (see
[`recalc`](https://ianhussey.github.io/recalc/reference/recalc-package.md)):
the recalculated `[lower, upper]` interval for the implied \\r\\.
`consistent` says whether a reported `r` lies in that interval or,
without one, whether the interval reaches \\\[-1, 1\]\\, i.e. whether
the SDs are possible together.

## Details

This is the analytic inverse of the quantity DeBruine's within
package/app obtains by simulation (it builds an exact-statistics sample
with `faux::rnorm_multi(..., empirical = TRUE)` and solves for \\r\\ by
optimisation); the closed form here avoids optimiser tolerance and
returns values outside \\\[-1, 1\]\\ so impossibility is visible.

**Possibility.** A real change SD must lie in \\\[\\\|SD\_{pre} -
SD\_{post}\|,\\ SD\_{pre} + SD\_{post}\\\]\\ (the \\r = +1\\ and \\r =
-1\\ limits). When the whole recalculated interval falls above \\+1\\ or
below \\-1\\, the three SDs cannot coexist, and `consistent` is `FALSE`
even if no `r` was reported. This assumes that all three SDs describe
the same participants. Whether a given \\r\\ is *plausible* (e.g.
negative, or near 1) is a separate, measure- dependent judgement left to
the caller.

Input rounding/truncation is propagated to the recalculated interval by
corner enumeration over the per-input preimage intervals (see
[`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md));
exact while the identity is monotone in each input across the (sub-ULP)
interval, which holds over typical reporting ranges.

## See also

Other pre-post designs:
[`recalc_change_sd_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_change_sd_from_r.md),
[`recalc_partial_eta2_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_partial_eta2_from_f.md),
[`recalc_prepost_r_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r_from_f.md)

## Examples

``` r
# Gauhar (2016) TSC-40, change SD 13.01 with the TABLE component SDs:
recalc_prepost_r(sd_pre = 6.77, sd_post = 7.45, sd_change = 13.01,
                 sd_pre_digits = 2, sd_post_digits = 2, sd_change_digits = 2)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 implied pre-post r …       NA             NA             NA             -0.677
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
# ... and with the (incompatible) TEXT component SDs:
recalc_prepost_r(sd_pre = 14.58, sd_post = 7.79, sd_change = 13.01,
                 sd_pre_digits = 2, sd_post_digits = 2, sd_change_digits = 2)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 implied pre-post r …       NA             NA             NA              0.457
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
