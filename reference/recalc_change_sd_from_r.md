# Change-score SD expected for a given pre-post correlation (reverse direction)

\\SD\_{change} = \sqrt{SD\_{pre}^2 + SD\_{post}^2 - 2 r\\ SD\_{pre}
SD\_{post}}\\. The complement of
[`recalc_prepost_r`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r.md):
given component SDs and a correlation, what change SD should appear?
Useful for checking a reported change SD against the change SD a normal
\\r\\ (say 0.5) would produce.

## Usage

``` r
recalc_change_sd_from_r(
  sd_pre,
  sd_post,
  r,
  sd_change = NULL,
  sd_pre_digits = NULL,
  sd_post_digits = NULL,
  r_digits = NULL,
  sd_change_digits = NULL,
  rounding = NULL
)
```

## Arguments

- sd_pre, sd_post:

  Numeric. Reported pre-test and post-test SDs.

- r:

  Numeric. Pre-post correlation to assume.

- sd_change:

  Numeric. A reported change SD to check (optional).

- sd_pre_digits, sd_post_digits:

  Integer. Decimal places `sd_pre` / `sd_post` were reported to.
  Required.

- r_digits:

  Integer. Decimal places `r` was reported to. Required.

- sd_change_digits:

  Integer. Required only when `sd_change` is given.

- rounding:

  How the reported values were rounded; see
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

One-row tibble with the standard columns (see
[`recalc`](https://ianhussey.github.io/recalc/reference/recalc-package.md)).

## See also

Other pre-post designs:
[`recalc_partial_eta2_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_partial_eta2_from_f.md),
[`recalc_prepost_r()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r.md),
[`recalc_prepost_r_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r_from_f.md)

## Examples

``` r
recalc_change_sd_from_r(sd_pre = 14.58, sd_post = 7.79, r = 0.46,
                        sd_pre_digits = 2, sd_post_digits = 2, r_digits = 2)
#> # A tibble: 1 × 10
#> # recalc:   no reported value to check
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 change SD = sqrt(sd…       NA             NA             NA               12.9
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
