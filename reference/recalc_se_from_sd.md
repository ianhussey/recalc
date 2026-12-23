# Recalculate the standard error of a mean from its SD and n

Identity: \\SE = SD / \sqrt{n}\\. For the mean of one group of
independent people.

## Usage

``` r
recalc_se_from_sd(
  sd,
  n,
  se = NULL,
  sd_digits = NULL,
  se_digits = NULL,
  rounding = NULL
)
```

## Arguments

- sd, n:

  Numeric. Reported SD and sample size. `n` is exact.

- se:

  Numeric. Reported SE (optional).

- sd_digits, se_digits:

  Integer. Number of decimal places each value was reported to. Required
  for every value supplied (no defaults).

- rounding:

  See
  [recalc_rounding](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

One-row tibble with the standard columns (see
[recalc](https://ianhussey.github.io/recalc/reference/recalc-package.md)).
If the values fit only when swapped, with the SE printed as the SD and
the SD as the SE, the value stays inconsistent and `matched_by` says so.

## Details

Not for SEs that were adjusted for covariates or clusters, or that are
based on the pooled SD of several groups, as those of estimated marginal
means are.

The confidence interval of a mean is not checked here; that is left for
a later version.

## Examples

``` r
recalc_se_from_sd(sd = 6.1, n = 40, se = 0.96, sd_digits = 1, se_digits = 2)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check             reported reported_lower reported_upper recalculated_lower
#>   <chr>                <dbl>          <dbl>          <dbl>              <dbl>
#> 1 SE = SD / sqrt(n)     0.96          0.955          0.965              0.957
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
