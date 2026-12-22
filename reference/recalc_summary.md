# Print and summarise recalc results

Every check returns a tibble with one row per reported value (see
[recalc](https://ianhussey.github.io/recalc/reference/recalc-package.md)).
When printed, its header says how many reported values were consistent
with the recalculation.
[`summary()`](https://rdrr.io/r/base/summary.html) lists only the
inconsistent rows, with the reported value next to the range that could
be recalculated and whether it would be consistent if the reported SDs
were SEs (which does not show that they are), and the rows that are
consistent only with a niche choice or with other software than you
stated (see
[`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md)).

## Usage

``` r
# S3 method for class 'recalc_tbl'
summary(object, ...)

# S3 method for class 'summary_recalc_tbl'
print(x, ...)
```

## Arguments

- object:

  A result returned by a `recalc_*()`, `audit_*()` or `diagnose_*()`
  function.

- ...:

  Ignored.

- x:

  A summary returned by
  [`summary()`](https://rdrr.io/r/base/summary.html).

## Value

[`summary()`](https://rdrr.io/r/base/summary.html) returns a list of
class `summary_recalc_tbl` with the counts (`rows`, `checked`,
`consistent`, `inconsistent`, `errors`, how many of the consistent ones
are `niche`, `other_software` or `opposite_sign`, and how many of the
inconsistent ones are `fits_if_se`: consistent if the SDs were SEs,
`fits_if_one_tailed`, or `reversed`: on the other side of p = .05),
those `not_judged`, the readings compared by a `diagnose_*()` function,
which are not counted as checks (`readings`), the inconsistent rows
(`inconsistent_rows`), the rows that are consistent with a qualification
(`qualified_rows`) and, for
[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md)
results, the rows that failed (`failed_rows`) and the comparison within
each source (`sources`, see
[`recalc_sources()`](https://ianhussey.github.io/recalc/reference/recalc_sources.md)).
[`print()`](https://rdrr.io/r/base/print.html) returns its input
invisibly.

## Details

The result stays an ordinary tibble: dplyr verbs, `$` and `[` work as
usual.

## See also

Other helpers:
[`interval_from_digits()`](https://ianhussey.github.io/recalc/reference/interval_from_digits.md),
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md),
[`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md),
[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md),
[`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md),
[`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md),
[`recalc_sources()`](https://ianhussey.github.io/recalc/reference/recalc_sources.md),
[`reported_interval()`](https://ianhussey.github.io/recalc/reference/reported_interval.md)

## Examples

``` r
res <- recalc_independent_t(
  m1 = 10.30, m2 = 8.71, sd1 = 3.12, sd2 = 2.80, n1 = 50, n2 = 48,
  m_digits = 2, sd_digits = 2,
  d = 0.53, d_ci_lower = 0.20, d_ci_upper = 0.90, d_digits = 2
)
res
#> # A tibble: 5 × 11
#> # recalc:   2 of 4 reported values consistent (1 only with a niche choice), 2
#> #   inconsistent; 1 row with no reported value
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 t-test: p               NA            NA             NA                0.00871
#> 2 t-test: d                0.53          0.525          0.535            0.498  
#> 3 t-test: d CI lower       0.2           0.195          0.205            0.0943 
#> 4 t-test: d CI upper       0.9           0.895          0.905            0.878  
#> 5 t-test: d CI (both …    NA             0.2            0.9             NA      
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
summary(res)
#> recalc: 2 of 4 reported values consistent (1 only with a niche choice), 2 inconsistent; 1 row with no reported value
#> 
#> Inconsistent:
#>   t-test: d CI lower: reported 0.2, recalculated [0.09427, 0.1684]; off by 3 in the last digit
#>   t-test: d CI (both bounds from one combination): reported [0.2, 0.9], not reproducible by any single combination
#> 
#> Before reading these as errors in the paper, check the values you entered, and
#> whether the paper used a smaller n, covariates, weights, corrected p-values or
#> another analysis that recalc does not try.
#> 
#> Consistent, with a qualification:
#>   t-test: d CI upper: reported 0.9, consistent but niche choices: Glass's delta, SD of group 1, noncentral t CI with unequal variances [R]; Glass's delta, SD of group 1, Hedges' correction (exact), noncentral t CI [Stata, R]; Glass's delta, SD of group 1, Hedges' correction (approximate), noncentral t CI [R]; and 4 more
```
