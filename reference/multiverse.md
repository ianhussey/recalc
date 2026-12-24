# Detailed multiverse behind a recalculation

The multiverse checks
([`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md),
[`recalc_independent_t_p()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_p.md),
[`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md),
[`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md),
[`recalc_oddsratio()`](https://ianhussey.github.io/recalc/reference/recalc_oddsratio.md)
and
[`recalc_meta_smd()`](https://ianhussey.github.io/recalc/reference/recalc_meta_smd.md))
return the same standard tibble as every other check, with one row per
reported quantity. The full multiverse behind it (every combination of
analytic choices and its recalculated value) is attached to that tibble,
and `multiverse()` returns it.

## Usage

``` r
multiverse(x)
```

## Arguments

- x:

  A result returned by one of the multiverse checks.

## Value

A list. Its elements depend on the check:

- `reproduced`: a one-row data frame with every verdict and interval in
  wide form, including the hull-based verdicts and covered fractions.

- `p_results`, `d_results`, `or_results`: one row per combination of
  analytic choices and rounding corner.

- `method_intervals`, `p_method_intervals`, `d_method_intervals`,
  `ci_method_intervals`, `or_method_intervals`: one row per combination
  of discrete analytic choices, with its recalculated interval.

- `strategies`: for a meta-analysis, one row per full set of choices,
  with the software known to make it, the range of each value and
  whether each fits.

- `other_tau2`: for a meta-analysis that no strategy fits, the range of
  variances between studies that would explain every value, or `NULL`.

## See also

Other helpers:
[`interval_from_digits()`](https://ianhussey.github.io/recalc/reference/interval_from_digits.md),
[`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md),
[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md),
[`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md),
[`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md),
[`recalc_sources()`](https://ianhussey.github.io/recalc/reference/recalc_sources.md),
[`recalc_summary`](https://ianhussey.github.io/recalc/reference/recalc_summary.md),
[`reported_interval()`](https://ianhussey.github.io/recalc/reference/reported_interval.md)

## Examples

``` r
res <- recalc_independent_t_p(
  m1 = 10.3, m2 = 8.7, sd1 = 3.1, sd2 = 2.8, n1 = 50, n2 = 48,
  m_digits = 1, sd_digits = 1,
  p = 0.012, p_digits = 3
)
names(multiverse(res))
#> [1] "reproduced"       "p_results"        "method_intervals"
head(multiverse(res)$p_results)
#>     source   direction  p_method alternative
#> 84 summary m1_minus_m2   welch_t   two.sided
#> 83 summary m1_minus_m2 student_t   two.sided
#> 30 summary m1_minus_m2   welch_t   two.sided
#> 66 summary m1_minus_m2   welch_t   two.sided
#> 29 summary m1_minus_m2 student_t   two.sided
#> 65 summary m1_minus_m2 student_t   two.sided
#>                             input_adj_stats sd_interpretation   t_used  df_used
#> 84    m1:upper|m2:lower|sd1:lower|sd2:lower                sd 2.900154 95.63098
#> 83    m1:upper|m2:lower|sd1:lower|sd2:lower                sd 2.893990 96.00000
#> 30 m1:upper|m2:lower|sd1:lower|sd2:reported                sd 2.876059 95.81285
#> 66 m1:upper|m2:lower|sd1:reported|sd2:lower                sd 2.874543 95.41579
#> 29 m1:upper|m2:lower|sd1:lower|sd2:reported                sd 2.871004 96.00000
#> 65 m1:upper|m2:lower|sd1:reported|sd2:lower                sd 2.867484 96.00000
#>    p_unrounded
#> 84 0.004627313
#> 83 0.004707862
#> 30 0.004962769
#> 66 0.004988839
#> 29 0.005034397
#> 65 0.005086199
```
