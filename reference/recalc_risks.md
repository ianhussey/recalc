# Recalculate a risk ratio, risk difference and number needed to treat

For two independent groups, from the number of events and people in
each, or from the percentages and group sizes.

## Usage

``` r
recalc_risks(
  events1 = NULL,
  n1,
  events2 = NULL,
  n2,
  prop1 = NULL,
  prop2 = NULL,
  prop_digits = NULL,
  rr = NULL,
  rd = NULL,
  nnt = NULL,
  unit = NULL,
  rr_digits = NULL,
  rd_digits = NULL,
  nnt_digits = NULL,
  orientation = c("both", "as_is"),
  percent_digits = NULL,
  nnt_rounding = NULL,
  zero_cells = NULL,
  rounding = NULL
)
```

## Arguments

- events1, events2:

  Number of people with the event in each group. Exact.

- n1, n2:

  Group sizes. Exact.

- prop1, prop2:

  Instead of `events1` and `events2`: the proportion of each group with
  the event. Divide percentages by 100.

- prop_digits:

  Decimal places of `prop1` and `prop2`: one number, or one for each. A
  percentage without decimals is a proportion with 2.

- rr:

  Reported risk ratio (optional).

- rd:

  Reported risk difference (optional).

- nnt:

  Reported number needed to treat or harm (optional).

- unit:

  `"percent"` if `rd` is in percentage points, or `"proportion"`.
  Required if `rd` is given.

- rr_digits, rd_digits, nnt_digits:

  Decimal places of each. Required for each value given.

- orientation:

  `"both"` (default) also allows group 2 compared with group 1.
  `"as_is"` allows only group 1 compared with group 2.

- percent_digits:

  Optional: decimal places of the percentages in the article, if you
  give `events1` and `events2`.

- nnt_rounding:

  `"nearest"`, `"up"`, or `NULL` (default) for both. Used only for an
  NNT without decimals.

- zero_cells:

  What to do with a group in which nobody or everybody has the event:
  `"none"`, `"add_half"`, or `NULL` (default) for both.

- rounding:

  See
  [recalc_rounding](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

A tibble with the standard columns (see
[recalc](https://ianhussey.github.io/recalc/reference/recalc-package.md)):
one row per reported value, or all three if none is given. If
percentages allow several tables of counts and two or more values are
given, a last row says whether one table gives them all.

## Details

With \\p_1\\ and \\p_2\\ the shares of people with the event in each
group: \$\$RR = p_1 / p_2, \quad RD = p_1 - p_2, \quad NNT = 1 /
\|RD\|\$\$

**Rounded percentages.** Authors often calculate these results by hand
from the percentages they print, which can change them: 13.4% minus 8.6%
is 4.8 points, but 13% minus 9% is 4. From counts, results calculated
from percentages with 0, 1 or 2 decimals are niche choices. Set
`percent_digits` to the decimals of the percentages in the article, and
a value that follows from them is "consistent". If you give `prop1` and
`prop2`, results from those numbers as printed are always tried.

**Rounding of the NNT.** Guidelines advise rounding an NNT up to the
next whole number, so a whole NNT may be rounded up or to the nearest
number. The sign is ignored, so a number needed to harm can be checked
too.

**No events in one group.** The risk ratio is then 0 or does not exist,
and some programs add 0.5 to each cell of the table. Both are tried, for
the risk difference as well.

**Not for** results that are adjusted for covariates, strata or
clusters, for hazard ratios, or for an NNT based on another baseline
risk or on survival curves. The confidence intervals are not checked
from the counts; that is left for a later version.
[`recalc_estimate_ci_p()`](https://ianhussey.github.io/recalc/reference/recalc_estimate_ci_p.md)
checks whether a risk ratio, its CI and its *p* agree.

If a value does not fit, `matched_by` says if it would fit another
result from the same counts, such as the odds ratio reported as a risk
ratio. The value stays inconsistent.

## References

Cook, R. J., & Sackett, D. L. (1995). The number needed to treat: a
clinically useful measure of treatment effect. *BMJ, 310*(6977),
452-454.
[doi:10.1136/bmj.310.6977.452](https://doi.org/10.1136/bmj.310.6977.452)

## See also

Other results from counts:
[`recalc_diagnostic_accuracy()`](https://ianhussey.github.io/recalc/reference/recalc_diagnostic_accuracy.md),
[`recalc_kappa()`](https://ianhussey.github.io/recalc/reference/recalc_kappa.md),
[`recalc_percentage()`](https://ianhussey.github.io/recalc/reference/recalc_percentage.md)

## Examples

``` r
recalc_risks(events1 = 15, n1 = 112, events2 = 29, n2 = 108,
             rr = 0.50, rr_digits = 2, rd = -13.5, rd_digits = 1, unit = "percent",
             nnt = 8, nnt_digits = 0)
#> # A tibble: 3 × 10
#> # recalc:   3 of 3 reported values consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 risks: risk ratio         0.5          0.495          0.505              0.481
#> 2 risks: risk differe…    -13.5        -13.6          -13.4              -14    
#> 3 risks: number neede…      8            7              8.5                7.14 
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
# from percentages
recalc_risks(prop1 = 0.13, prop2 = 0.27, n1 = 112, n2 = 108, prop_digits = 2,
             rr = 0.50, rr_digits = 2)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check             reported reported_lower reported_upper recalculated_lower
#>   <chr>                <dbl>          <dbl>          <dbl>              <dbl>
#> 1 risks: risk ratio      0.5          0.495          0.505              0.466
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
