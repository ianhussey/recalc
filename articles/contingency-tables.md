# Contingency tables: chi-squared, odds ratios and risks

``` r

library(recalc)
```

Papers report tests of association in many ways: Pearson’s chi-squared
with or without Yates’ continuity correction, the likelihood-ratio test,
Fisher’s exact test and its mid-p variants, or a Wald z-test of two
proportions.
[`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md)
computes the *p*-value under every applicable method and checks whether
any of them reproduces the reported one.

## From a table of counts

``` r

counts <- matrix(c(30, 20,
                   15, 35), nrow = 2, byrow = TRUE)
recalc_chisq(counts = counts, p = 0.002, p_digits = 3)
#> # A tibble: 1 × 11
#> # recalc:   1 of 1 reported value consistent
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 chi-square…    0.002         0.0015         0.0025            0.00153            0.00489 TRUE       consis… likelihoo…
#> # ℹ 2 more variables: last_digits_off <dbl>, significance <chr>
```

The method-by-method range is in the multiverse:

``` r

multiverse(recalc_chisq(counts = counts, p = 0.002, p_digits = 3))$method_intervals
#>             method       p_min       p_max p_min_rounded p_max_rounded statistic_min statistic_max df
#> 8           wald_z 0.001531300 0.001565402         0.002         0.002      3.162278      3.168686 NA
#> 5 likelihood_ratio 0.002367635 0.002367635         0.002         0.002      9.240166      9.240166  1
#> 7          pearson 0.002568832 0.002568832         0.003         0.003      9.090909      9.090909  1
#> 6         n1_chisq 0.002699796 0.002699796         0.003         0.003      9.000000      9.000000  1
#> 4  fisher_midp_sas 0.002908699 0.002908699         0.003         0.003            NA            NA NA
#> 3      fisher_midp 0.002908699 0.002908699         0.003         0.003            NA            NA NA
#> 1           fisher 0.004635020 0.004635020         0.005         0.005            NA            NA NA
#> 2   fisher_central 0.004635020 0.004635020         0.005         0.005            NA            NA NA
#> 9            yates 0.004891311 0.004891311         0.005         0.005      7.919192      7.919192  1
```

## From proportions and group sizes

When a paper gives percentages and group sizes rather than counts,
recalc reconstructs every table of counts consistent with the rounded
percentages:

``` r

recalc_chisq(prop1 = 0.60, prop2 = 0.30, n1 = 50, n2 = 50,
             prop_digits = 2, p = 0.003, p_digits = 3)
#> # A tibble: 1 × 11
#> # recalc:   1 of 1 reported value consistent
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 chi-square…    0.003         0.0025         0.0035            0.00157            0.00489 TRUE       consis… Pearson c…
#> # ℹ 2 more variables: last_digits_off <dbl>, significance <chr>
```

## Odds ratios and their CIs

For a 2x2 table,
[`recalc_oddsratio()`](https://ianhussey.github.io/recalc/reference/recalc_oddsratio.md)
checks a reported odds ratio and its CI across estimators (sample,
conditional maximum likelihood), CI methods (Wald, Fisher, mid-p,
profile likelihood) and both orientations of the table:

``` r

recalc_oddsratio(counts = counts, odds_ratio = 3.5,
                 or_ci_lower = 1.5, or_ci_upper = 8.1, or_digits = 1)
#> # A tibble: 5 × 11
#> # recalc:   4 of 4 reported values consistent (2 only with a niche choice); 1 row with no reported value
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 odds ratio…      3.5           3.45           3.55            0.286              3.5     TRUE       consis… cross-pro…
#> 2 odds ratio…      1.5           1.45           1.55            0.115              1.55    TRUE       consis… Wald (Woo…
#> 3 odds ratio…      8.1           8.05           8.15            0.644              8.73    TRUE       consis… mid-p exa…
#> 4 odds ratio…     NA             1.5            8.1            NA                 NA       TRUE       consis… mid-p exa…
#> 5 chi-square…     NA            NA             NA               0.00153            0.00489 NA         NA      NA        
#> # ℹ 2 more variables: last_digits_off <dbl>, significance <chr>
```

If the paper says which way round the ratio is, set
`or_orientation = "as_is"` for a sharper check.

## Percentages, risks and the number needed to treat

[`recalc_percentage()`](https://ianhussey.github.io/recalc/reference/recalc_percentage.md)
checks one percentage. If it does not fit, `matched_by` names the
denominators that would, here because two people did not answer:

``` r

recalc_percentage(count = 23, n = 51, percent = 46.9, percent_digits = 1) |> as.data.frame()
#>                    check reported reported_lower reported_upper recalculated_lower recalculated_upper consistent
#> 1 percentage = count / n     46.9          46.85          46.95           45.09804           45.09804      FALSE
#>        verdict   matched_by last_digits_off
#> 1 inconsistent if n were 49              18
```

[`recalc_risks()`](https://ianhussey.github.io/recalc/reference/recalc_risks.md)
checks a risk ratio, risk difference and number needed to treat:

``` r

recalc_risks(events1 = 15, n1 = 112, events2 = 29, n2 = 108,
             rr = 0.50, rr_digits = 2, rd = -13.5, rd_digits = 1, unit = "percent",
             nnt = 8, nnt_digits = 0)
#> # A tibble: 3 × 10
#> # recalc:   3 of 3 reported values consistent
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 risks: ris…      0.5          0.495          0.505              0.481              0.499 TRUE       consis… NA        
#> 2 risks: ris…    -13.5        -13.6          -13.4              -14                -13.5   TRUE       consis… NA        
#> 3 risks: num…      8            7              8.5                7.14               7.69  TRUE       consis… rounded up
#> # ℹ 1 more variable: last_digits_off <dbl>
```

Authors often calculate these from the percentages they print. Here
13.4% minus 8.6% is 4.8 points, but the paper says 4, which is 13% minus
9%. That is a niche choice, unless you say that the paper prints whole
percentages:

``` r

args <- list(events1 = 15, n1 = 112, events2 = 9, n2 = 105,
             rd = 4, rd_digits = 0, unit = "percent")
do.call(recalc_risks, args)$verdict
#> [1] "consistent but niche choices"
do.call(recalc_risks, c(args, percent_digits = 0))$verdict
#> [1] "consistent"
```

Most errors in a number needed to treat cannot be seen, because it is
printed as a small whole number. In a simulation, a number that was 10%
too large was inconsistent in 29% of cases, against 74% for the risk
difference and 88% for the risk ratio.

## Larger tables and simulated Fisher p-values

For tables larger than 2x2, the 2x2-only methods are dropped. Fisher’s
exact test can be slow on large tables; `fisher_simulate = TRUE` uses
Monte Carlo p-values, and `fisher_seed` makes them reproducible:

``` r

big <- matrix(c(12, 5, 9, 7, 11, 4), nrow = 2)
recalc_chisq(counts = big, p = 0.57, p_digits = 2,
             fisher_simulate = TRUE, fisher_B = 5000, fisher_seed = 1)
#> Dropping 2x2-only method(s) for a larger table: yates, fisher_central, fisher_midp, fisher_midp_sas, wald_z
#> # A tibble: 1 × 11
#> # recalc:   1 of 1 reported value consistent
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 chi-square…     0.57          0.565          0.575              0.520              0.663 TRUE       consis… Fisher's …
#> # ℹ 2 more variables: last_digits_off <dbl>, significance <chr>
```
