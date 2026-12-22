# Pre-post designs and reliability

``` r

library(recalc)
```

## The correlation implied by pre, post and change-score SDs

The SD of a change score is fixed by the pre and post SDs and their
correlation:

``` math
SD_{change}^2 = SD_{pre}^2 + SD_{post}^2 - 2 r \, SD_{pre} SD_{post}
```

So a paper that reports all three SDs implies a pre-post correlation,
which must lie between -1 and 1 and is usually positive. In Gauhar
(2016), the table’s SDs imply a strongly negative correlation, which is
implausible for a repeated measure. A correlation that could not lie
between -1 and 1 at all would give `consistent = FALSE`:

``` r

recalc_prepost_r(sd_pre = 6.77, sd_post = 7.45, sd_change = 13.01,
                 sd_pre_digits = 2, sd_post_digits = 2,
                 sd_change_digits = 2)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 implied pr…       NA             NA             NA             -0.677             -0.670 TRUE       consis… NA        
#> # ℹ 1 more variable: last_digits_off <dbl>
```

The inverse,
[`recalc_change_sd_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_change_sd_from_r.md),
gives the change-score SD implied by a correlation, for example a
plausible range of r when none is reported:

``` r

recalc_change_sd_from_r(sd_pre = 14.58, sd_post = 7.79, r = 0.46,
                        sd_pre_digits = 2, sd_post_digits = 2, r_digits = 2)
#> # A tibble: 1 × 10
#> # recalc:   no reported value to check
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 change SD …       NA             NA             NA               12.9               13.0 NA         NA      NA        
#> # ℹ 1 more variable: last_digits_off <dbl>
```

## A paired *t*-test and the correlation it implies

A paired *t*-test needs the pre-post correlation, which papers rarely
report.
[`recalc_paired_t()`](https://ianhussey.github.io/recalc/reference/recalc_paired_t.md)
allows any correlation from -1 to 1, and shows the one that the reported
*t* and *p* imply:

``` r

args <- list(
  m1 = 24.7, m2 = 21.9, sd1 = 6.1, sd2 = 6.8, n = 40, m_digits = 1, sd_digits = 1,
  t = 3.02, t_digits = 2, p = 0.004, p_digits = 3
)
do.call(recalc_paired_t, args)
#> # A tibble: 4 × 11
#> # recalc:   3 of 3 reported values consistent; 1 row with no reported value
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 paired t-t…    3.02          3.02           3.02             1.31e+ 0             30.6   TRUE       consis… NA        
#> 2 paired t-t…    0.004         0.0035         0.0045           7.34e-29              0.197 TRUE       consis… NA        
#> 3 paired t-t…   NA            NA             NA               NA                    NA     TRUE       consis… NA        
#> 4 paired t-t…   NA            NA             NA                5.53e- 1              0.628 NA         NA      NA        
#> # ℹ 2 more variables: last_digits_off <dbl>, significance <chr>
```

If the paper reports the correlation, give it with its decimals. The
values must then fit that correlation, within its rounding:

``` r

do.call(recalc_paired_t, c(args, r = 0.59, r_digits = 2))
#> # A tibble: 4 × 11
#> # recalc:   4 of 4 reported values consistent
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 paired t-t…    3.02          3.02           3.02              2.87               3.17    TRUE       consis… NA        
#> 2 paired t-t…    0.004         0.0035         0.0045            0.00300            0.00664 TRUE       consis… NA        
#> 3 paired t-t…   NA            NA             NA                NA                 NA       TRUE       consis… NA        
#> 4 paired t-t…    0.59          0.585          0.595             0.553              0.628   TRUE       consis… NA        
#> # ℹ 2 more variables: last_digits_off <dbl>, significance <chr>
```

You can also set a range. Values that need a correlation outside it are
then inconsistent:

``` r

do.call(recalc_paired_t, c(args, list(r_range = c(0.7, 0.9))))
#> # A tibble: 3 × 11
#> # recalc:   0 of 2 reported values consistent, 2 inconsistent; 1 row with no reported value
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 paired t-t…    3.02          3.02           3.02          3.36                   6.23    FALSE      incons… NA        
#> 2 paired t-t…    0.004         0.0035         0.0045        0.000000245            0.00173 FALSE      incons… NA        
#> 3 paired t-t…   NA            NA             NA             0.553                  0.628   NA         NA      NA        
#> # ℹ 2 more variables: last_digits_off <dbl>, significance <chr>
```

Choose a range with care. Published pre-post correlations vary so much
that a narrow range flags many correct results. In simulations with 50
people and correlations spread like those in a review of 811 published
ones, a range of .25 to .9 flagged 15% of correct *p*-values, and .40 to
.81 flagged 32%.

An implied correlation near 0 in every row of a table is worth a look.
An independent-samples test, used by mistake, would give the same.

## The correlation implied by a group × time F

In a two-group pre-post design, the interaction *F* depends on the
pre-post correlation.
[`recalc_prepost_r_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_prepost_r_from_f.md)
recovers the correlation the reported *F* implies. In Pu et al. (2026)
it is about .885, high but plausible for a depression scale measured
twice; an implied correlation near or beyond 1, or negative, would point
to an error:

``` r

recalc_prepost_r_from_f(
  f = 117.055,
  m_pre1 = 24.71, sd_pre1 = 4.137, m_post1 = 8.96, sd_post1 = 5.237, n1 = 52,
  m_pre2 = 24.81, sd_pre2 = 3.774, m_post2 = 15.95, sd_post2 = 5.714, n2 = 26,
  f_digits = 3, m_digits = 2, sd_digits = 3
)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 implied co…       NA             NA             NA              0.884              0.886 TRUE       consis… NA        
#> # ℹ 1 more variable: last_digits_off <dbl>
```

[`recalc_partial_eta2_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_partial_eta2_from_f.md)
checks a reported partial eta-squared against the *F* and its degrees of
freedom.

## Cronbach’s alpha from item correlations and SDs

When a paper reports the item correlation matrix and item SDs, alpha is
determined by them.
[`recalc_alpha_from_cor_sd()`](https://ianhussey.github.io/recalc/reference/recalc_alpha_from_cor_sd.md)
checks a reported alpha. In this example the reported .78 is higher than
the .74 the table implies:

``` r

R <- matrix(c(1.00, 0.50, 0.40,
              0.50, 1.00, 0.60,
              0.40, 0.60, 1.00), 3, 3)
recalc_alpha_from_cor_sd(cor_mat = R, sd = c(1.20, 1.10, 0.90), alpha = 0.78,
                         cor_mat_digits = 2, sd_digits = 2, alpha_digits = 2)
#> # A tibble: 1 × 10
#> # recalc:   0 of 1 reported value consistent, 1 inconsistent
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 D1: alpha …     0.78          0.775          0.785              0.736              0.745 FALSE      incons… NA        
#> # ℹ 1 more variable: last_digits_off <dbl>
```
