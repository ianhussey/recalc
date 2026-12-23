# Recalculate a paired t-test from the mean, SD and n at each time

A paired (dependent) *t*-test depends on the correlation between the two
measurements, which papers rarely report. This check recalculates *t*
and *p* for every correlation that is allowed, and shows the correlation
that the reported values imply.

## Usage

``` r
recalc_paired_t(
  m1 = NULL,
  m2 = NULL,
  sd1 = NULL,
  sd2 = NULL,
  n,
  m_digits = NULL,
  sd_digits = NULL,
  t = NULL,
  t_digits = NULL,
  p = NULL,
  p_digits = NULL,
  p_op = "eq",
  r = NULL,
  r_digits = NULL,
  r_range = NULL,
  m_diff = NULL,
  m_diff_digits = NULL,
  sd_diff = NULL,
  sd_diff_digits = NULL,
  alternative = "two.sided",
  direction = NULL,
  rounding = NULL
)
```

## Arguments

- m1, m2, sd1, sd2:

  Mean and SD at each time (or in each condition).

- n:

  Number of pairs. Exact.

- m_digits, sd_digits:

  Decimal places: one number, or one for each time.

- t, p:

  Reported *t* and *p* (optional).

- p_op:

  How *p* was reported: `"eq"`, `"lt"`, `"le"`, `"gt"` or `"ge"`.

- r:

  Reported correlation between the two measurements (optional).

- r_range:

  `c(lowest, highest)`: correlations to allow when `r` is not reported.
  `NULL` (default) allows -1 to 1.

- m_diff, sd_diff:

  Reported mean and SD of the change scores (optional).

- m_diff_digits, sd_diff_digits, t_digits, p_digits, r_digits:

  Decimal places of each. Required for each value given, except a *p*
  reported as an inequality.

- alternative:

  `"two.sided"` or `"one.sided"`.

- direction:

  `NULL` (default) accepts a *t* or `m_diff` with either sign.
  `"m1_minus_m2"` or `"m2_minus_m1"` allows that order only.

- rounding:

  See
  [recalc_rounding](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

A tibble with the standard columns (see
[recalc](https://ianhussey.github.io/recalc/reference/recalc-package.md)):
a row for each of `m_diff`, `sd_diff`, `t` and `p` that was given, one
for all of them together, and one for the implied correlation.

## Details

\$\$t = \frac{M_1 - M_2}{SD\_{diff} / \sqrt{n}}, \quad SD\_{diff}^2 =
SD_1^2 + SD_2^2 - 2 r\\ SD_1 SD_2\$\$

**Which correlations are allowed.**

- By default, any from -1 to 1. Then "inconsistent" means that no
  correlation gives the reported value. This flags no correct result,
  but it also misses many errors.

- With `r`, only the reported correlation, within its rounding.

- With `r_range`, only the correlations in that range. A value that
  needs one outside it is inconsistent, so a narrow range flags correct
  results whose correlation happens to be unusual. Published pre-post
  correlations vary widely: the middle half of 811 in one review was .40
  to .81 (Balk et al., 2012).

**The implied correlation** has a row of its own: the range of
correlations that gives all the reported values together, limited to -1
to 1 where some value in that range fits. A value near 0 is also what an
independent-samples test would give, and a negative one is unusual for a
repeated measure. Neither is an error by itself, so this row has no
verdict unless you gave `r` or `r_range`.

If two or more of *t*, *p* and `sd_diff` are reported and each is
consistent, another row asks whether one correlation gives them all.

If the paper reports the mean and SD of the change, give them as
`m_diff` and `sd_diff`. They are enough without the values at each time,
and no correlation is then needed.

The means, SDs and the test must be from the same `n` people. For the
confidence interval of the mean change, see
[`recalc_estimate_ci_p()`](https://ianhussey.github.io/recalc/reference/recalc_estimate_ci_p.md).

The app and code within by Lisa DeBruine (2021) answered the same
question by trying correlations from -.99 to .99. This check solves the
equation and adds the rounding of every input.

## References

Balk, E. M., Earley, A., Patel, K., Trikalinos, T. A., & Dahabreh, I. J.
(2012). *Empirical assessment of within-arm correlation imputation in
trials of continuous outcomes*. Agency for Healthcare Research and
Quality.

DeBruine, L. (2021). *Within-subject t-test forensics*.
<https://github.com/debruine/within/>

## See also

Other t-tests and ANOVA:
[`recalc_estimate_ci_p()`](https://ianhussey.github.io/recalc/reference/recalc_estimate_ci_p.md),
[`recalc_one_sample_t()`](https://ianhussey.github.io/recalc/reference/recalc_one_sample_t.md),
[`recalc_oneway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_oneway_anova.md),
[`recalc_paired_d()`](https://ianhussey.github.io/recalc/reference/recalc_paired_d.md),
[`recalc_twoway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_twoway_anova.md)

## Examples

``` r
# any correlation
args <- list(
  m1 = 24.7, m2 = 21.9, sd1 = 6.1, sd2 = 6.8, n = 40, m_digits = 1, sd_digits = 1,
  t = 3.02, t_digits = 2, p = 0.004, p_digits = 3
)
do.call(recalc_paired_t, args)
#> # A tibble: 4 × 11
#> # recalc:   3 of 3 reported values consistent; 1 row with no reported value
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 paired t-test: t        3.02          3.02           3.02             1.31e+ 0
#> 2 paired t-test: p        0.004         0.0035         0.0045           7.34e-29
#> 3 paired t-test: t, p…   NA            NA             NA               NA       
#> 4 paired t-test: impl…   NA            NA             NA                5.53e- 1
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
# only correlations from .7 to .9
do.call(recalc_paired_t, c(args, list(r_range = c(0.7, 0.9))))
#> # A tibble: 3 × 11
#> # recalc:   0 of 2 reported values consistent, 2 inconsistent; 1 row with no
#> #   reported value
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 paired t-test: t        3.02          3.02           3.02          3.36       
#> 2 paired t-test: p        0.004         0.0035         0.0045        0.000000245
#> 3 paired t-test: impl…   NA            NA             NA             0.553      
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
# the correlation in the paper
do.call(recalc_paired_t, c(args, r = 0.59, r_digits = 2))
#> # A tibble: 4 × 11
#> # recalc:   4 of 4 reported values consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 paired t-test: t        3.02          3.02           3.02              2.87   
#> 2 paired t-test: p        0.004         0.0035         0.0045            0.00300
#> 3 paired t-test: t, p…   NA            NA             NA                NA      
#> 4 paired t-test: impl…    0.59          0.585          0.595             0.553  
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
```
