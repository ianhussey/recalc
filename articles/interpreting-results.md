# Interpreting recalc results

``` r

library(recalc)
```

## What a row says

Every check returns one row per reported value:

``` r

res <- recalc_independent_t(
  m1 = 10.30, m2 = 8.71, sd1 = 3.12, sd2 = 2.80, n1 = 50, n2 = 48,
  m_digits = 2, sd_digits = 2,
  d = 0.53, d_ci_lower = 0.20, d_ci_upper = 0.90, d_digits = 2
)
res
#> # A tibble: 5 × 7
#> # recalc:   1 of 4 reported values consistent, 3 inconsistent; 1 row with no reported value
#>   check                          reported reported_lower reported_upper recalculated_lower recalculated_upper consistent
#>   <chr>                             <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>     
#> 1 t-test: p                         NA            NA             NA                0.00871            0.00994 NA        
#> 2 t-test: d                          0.53          0.525          0.535            0.527              0.541   TRUE      
#> 3 t-test: d CI lower                 0.2           0.195          0.205            0.119              0.145   FALSE     
#> 4 t-test: d CI upper                 0.9           0.895          0.905            0.923              0.949   FALSE     
#> 5 t-test: d CI (both bounds fro…    NA             0.2            0.9             NA                 NA       FALSE
```

- `reported_lower` and `reported_upper` are the values the reported
  number could have been rounded from: a *d* of 0.53 reported to 2
  decimals came from somewhere in \[0.525, 0.535\].
- `recalculated_lower` and `recalculated_upper` are the range of values
  the inputs can produce, across their own rounding and across the
  analytic choices the paper did not state (Student’s or Welch’s *t*,
  which *d* formula, which CI method, and so on).
- `consistent` is `TRUE` when the two ranges overlap: some defensible
  combination of rounding and analysis reproduces the reported value. It
  is `NA` when nothing was reported to compare.

## What `consistent = FALSE` means, and does not mean

`FALSE` means no combination of the inputs’ rounding and the analytic
choices recalc considers reproduces the reported value. It is evidence
of an error somewhere in the chain from data to text. It is not evidence
of misconduct by itself. Common innocent causes are:

- **A typo or transcription error** in the reported value or in one of
  the inputs (a swapped digit, a value from the wrong row).
- **A different analysis from the one described**, such as covariates, a
  different sample after exclusions, or a paired test reported as
  independent.
- **Mislabelled statistics**: SEs reported as SDs (try
  `include_se_sd_confusion = TRUE`), unstandardised *b* in a beta column
  ([`diagnose_beta_label()`](https://ianhussey.github.io/recalc/reference/diagnose_beta_label.md)),
  adjusted R² reported as R²
  ([`diagnose_r2_label()`](https://ianhussey.github.io/recalc/reference/diagnose_r2_label.md)),
  one-tailed *p*
  ([`diagnose_p_tails()`](https://ianhussey.github.io/recalc/reference/diagnose_p_tails.md)).
- **Truncation instead of rounding**: try `rounding = "trunc"`.

The useful next step is usually to ask which single change would make
the row consistent, and whether the paper gives any reason to think it
happened.

## What `consistent = TRUE` means

`TRUE` means the reported value is possible, not that it is right. A
check is only as sensitive as its inputs are precise: values reported to
one decimal give wide ranges that almost any reported value falls
inside. Look at the width of the recalculated range before reading much
into a pass.

## Flexibility trades sensitivity for fewer false alarms

Each option that widens the multiverse (`direction = "both"`,
`include_se_sd_confusion = TRUE`, several `alternative` values,
`rounding = "up_or_down"`) makes a pass easier, and so makes a pass mean
less. Here a reported *p* = .0024 cannot come from a two-sided test of
these summary statistics, but allowing one-sided tests in either
direction stretches the recalculated range from .002 to nearly 1, and
the same *p* passes:

``` r

args <- list(m1 = 10.3, m2 = 8.7, sd1 = 3.1, sd2 = 2.8, n1 = 50, n2 = 48,
             m_digits = 1, sd_digits = 1, p = 0.0024, p_digits = 4)
do.call(recalc_independent_t_p, args)
#> # A tibble: 1 × 7
#> # recalc:   0 of 1 reported value consistent, 1 inconsistent
#>   check     reported reported_lower reported_upper recalculated_lower recalculated_upper consistent
#>   <chr>        <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>     
#> 1 t-test: p   0.0024        0.00235        0.00245            0.00463             0.0153 FALSE
do.call(recalc_independent_t_p,
        c(args, alternative = list(c("two.sided", "less", "greater"))))
#> # A tibble: 1 × 7
#> # recalc:   1 of 1 reported value consistent
#>   check     reported reported_lower reported_upper recalculated_lower recalculated_upper consistent
#>   <chr>        <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>     
#> 1 t-test: p   0.0024        0.00235        0.00245            0.00231              0.998 TRUE
```

Use the narrowest settings the paper supports. If it says it ran a
two-sided Welch test, pass `p_methods = "welch_t"` and
`alternative = "two.sided"`; widen only for a choice the paper leaves
open, and say so when you report the check.

## Reporting a recalc check

When you report a recalculation, give the inputs and their reported
precision, the options you used and why, the recalculated range, and the
version of recalc (`packageVersion("recalc")`).
[`summary()`](https://rdrr.io/r/base/summary.html) gives a compact list
of the inconsistent values to quote.
