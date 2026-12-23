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
#> # A tibble: 5 × 11
#> # recalc:   2 of 4 reported values consistent (1 only with a niche choice), 2 inconsistent; 1 row with no reported
#> #   value
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 t-test: p      NA            NA             NA                0.00871            0.00994 NA         NA      NA        
#> 2 t-test: d       0.53          0.525          0.535            0.498              0.572   TRUE       consis… pooled SD…
#> 3 t-test: d …     0.2           0.195          0.205            0.0943             0.168   FALSE      incons… NA        
#> 4 t-test: d …     0.9           0.895          0.905            0.878              1.00    TRUE       consis… Glass's d…
#> 5 t-test: d …    NA             0.2            0.9             NA                 NA       FALSE      incons… NA        
#> # ℹ 2 more variables: last_digits_off <dbl>, significance <chr>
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

- `verdict` and `matched_by` say how the reported value can be
  reproduced; see the next section.

- `last_digits_off`, for an inconsistent value, is how many steps in its
  last printed digit it is from the nearest value that would fit. A 1
  may be no more than rounding by hand.

- `significance`, on rows that check a *p*, says whether the
  recalculated *p* is on the same side of .05 as the reported one:
  “same”, “reversed”, or “depends” when the choices or the rounding
  decide it. An inconsistent *p* that is also “reversed” changes the
  conclusion of the test.

## Which choices were needed: `verdict`

The more analytic choices a check allows, the fewer correct results it
flags, and the more wrong ones it lets through. recalc does not ask you
to settle that beforehand. It always tries every choice, and reports
which kind was needed:

| `verdict` | `consistent` | meaning |
|----|----|----|
| consistent | `TRUE` | a choice that common statistics packages make reproduces the value |
| consistent but niche choices | `TRUE` | only a choice that few or none of them make does |
| other software only | `TRUE` | you said which software was used, and it is known not to make any of the choices that do |
| inconsistent, fits if SE | `FALSE` | nothing does with the SDs as reported, but it would be consistent if they were SEs |
| inconsistent, fits if one-tailed | `FALSE` | nothing does with a two-sided test, but the *p* would be consistent if the test were one-tailed |
| inconsistent | `FALSE` | nothing considered does |

Numbers that were cut off instead of rounded are a niche choice: recalc
tries truncation for a value that is otherwise inconsistent, and
`matched_by` says so. A choice that you set yourself, such as
`rounding = "trunc"` or one formula for *d*, is taken as given: the
value then either fits it and is “consistent”, or it is inconsistent.
The [decision
rules](https://ianhussey.github.io/recalc/articles/decision-rules.md)
explain all of this.

Here the reported *p* can be reproduced, but only by the N − 1
chi-squared:

``` r

counts <- matrix(c(3, 9, 8, 4), nrow = 2, byrow = TRUE)
summary(recalc_chisq(counts, p = 0.045, p_digits = 3))
#> recalc: 1 of 1 reported value consistent (1 only with a niche choice)
#> 
#> Consistent, with a qualification:
#>   chi-squared: p: reported 0.045, consistent but niche choices: N - 1 (Mantel-Haenszel) chi-squared [SPSS, SAS, NCSS, MedCalc, OpenEpi, web calculator]
```

If the paper names its software, say so. The *p* of this table by
doubling the one-sided Fisher test is something OpenEpi prints and
jamovi does not:

``` r

counts <- matrix(c(12, 5, 6, 14), nrow = 2, byrow = TRUE)
summary(recalc_chisq(counts, p = 0.032, p_digits = 3, software = "jamovi"))
#> recalc: 1 of 1 reported value consistent (1 only with other software)
#> 
#> Consistent, with a qualification:
#>   chi-squared: p: reported 0.032, other software only: Fisher's exact (doubled one-sided p) [R, OpenEpi, web calculator]
summary(recalc_chisq(counts, p = 0.032, p_digits = 3, software = "OpenEpi"))
#> recalc: 1 of 1 reported value consistent
```

[`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md)
lists every choice, its tier, and what is known about each program.
Where a program is not known to make a choice or not to, the software is
not held against the reported value.

“Consistent but niche choices” and “other software only” are questions
to put to the authors, not findings of error: which test, formula or
program was used?

“Inconsistent, fits if SE” is a conditional statement, not a diagnosis.
It says that the value would be consistent if the reported SDs were SEs.
It does not say that they are: in simulations, about 1 in 7 inconsistent
results that had been copied from another analysis also fitted. Look for
other evidence, such as SDs that are too small for the scale.

The same goes for “inconsistent, fits if one-tailed”. Look for a
one-tailed test in the paper, and pass `alternative = "less"` or
`"greater"` if it reports one (`"one.sided"` in the checks of *p* from
*t*, *z* or *r*).

A *d* or *t* that fits only with the opposite sign is consistent. The
sign says which mean was subtracted from which, and papers often leave
it out. `matched_by` says when this was needed, so you can check that
the paper’s direction of effect agrees with its means.

The *t*-test row “p, t and d from one set of means and SDs” can be
inconsistent when every other row is consistent. Each value is then
possible for some unrounded means and SDs, but no single set gives all
of them.

## What `consistent = FALSE` means, and does not mean

`FALSE` means no combination of the inputs’ rounding and the correct
analytic choices recalc considers reproduces the reported value. It is
evidence of an error somewhere in the chain from data to text. It is not
evidence of misconduct by itself. Common innocent causes are:

- **A typo or transcription error** in the reported value or in one of
  the inputs (a swapped digit, a value from the wrong row).
- **A typo in what you entered.** Compare your inputs with the paper
  first.
- **A different analysis from the one described**, such as covariates,
  weights, a smaller sample after exclusions or missing data, multiple
  imputation, a paired test reported as independent, or a contrast that
  uses the error term of a larger ANOVA.
- **A *p* that is not the test’s own**: corrected for multiple tests
  (Bonferroni, Holm), or from a permutation test or bootstrap.
- **Mislabelled statistics**: SEs reported as SDs (the *t*-test checks
  say whether a value would then fit), unstandardised *b* in a beta
  column
  ([`diagnose_beta_label()`](https://ianhussey.github.io/recalc/reference/diagnose_beta_label.md)),
  adjusted R² reported as R²
  ([`diagnose_r2_label()`](https://ianhussey.github.io/recalc/reference/diagnose_r2_label.md)),
  one-tailed *p* (the *t*-test checks and the checks of *p* from *t*,
  *z* or *r* say whether it would then fit, and
  [`diagnose_p_tails()`](https://ianhussey.github.io/recalc/reference/diagnose_p_tails.md)
  shows both ranges).

One wrong value can make several checks inconsistent. If *b* is
mistyped, the checks of *t*, *p*, the CI and beta that use it can all
fail, so do not count them as separate errors.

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

Each option that widens the multiverse (`direction = "both"`, several
`alternative` values) makes a pass easier, and so makes a pass mean
less. Here a reported *p* = .0024 cannot come from a two-sided test of
these summary statistics, but allowing one-sided tests in either
direction stretches the recalculated range from .002 to nearly 1, and
the same *p* passes:

``` r

args <- list(m1 = 10.3, m2 = 8.7, sd1 = 3.1, sd2 = 2.8, n1 = 50, n2 = 48,
             m_digits = 1, sd_digits = 1, p = 0.0024, p_digits = 4)
do.call(recalc_independent_t_p, args)
#> # A tibble: 1 × 11
#> # recalc:   0 of 1 reported value consistent, 1 inconsistent (1 would be consistent if the test were one-tailed)
#>   check     reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict   matched_by
#>   <chr>        <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>     <chr>     
#> 1 t-test: p   0.0024        0.00235        0.00245            0.00463             0.0153 FALSE      inconsis… if the te…
#> # ℹ 2 more variables: last_digits_off <dbl>, significance <chr>
do.call(recalc_independent_t_p,
        c(args, alternative = list(c("two.sided", "less", "greater"))))
#> # A tibble: 1 × 11
#> # recalc:   1 of 1 reported value consistent
#>   check     reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict   matched_by
#>   <chr>        <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>     <chr>     
#> 1 t-test: p   0.0024        0.00235        0.00245            0.00231              0.998 TRUE       consiste… Welch's t…
#> # ℹ 2 more variables: last_digits_off <dbl>, significance <chr>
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
of the inconsistent and qualified values to quote.
