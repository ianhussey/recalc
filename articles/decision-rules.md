# How recalc decides: the rules behind the verdicts

``` r

library(recalc)
```

This page sets out the rules that every check in recalc follows, so that
users can see what a verdict rests on and developers can keep new checks
in line. For help with reading a result, see [Interpreting recalc
results](https://ianhussey.github.io/recalc/articles/interpreting-results.md).

Two aims pull against each other. A correct result should not be
flagged, and an error should not pass. Where they conflict, recalc
protects the correct result, because a wrong flag can lead to an
unfounded accusation. It also says how much leniency a pass needed.

## The rules

### 1. Every reported value gets one verdict

| `verdict` | `consistent` | Meaning |
|----|----|----|
| consistent | `TRUE` | A standard choice, or one the user set, gives the value |
| niche choice only | `TRUE` | Only a second-tier choice gives the value |
| other software only | `TRUE` | Only choices that the named software does not offer give the value |
| inconsistent, fits if one-tailed | `FALSE` | Would fit if the test were one-tailed |
| inconsistent, fits if SE | `FALSE` | Would fit if the SDs were SEs |
| inconsistent | `FALSE` | Nothing considered gives the value |

### 2. Printed numbers are ranges

A mean printed as 5.1 could have been any number from 5.05 to 5.15.
recalc carries the range of every input through the calculation. A value
is consistent if its own range overlaps the range that one set of
choices gives. Ranges from different choices are not joined, so a value
in the gap between two methods is inconsistent.

The user states how many decimals each number was printed with. recalc
never counts them, because the number alone does not show it: 3.40
becomes 3.4 in R and Excel, and Excel can add false decimals. The
[README](https://ianhussey.github.io/recalc/index.md) has an example.

Numbers printed to significant digits follow the same rule. Each has its
own decimals, so 15.0 \[4.64, 48.5\] has 1, 2 and 1, and 1530 printed to
three significant digits has -1. Wherever an argument covers several
numbers, it takes one number of decimals for each of them.

### 3. Choices come in tiers

Papers rarely say which formula or program they used, so recalc tries
them all.

- **First tier (standard):** at least two of SPSS, SAS, Stata, R,
  jamovi, JASP and Prism report the quantity this way under the name a
  paper would use, or it is the default of one of them. Ordinary
  rounding is first tier.
- **Second tier (niche):** correct, but it does not meet that rule.
  Truncation, which cuts a number off instead of rounding it, is second
  tier. It is a form of rounding, but common reporting guidelines do not
  recommend it.
- **Readings of an input as something else:** SDs as SEs, or a
  two-tailed test as one-tailed. These never make a value consistent.
  See rule 7.

[`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md)
lists every choice of method, its tier and which software makes it.

### 4. What the user sets is first tier, pass or fail

An argument left at its default lets recalc use lower tiers. An argument
the user sets is taken as a fact about the paper:

- If the value fits with that choice, the verdict is “consistent”, even
  if the choice would be niche by default.
- If it does not fit, recalc does not fall back on another choice for
  that argument.

This holds for each argument separately. With `rounding = "trunc"` set
and the formula for *d* left open, truncation is first tier and an
unusual formula for *d* is still niche. If several choices are set, for
example two formulas, each of them is first tier.

`software` works differently, because it names a program and not a
choice. A choice that the program is known to make is first tier. If
only choices that it does not offer fit, the verdict is “other software
only”.

One argument is an exception: `df_t` in
[`recalc_mediation_p()`](https://ianhussey.github.io/recalc/reference/recalc_mediation_p.md)
adds a *t* distribution to the usual *z*, and does not replace it.

### 5. The weakest choice decides, and niche choices can be combined

A result often needs several choices at once: a test, a formula, a
correction and a form of rounding. It has the tier of the least common
one. Two or more niche choices together are still “niche choice only”.
There is no lower tier for combinations.

### 6. The simplest explanation wins

recalc reports the highest tier that fits. It tries truncation only for
a value that ordinary rounding leaves inconsistent, with one form of
rounding for all the numbers in that check. `matched_by` names the
choices that were needed, including truncation or the opposite sign.

Truncation has a price. A *p* that is .001 too low often looks exactly
like one that was cut off: a true .0327 is printed as .033 when rounded
and as .032 when cut off. No check can tell a slip from truncation
there, so such a value gets “niche choice only” and not “inconsistent”.
A *p* that is .001 too high is caught almost as often as without
truncation.

### 7. Some readings are mentioned, but never clear a value

If nothing else fits, recalc says whether the value would fit if the
test were one-tailed or if the SDs were SEs. The value stays
inconsistent, because in both cases something was reported wrongly or
left out. The wording is always conditional. recalc cannot detect that
SEs were reported as SDs, only that the value would fit if they had
been.

### 8. Harmless differences in reporting are not errors

- **Sign.** A *t* or *d* that fits with the opposite sign is consistent,
  because papers often leave out which mean was subtracted. `matched_by`
  says so. Setting `direction` allows one order only.
- **Values calculated from a printed *t*.** A *p* or *d* that is exactly
  what the reported, rounded *t* gives is consistent.

### 9. Values must also fit together

Each of *p*, *t* and *d* can be possible while no single set of means
and SDs gives all of them.
[`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md)
checks this in a row of its own. The two limits of a confidence interval
must also come from the same method.

### 10. Say how far off, not only that it is off

For an inconsistent value, `last_digits_off` counts how many steps in
its last printed digit separate it from the nearest value that fits. A
*p* of .032 that would have to be .033 is off by 1. A small number may
be no more than rounding by hand, but it does not make the value
consistent.

## Examples

By default this Glass’s delta passes only as a niche choice, because
papers rarely call it Cohen’s *d*. If the paper says that it reports
Glass’s delta, set the formula, and the same value is first tier:

``` r

args <- list(
  m1 = 10.3, m2 = 8.7, sd1 = 4.1, sd2 = 2.8, n1 = 50, n2 = 48,
  m_digits = 1, sd_digits = 1, d = 0.57, d_digits = 2
)
show <- function(x) as.data.frame(x)[1, c("check", "consistent", "verdict", "matched_by")]
show(do.call(recalc_independent_t_d, args))
#>       check consistent           verdict
#> 1 t-test: d       TRUE niche choice only
#>                                                                                                                                                                                           matched_by
#> 1 Glass's delta, SD of group 2 [SPSS, Stata, R]; Glass's delta, SD of group 2, Hedges' correction (exact) [Stata, R]; Glass's delta, SD of group 2, Hedges' correction (approximate) [R]; and 1 more
show(do.call(recalc_independent_t_d, c(args, d_formulas = "glass_sd2")))
#>       check consistent    verdict
#> 1 t-test: d       TRUE consistent
#>                                                                                                                                                                               matched_by
#> 1 Glass's delta, SD of group 2 [SPSS, Stata, R]; Glass's delta, SD of group 2, Hedges' correction (exact) [Stata, R]; Glass's delta, SD of group 2, Hedges' correction (approximate) [R]
show(do.call(recalc_independent_t_d, c(args, d_formulas = "pooled_df")))
#>       check consistent      verdict matched_by
#> 1 t-test: d      FALSE inconsistent       <NA>
```

Truncation works in the same way. A regression coefficient of 1.00 with
an SE of 0.32 has a *t* between 3.06 and 3.19. A *t* of 3.05 fits only
if the numbers were cut off:

``` r

coefficient <- list(b = 1, se = 0.32, t = 3.05, b_digits = 2, se_digits = 2, t_digits = 2)
show(do.call(recalc_t_from_b_se, coefficient))
#>            check consistent           verdict             matched_by
#> 1 A1: t = b / SE       TRUE niche choice only truncated, not rounded
show(do.call(recalc_t_from_b_se, c(coefficient, rounding = "trunc")))
#>            check consistent    verdict matched_by
#> 1 A1: t = b / SE       TRUE consistent       <NA>
show(do.call(recalc_t_from_b_se, c(coefficient, rounding = "up_or_down")))
#>            check consistent      verdict matched_by
#> 1 A1: t = b / SE      FALSE inconsistent       <NA>
```

## For developers

- Tiers of methods are in one table, in `R/tiers.R`. A new choice needs
  a source for each entry about software: documentation, source code or
  saved output.
- A new check uses `rounding = NULL` as its default and starts with
  `.or_truncated()`, so that rules 4 to 6 hold.
- A change to a rule on this page needs a change to the page in the same
  pull request, and a test.
- Measure both sides of any change that adds leniency: how many correct
  results it clears, and how many planted errors it lets through.
