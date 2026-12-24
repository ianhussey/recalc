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

Rules 1 to 10 are about one reported value or one test. Rules 11 to 14
are about several results from the same article or table.

## Rules for each reported value

### 1. Every reported value gets one verdict

| `verdict` | `consistent` | Meaning |
|----|----|----|
| consistent | `TRUE` | A standard choice, or one the user set, gives the value |
| consistent but niche choices | `TRUE` | Only a second-tier choice gives the value |
| other software only | `TRUE` | Only choices that the named software does not offer give the value |
| inconsistent, fits if one-tailed | `FALSE` | Would fit if the test were one-tailed |
| inconsistent, fits if SE | `FALSE` | Would fit if the SDs were SEs |
| inconsistent | `FALSE` | Nothing considered gives the value |
| not judged | `NA` | The value does not fit, but the paper leaves open a method that recalc cannot check |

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
  recommend it. A number needed to treat is an exception: guidelines
  advise rounding it up, so that is first tier.
- **Readings of an input as something else:** SDs as SEs, or a
  two-tailed test as one-tailed. These never make a value consistent.
  See rule 7.

The seven programs above do not all pool studies. For a meta-analysis, a
choice is first tier if it is the default of one of the programs in
[`recalc_meta_software()`](https://ianhussey.github.io/recalc/reference/recalc_meta_software.md).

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
only”. For a meta-analysis, `software` can also name a group of
programs: `"R"` keeps both metafor and meta open.

The correlation between two measurements works like this too. By default
[`recalc_paired_t()`](https://ianhussey.github.io/recalc/reference/recalc_paired_t.md)
allows any correlation from -1 to 1, because a narrower range would flag
correct results. If the user gives the reported correlation (`r`) or a
range (`r_range`), a value that fits inside it is “consistent”, and one
that needs another correlation is inconsistent.

### 5. The weakest choice decides, and niche choices can be combined

A result often needs several choices at once: a test, a formula, a
correction and a form of rounding. It has the tier of the least common
one. Two or more niche choices together are still “consistent but niche
choices”. There is no lower tier for combinations.

### 6. The simplest explanation wins

recalc reports the highest tier that fits. It tries truncation only for
a value that ordinary rounding leaves inconsistent. All the numbers in
one calculation, such as the means, the SDs and the *p* from them, then
share one form of rounding. Two values from the same check can still
need different forms: *p* only rounded, and *d* only truncated. Each
keeps its own verdict, and `matched_by` says that the other value fits
only if rounded. A meta-analysis is stricter: see rule 9. `matched_by`
names the choices that were needed, including truncation or the opposite
sign.

Truncation has a price. A *p* that is .001 too low often looks exactly
like one that was cut off: a true .0327 is printed as .033 when rounded
and as .032 when cut off. No check can tell a slip from truncation
there, so such a value gets “consistent but niche choices” and not
“inconsistent”. A *p* that is .001 too high is caught almost as often as
without truncation.

### 7. Some readings are mentioned, but never clear a value

If nothing else fits, recalc says whether the value would fit if the
test were one-tailed or if the SDs were SEs. The value stays
inconsistent, because in both cases something was reported wrongly or
left out. The wording is always conditional. recalc cannot detect that
SEs were reported as SDs, only that the value would fit if they had
been.

A ratio, such as an odds ratio, can have a confidence interval that
recalc cannot rebuild from the printed numbers (profile likelihood,
exact). If the estimate or *p* does not fit a Wald interval,
[`recalc_estimate_ci_p()`](https://ianhussey.github.io/recalc/reference/recalc_estimate_ci_p.md)
gives “not judged”, unless the user says that the interval is a Wald
interval. Three other checks also use “not judged” for a value that does
not fit but could come from a method the paper does not mention:
[`recalc_d_from_t()`](https://ianhussey.github.io/recalc/reference/recalc_d_from_t.md)
with unequal groups (Welch’s test),
[`recalc_v_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_v_from_chisq.md)
with a 2x2 table (Yates’ correction) and
[`recalc_p_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r.md)
with Spearman’s rho (an exact *p*).
[`recalc_meta_smd()`](https://ianhussey.github.io/recalc/reference/recalc_meta_smd.md)
also uses it, if no method that it tries gives the results but some
other estimate of the variance between studies would explain them all.

The checks from counts also say if an inconsistent value would fit
another number: another denominator
([`recalc_percentage()`](https://ianhussey.github.io/recalc/reference/recalc_percentage.md)),
or another result from the same table, such as the odds ratio in place
of the risk ratio
([`recalc_risks()`](https://ianhussey.github.io/recalc/reference/recalc_risks.md),
[`recalc_diagnostic_accuracy()`](https://ianhussey.github.io/recalc/reference/recalc_diagnostic_accuracy.md)).
These do not clear a value either.
[`recalc_kappa()`](https://ianhussey.github.io/recalc/reference/recalc_kappa.md)
and
[`recalc_risks()`](https://ianhussey.github.io/recalc/reference/recalc_risks.md)
give “not judged” if the result does not exist for the counts.

### 8. Harmless differences in reporting are not errors

- **Sign.** A *t* or *d* that fits with the opposite sign is consistent,
  because papers often leave out which mean was subtracted. `matched_by`
  says so. Setting `direction` allows one order only. A pooled effect
  must have the sign that its studies give, because both are in the same
  table or plot.
- **Values calculated from a printed *t* or *F*.** A *p*, *d* or
  eta-squared that is exactly what the reported, rounded statistic gives
  is consistent.
- **Values calculated from printed percentages.** The same holds for a
  risk ratio, risk difference or number needed to treat that follows
  from the percentages the user gives, or from percentages with the
  decimals in `percent_digits`. If the user gives only counts, recalc
  does not know how the percentages were printed, and such a value is a
  niche choice.

### 9. Values must also fit together

Each of *p*, *t* and *d* can be possible while no single set of means
and SDs gives all of them.
[`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md)
checks this in a row of its own. So do
[`recalc_one_sample_t()`](https://ianhussey.github.io/recalc/reference/recalc_one_sample_t.md),
for one mean and SD,
[`recalc_oneway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_oneway_anova.md),
for one *F*,
[`recalc_twoway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_twoway_anova.md),
for one type of sums of squares, and
[`recalc_paired_t()`](https://ianhussey.github.io/recalc/reference/recalc_paired_t.md),
for one correlation. The two limits of a confidence interval must also
come from the same method.
[`recalc_risks()`](https://ianhussey.github.io/recalc/reference/recalc_risks.md)
asks whether one table of counts gives all its values, if percentages
allow several.

**A meta-analysis has to come from one strategy.** It is one model
fitted to one set of studies, and all its results are printed by one
program.
[`recalc_meta_smd()`](https://ianhussey.github.io/recalc/reference/recalc_meta_smd.md)
therefore does not let each value choose its own method. One set of
choices (the estimator of the variance between studies, the CI, the
definition of I² and the prediction interval) must give every value, and
all values must be rounded or all truncated. If any strategy does, every
value has the verdict of the best of those strategies, and `matched_by`
in the last row names them. If each value is possible but no strategy
gives all, the last row is inconsistent and names the nearest miss.

### 10. Say how far off, not only that it is off

For an inconsistent value, `last_digits_off` counts how many steps in
its last printed digit separate it from the nearest value that fits. A
*p* of .032 that would have to be .033 is off by 1. A small number may
be no more than rounding by hand, but it does not make the value
consistent.

## Rules for several results from one source

A table is usually made in one go, by one person with one program. It is
less plausible that one row was rounded and the next truncated, or that
the formula for *d* changes halfway. If `source` names the column that
says which article or table each row is from,
[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md)
also compares the rows of each source. One call can hold many sources.
Without `source`, nothing is compared, because recalc does not guess
which rows belong together.

### 11. A source gets two separate answers

**Can its values be reproduced?** The `verdict` is that of the worst
value:

| `verdict` | Meaning |
|----|----|
| consistent | A standard choice, or one the user set, gives every value |
| consistent but niche choices | Every value can be reproduced, but at least one only with a niche choice, or with one that the named software does not offer |
| inconsistent | At least one value cannot be reproduced |

**Does one choice explain all rows?** This is the `uniformity`:

| `uniformity` | Meaning                                                     |
|--------------|-------------------------------------------------------------|
| uniform      | For each kind of choice, at least one choice fits every row |
| mixed        | For at least one kind of choice, none does                  |
| not compared | No kind of choice could be compared in two or more rows     |

The two are never merged into one score:

|  | uniform | mixed |
|----|----|----|
| **consistent** | Nothing to explain | An ordinary choice in each row, but not the same one |
| **consistent but niche choices** | For example, an unusual choice used throughout | For example, an unusual choice in some rows that the other rows rule out |
| **inconsistent** | Some values fail, and the rest share their choices | Some values fail, and the rest do not share their choices |

With the same verdict, mixed is weaker than uniform. “Consistent, mixed”
and “consistent but niche choices, uniform” are not ranked, and recalc
takes no position on them. The first asks why the authors switched, and
the second why they chose something unusual.

### 12. Mixed is a reason to look again, not an error

Uniformity never changes a verdict, of a value or of a source. One wrong
row is enough to make a source mixed, and lowering verdicts for it could
make correct rows look wrong. Authors can also have a reason to switch,
such as Welch’s test after a test of equal variances, or Fisher’s test
for small counts. [`summary()`](https://rdrr.io/r/base/summary.html)
therefore names the rows that differ and what they fit, but no cause.
One odd row points to that row. An even split looks more like two
programs or two analysts.

### 13. A source is mixed only if no choice fits all its rows

Each value keeps every choice that fits it, first or second tier, and
not only the one in its verdict. A source is uniform in a kind of choice
if at least one choice is in all of these sets. So a value that fits
several choices does not make a source mixed by itself.

| Kind of choice | Compared between | What counts as one choice |
|----|----|----|
| Rounding | values of one kind, such as *p* with *p* | All rounded, or all truncated |
| Sign of *t* or *d* | values of one kind | Group 1 minus group 2, group 2 minus group 1, or printed without a sign |
| Test | all values | Student’s or Welch’s *t*; one of the tests for a table of counts |
| Formula for *d* and its correction | all values of *d* | One formula with one correction |
| CI method | all intervals | One method, with one formula for the SE |
| Odds ratio | all odds ratios | One estimator |
| Sums of squares | main effects of two-way ANOVAs with unequal cells | One type (I with one order of the factors, II or III) |
| Cramér’s V | all values of V | With or without bias correction |
| Rounding of the NNT | all numbers needed to treat without decimals | Rounded up, or to the nearest number |
| Kind of kappa | all kappas | Unweighted, one kind of weights, or Fleiss’ kappa |
| Eta-squared | all values of eta-squared from two-way ANOVAs | One definition |

- **Different kinds of value may be rounded differently.** An author may
  cut off *d* by hand and copy *p* from software. If *p* fits only when
  rounded and *d* only when truncated, that is mentioned, but it does
  not make the source mixed.
- **A niche choice for all rows does not replace standard ones.** If
  each value fits a standard choice, but only a niche one fits them all,
  the source is mixed, and a note names the niche choice.
- **Risks calculated from rounded percentages** are not compared.
  Authors can calculate the risk ratio with a program and the number
  needed to treat by hand from the same table.
- **Tables larger than 2x2** have no Yates’ correction. A plain
  chi-squared there does not clash with Yates’ correction in the 2x2
  tables.
- **Inconsistent values are left out,** because they fit no choice. So
  are choices that the user set, which are not in question (rule 4). A
  *p* or *d* that was calculated from the printed *t* says nothing about
  the test, the formula or the sign.
- **Each kind of choice is compared separately.** A source can be
  uniform in each, although no single combination fits all rows.

### 14. Uniform is weak evidence

Most values fit several choices, so many sources are uniform because
nothing in them could show otherwise. With means and SDs printed to two
decimals, few correct values rule out truncation, and a single truncated
row is rarely noticed. A switched sign almost always is.
`recalc_sources(by_choice = TRUE)` gives `rows_informative`: how many
rows rule out at least one choice that fits another row.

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
#>       check consistent                      verdict
#> 1 t-test: d       TRUE consistent but niche choices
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
#>            check consistent                      verdict             matched_by
#> 1 A1: t = b / SE       TRUE consistent but niche choices truncated, not rounded
show(do.call(recalc_t_from_b_se, c(coefficient, rounding = "trunc")))
#>            check consistent    verdict matched_by
#> 1 A1: t = b / SE       TRUE consistent       <NA>
show(do.call(recalc_t_from_b_se, c(coefficient, rounding = "up_or_down")))
#>            check consistent      verdict matched_by
#> 1 A1: t = b / SE      FALSE inconsistent       <NA>
```

Three coefficients from one table (rules 11 to 13). The first two fit
only if they were rounded, and the third only if it was truncated:

``` r

coefficients <- data.frame(
  table = "Table 2",
  b = c(1.0213, 2.1342, 1), se = c(0.3207, 0.7126, 0.32),
  b_digits = c(4, 4, 2), se_digits = c(4, 4, 2),
  t = c(3.19, 3.00, 3.05), t_digits = 2
)
recalc_batch(coefficients, recalc_t_from_b_se, source = "table") |> summary()
#> recalc: 3 of 3 reported values consistent (1 only with a niche choice)
#> 
#> Consistent, with a qualification:
#>   A1: t = b / SE: reported 3.05, consistent but niche choices: truncated, not rounded
#> 
#> By source:
#>   Table 2: consistent but niche choices; choices mixed
#>     rounding (A1: t = b / SE): rounded fits 2 of 3 rows; row 3: truncated
#> 
#> Mixed means that no one choice fits all rows of a source. It is not an error: 
#> authors can have a reason to switch, and one wrong row is enough to cause it.
```

## For developers

- A program is listed in `R/meta_software.R` as offering a method only
  with a source. `complete` names the kinds of choice for which its list
  is known to be complete. Anything else that is missing counts as
  unknown, and unknown never counts against a value.
- Tiers of methods are in one table, in `R/tiers.R`. A new choice needs
  a source for each entry about software: documentation, source code or
  saved output.
- A new check uses `rounding = NULL` as its default and starts with
  `.or_truncated()`, so that rules 4 to 6 hold.
- A new choice of method that is compared within a source needs an entry
  in `.choice_kinds` in `R/sources.R`. If authors can follow it as one
  rule although the rows look different, as with signs left out, add
  that rule as a choice of its own.
- Correct sources that keep to one set of choices must never be called
  mixed. Check this with simulated tables after any change to rules 11
  to 13.
- A change to a rule on this page needs a change to the page in the same
  pull request, and a test.
- Measure both sides of any change that adds leniency: how many correct
  results it clears, and how many planted errors it lets through.
