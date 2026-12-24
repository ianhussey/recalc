# The analytic choices recalc considers, their tiers, and who makes them

A reported result can be reproduced by a choice that every statistics
package makes, or only by one that hardly any does. recalc always runs
all of them, and says in the `verdict` column which kind was needed.
This table lists the choices, the tier each is in, and which software is
known to make it.

## Usage

``` r
recalc_choices(quantity = NULL)
```

## Arguments

- quantity:

  Optional character vector: return only these quantities, for example
  `"Cohen's d"`.

## Value

A tibble with one row per choice: `quantity`, `argument` (of the check
that varies it), `choice`, `tier`, `description`, and one column per
program.

## Tiers

- standard:

  At least two of SPSS, SAS, Stata, R, jamovi, JASP and Prism report the
  quantity this way under the name a paper would use, or it is the
  default of one of them.

- niche:

  A correct calculation that does not meet that rule: for example, one
  offered only by a web calculator, or printed by the common packages
  under a different name (Glass's delta reported as Cohen's d).

- relabelled:

  An input read as a different quantity from the one reported: the SDs
  read as SEs. Tried when nothing else reproduces the value.

A result that needs several choices has the tier of the least common
one.

## Verdicts

The `verdict` column of every result is one of:

- consistent:

  A standard choice reproduces the reported value, or a choice made by
  the software you named in `software`.

- consistent but niche choices:

  Only a niche choice reproduces it.

- other software only:

  You named the software, and every choice that reproduces the value is
  one that this software is known not to offer.

- inconsistent, fits if SE:

  Nothing reproduces it from the SDs as reported. If the reported SDs
  were SEs, it would be consistent.

- inconsistent, fits if one-tailed:

  Nothing reproduces a *p* as two-sided. If the test were one-tailed, it
  would be consistent. Tried by the *t*-test checks before the SDs are
  read as SEs, and by
  [`recalc_p_from_t_df()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_t_df.md),
  [`recalc_p_from_z()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_z.md),
  [`recalc_p_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r.md)
  and
  [`recalc_estimate_ci_p()`](https://ianhussey.github.io/recalc/reference/recalc_estimate_ci_p.md).

- inconsistent:

  No choice considered reproduces it.

- not judged:

  The value does not fit, but could if the paper used a method it does
  not mention, such as a ratio with a CI that is not a Wald interval;
  see
  [`recalc_estimate_ci_p()`](https://ianhussey.github.io/recalc/reference/recalc_estimate_ci_p.md),
  [`recalc_d_from_t()`](https://ianhussey.github.io/recalc/reference/recalc_d_from_t.md),
  [`recalc_v_from_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_v_from_chisq.md)
  and
  [`recalc_p_from_r()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r.md).
  Also used for a risk ratio or kappa that does not exist for the
  counts.

`consistent` is `TRUE` for the first three, `NA` for "not judged" and
`FALSE` for the others. "Inconsistent, fits if SE" does not show that
SEs were reported as SDs. It says what would follow if they had been,
and a value that is wrong for another reason can fit too. The same holds
for "fits if one-tailed". `matched_by` names the choices that reproduce
the value, with the software known to make them.

## Software

Each software column is `"yes"`, `"no"`, `"unknown"`, or `"other name"`
where the program prints the value under another name (SPSS prints the
N - 1 chi-squared as "Linear-by-Linear Association"). An entry is filled
in only from the program's documentation or source code, or from output
recorded in the package's validation. Programs differ between versions,
and `"no"` means "not in the versions looked at". `"R"` covers base R
and the packages car, effectsize, effsize, epitools, exact2x2, irr,
lavaan, meta, metafor, MOTE, psych, TOSTER and vcd.
[`recalc_meta_software()`](https://ianhussey.github.io/recalc/reference/recalc_meta_software.md)
has single programs for meta-analysis. An `"unknown"` never counts
against a reported value.

## See also

Other helpers:
[`interval_from_digits()`](https://ianhussey.github.io/recalc/reference/interval_from_digits.md),
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md),
[`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md),
[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md),
[`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md),
[`recalc_sources()`](https://ianhussey.github.io/recalc/reference/recalc_sources.md),
[`recalc_summary`](https://ianhussey.github.io/recalc/reference/recalc_summary.md),
[`reported_interval()`](https://ianhussey.github.io/recalc/reference/reported_interval.md)

## Examples

``` r
recalc_choices("odds ratio CI")
#> # A tibble: 5 × 18
#>   quantity      argument choice tier  description SPSS  SAS   Stata R     jamovi
#>   <chr>         <chr>    <chr>  <chr> <chr>       <chr> <chr> <chr> <chr> <chr> 
#> 1 odds ratio CI or_ci_m… wald_… stan… Wald (Wool… unkn… yes   yes   yes   yes   
#> 2 odds ratio CI or_ci_m… cornf… stan… exact cond… unkn… yes   yes   yes   no    
#> 3 odds ratio CI or_ci_m… profi… stan… profile-li… unkn… yes   unkn… yes   unkno…
#> 4 odds ratio CI or_ci_m… bapti… stan… Baptista-P… unkn… no    no    yes   no    
#> 5 odds ratio CI or_ci_m… midp_… niche mid-p exac… unkn… yes   no    yes   no    
#> # ℹ 8 more variables: JASP <chr>, Prism <chr>, NCSS <chr>, MedCalc <chr>,
#> #   Python <chr>, MATLAB <chr>, OpenEpi <chr>, `web calculator` <chr>
```
