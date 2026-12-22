# Multiverse of 2x2 odds-ratio estimates, CIs and p-values

Calls
[`recalc_chisq`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md)
with the odds-ratio track switched on (`include_or = TRUE`). It is the
natural entry point when the reported statistic of interest is an odds
ratio (with or without a CI and p) from a 2x2 table; the chi-square p
multiverse is still computed, so the association p-value is checked
alongside.

## Usage

``` r
recalc_oddsratio(
  counts = NULL,
  n_rows = NULL,
  n_cols = NULL,
  prop1 = NULL,
  prop2 = NULL,
  n1 = NULL,
  n2 = NULL,
  prop_digits = NULL,
  p = NULL,
  p_digits = NULL,
  p_op = "eq",
  p_methods = NULL,
  fisher_simulate = FALSE,
  fisher_B = 1e+05,
  fisher_seed = NULL,
  odds_ratio = NULL,
  or_ci_lower = NULL,
  or_ci_upper = NULL,
  or_digits = NULL,
  or_estimators = NULL,
  or_ci_methods = NULL,
  or_orientation = c("both", "as_is"),
  conf_level = 0.95,
  or_cc = 0.5,
  or_cc_apply = c("on_zero", "always", "never"),
  software = NULL,
  chi2 = NULL,
  chi2_digits = NULL,
  or_ci_digits = NULL,
  rounding = NULL,
  quiet = FALSE
)
```

## Arguments

- counts:

  A contingency table of cell counts: a numeric matrix, or a numeric
  vector in row-major order together with `n_rows` and `n_cols`. Supply
  this *or* the proportion arguments, not both.

- n_rows, n_cols:

  Integer. Dimensions, required only when `counts` is supplied as a flat
  vector.

- prop1, prop2:

  Numeric in `[0, 1]`. Reported proportion in the first outcome level
  for group 1 and group 2 (the 2x2 reconstruction route).

- n1, n2:

  Integer. Group totals for the 2x2 reconstruction route.

- prop_digits:

  Integer. Number of decimal places `prop1`/`prop2` were reported to.
  Required for the proportion route. (For percentages reported to whole
  numbers, pass proportions to 2 dp with `prop_digits = 2`.) One number
  for both, or one for each.

- p:

  Numeric. Reported p-value to compare against (optional).

- p_digits:

  Integer. Number of decimal places the reported p uses. Required if `p`
  is non-NULL; otherwise defaults to 3 for the rounded-bound output.

- p_op:

  Character. How the reported p relates to the true value: one of `"eq"`
  (default), `"lt"`, `"le"`, `"gt"` or `"ge"`. For the inequalities, `p`
  is a threshold taken at face value and compared with the unrounded
  recalculated p: a recalculated .0503 is not consistent with "p \<
  .05".

- p_methods:

  Character vector. Subset of
  `c("pearson", "yates", "likelihood_ratio", "n1_chisq", "fisher", "fisher_central", "fisher_midp", "fisher_midp_sas", "wald_z", "wald_logor")`.
  NULL (default) uses all applicable methods.

- fisher_simulate:

  Logical. If TRUE, Fisher's exact p-values for tables larger than 2x2
  are obtained by Monte-Carlo simulation (`simulate.p.value = TRUE`).
  Default FALSE: the exact p is used, or a simulation where R cannot
  compute it.

- fisher_B:

  Integer. Number of replicates when `fisher_simulate` is TRUE. Default
  1e5.

- fisher_seed:

  Integer or `NULL`. Seed for the simulated Fisher p-values, so the
  result is the same on every run. The random-number state is restored
  afterwards. `NULL` (default) uses the current state, so simulated
  p-values vary between runs unless you call
  [`set.seed()`](https://rdrr.io/r/base/Random.html) first.

- odds_ratio:

  Numeric. Reported odds ratio to check against (optional).

- or_ci_lower, or_ci_upper:

  Numeric. Reported CI bounds for the odds ratio to check against
  (optional).

- or_digits:

  Integer. Decimal places the OR / its CI were reported to. Required if
  `odds_ratio` or a CI bound is supplied.

- or_estimators:

  Character vector. Subset of `c("uncond_mle", "cond_mle")`: the
  unconditional MLE \\(ad)/(bc)\\ and the conditional MLE
  (noncentral-hypergeometric, as from `fisher.test`). NULL (default)
  uses both.

- or_ci_methods:

  Character vector. Subset of
  `c("wald_logor", "cornfield_exact", "midp_exact", "profile_likelihood", "baptista_pike")`.
  NULL (default) uses all five. `baptista_pike` inverts Fisher's
  two-sided test, and is the CI GraphPad Prism recommends.
  `profile_likelihood` is the default CI from
  [`confint()`](https://rdrr.io/r/stats/confint.html) on a logistic
  `glm` and from SAS `PROC LOGISTIC CLODDS=PL`.

- or_orientation:

  One of `"both"` (default) or `"as_is"`. `"both"` also carries the
  reciprocal (1/OR) so a reported OR expressed against the other
  reference group is not flagged as non-reproducible.

- conf_level:

  Numeric. Confidence level of the odds-ratio CI. Default 0.95.

- or_cc:

  Numeric. Continuity-correction constant added to each cell (set to 1
  for the less-common +1 variant). Default 0.5.

- or_cc_apply:

  One of `"on_zero"` (default; correct only when a cell is 0),
  `"always"` (force correction), or `"never"`. Affects only the Wald
  estimate / CI / p; the conditional-MLE and exact (Cornfield / mid-p)
  CIs are computed on the raw integer table.

- software:

  Character. The program the paper says it used, one of `"SPSS"`,
  `"SAS"`, `"Stata"`, `"R"`, `"jamovi"`, `"JASP"`, `"Prism"`, `"NCSS"`,
  `"MedCalc"`, `"Python"`, `"MATLAB"`, `"OpenEpi"` or
  `"web calculator"`. It changes only the `verdict`: a value that this
  program is known not to produce, but others do, is marked
  `"other software only"`. Several can be given. `NULL` (default) means
  not stated. See
  [`recalc_choices`](https://ianhussey.github.io/recalc/reference/recalc_choices.md).

- chi2:

  Numeric. Reported chi-squared statistic (optional). It is compared
  with the statistics of the `"pearson"`, `"yates"`,
  `"likelihood_ratio"` and `"n1_chisq"` methods.

- chi2_digits:

  Integer. Number of decimal places `chi2` was reported to. Required if
  `chi2` is supplied.

- or_ci_digits:

  Integer. Decimal places of the CI, if they differ from `or_digits`.
  One number for both limits, or one for each: software that prints
  three significant figures gives, e.g., 4.64 and 48.5, so
  `or_ci_digits = c(2, 1)`.

- rounding:

  How the reported values were rounded; see
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).
  Only relevant on the proportion route.

- quiet:

  Logical. If `TRUE`, suppress the messages that say a 2x2-only method
  or the odds-ratio track was skipped for a larger table. Default
  `FALSE`.

## Value

The same tibble as
[`recalc_chisq`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md),
with the odds-ratio rows (`"odds ratio: OR"`, `"odds ratio: CI lower"`,
`"odds ratio: CI upper"`) first, plus
`"odds ratio: CI (both bounds from one combination)"` when both CI
bounds are reported. The attached
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md)
list also has `or_results` and `or_method_intervals`, and the odds-ratio
columns come first in its `reproduced`.

## See also

Other contingency tables:
[`recalc_chisq()`](https://ianhussey.github.io/recalc/reference/recalc_chisq.md)

## Examples

``` r
counts <- matrix(c(30, 20,
                   15, 35), nrow = 2, byrow = TRUE)
recalc_oddsratio(counts = counts, odds_ratio = 3.5, or_digits = 1)
#> # A tibble: 4 × 11
#> # recalc:   1 of 1 reported value consistent; 3 rows with no reported value
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 odds ratio: OR            3.5           3.45           3.55            0.286  
#> 2 odds ratio: CI lower     NA            NA             NA               0.115  
#> 3 odds ratio: CI upper     NA            NA             NA               0.644  
#> 4 chi-squared: p           NA            NA             NA               0.00153
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
```
