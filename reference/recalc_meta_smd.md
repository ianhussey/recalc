# Recalculate a meta-analysis of standardised mean differences

**\[experimental\]**

## Usage

``` r
recalc_meta_smd(
  d,
  se = NULL,
  variance = NULL,
  d_ci_lower = NULL,
  d_ci_upper = NULL,
  estimate = NULL,
  ci = NULL,
  p = NULL,
  q = NULL,
  q_p = NULL,
  i2 = NULL,
  tau2 = NULL,
  tau = NULL,
  prediction = NULL,
  weights = NULL,
  d_digits = NULL,
  se_digits = NULL,
  variance_digits = NULL,
  d_ci_digits = NULL,
  estimate_digits = NULL,
  ci_digits = NULL,
  p_digits = NULL,
  q_digits = NULL,
  q_p_digits = NULL,
  i2_digits = NULL,
  tau2_digits = NULL,
  tau_digits = NULL,
  prediction_digits = NULL,
  weights_digits = NULL,
  p_op = "eq",
  q_p_op = "eq",
  conf_level = 0.95,
  d_conf_level = 0.95,
  tau2_methods = NULL,
  ci_methods = NULL,
  i2_methods = NULL,
  prediction_methods = NULL,
  software = NULL,
  rounding = NULL
)
```

## Arguments

- d:

  Effect size of each study (*d* or *g*), at least two.

- se, variance, d_ci_lower, d_ci_upper:

  The precision of each study, in one of three forms: its standard
  error, its sampling variance, or both limits of its CI. The limits are
  read as d +/- z x SE, as in a forest plot.

- estimate:

  Reported pooled effect.

- ci, prediction:

  `c(lower, upper)`. Reported CI and prediction interval of the pooled
  effect.

- p:

  Reported *p* of the pooled effect.

- q, q_p:

  Reported Cochran's Q, and the *p* of the test for heterogeneity.

- i2:

  Reported I-squared, in percent (0 to 100).

- tau2, tau:

  Reported variance between studies, or its square root.

- weights:

  Reported weight of each study, in percent. `NA` for one that is not
  given.

- d_digits, se_digits, variance_digits, d_ci_digits:

  Decimal places of the values of the studies: one number, or one per
  study.

- estimate_digits, ci_digits, prediction_digits, p_digits, q_digits,
  q_p_digits, i2_digits, tau2_digits, tau_digits, weights_digits:

  Decimal places of each reported result. Required for each value given,
  except a *p* reported as an inequality.

- p_op, q_p_op:

  How each *p* was reported: `"eq"`, `"lt"`, `"le"`, `"gt"` or `"ge"`.

- conf_level:

  Confidence level of the reported CI and prediction interval.

- d_conf_level:

  Confidence level of the CIs of the studies.

- tau2_methods, ci_methods, i2_methods, prediction_methods:

  Choices to allow; see Details. `NULL` (default) allows all of them.
  Choices that you set are first tier.

- software:

  The software that the article names; see
  [`recalc_meta_software()`](https://ianhussey.github.io/recalc/reference/recalc_meta_software.md).

- rounding:

  See
  [recalc_rounding](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

A tibble with the standard columns (see
[recalc](https://ianhussey.github.io/recalc/reference/recalc-package.md)),
one row per reported value, and a last row for one strategy that gives
all of them.
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md)
returns a list with `strategies`: one row per strategy, with the
software known to make it, its tier, the recalculated range of each
value, and whether each fits.

## Details

Pools the effect size of each study, and asks which method, and which
software, gives all the reported results together: the pooled effect,
its confidence interval and *p*, the heterogeneity statistics, the
prediction interval and the study weights.

**One strategy for everything.** A meta-analysis is one model fitted to
one set of studies. A strategy is one full set of choices: how the
variance between studies is estimated, how the CI is made, how I-squared
is defined and which distribution the prediction interval uses. A mix,
such as a pooled effect from DL with a CI from REML, does not count as
consistent. If each value is possible, but no strategy gives all of
them, the last row is inconsistent and names the nearest miss.

**The answer is often several strategies.** Different estimators can
give the same result, above all if the estimated variance is 0, and
different programs can use the same formulas. `matched_by` lists what
fits. It does not show which program was used.
`multiverse(x)$strategies` has the full table.

**Setting constraints.** Use what the article says. `software = "R"`
keeps the strategies of metafor and meta, and `software = "metafor"`
those of one package. `tau2_methods = "DL"` keeps DL in any program.
Constraints combine. See
[`recalc_meta_software()`](https://ianhussey.github.io/recalc/reference/recalc_meta_software.md)
for what is known about each program. A result that needs a strategy
that the software is known not to offer has the verdict "other software
only".

**Strategies considered.**

- `tau2_methods`: `"common"` (a common-effect model, often called
  fixed-effect), and random-effects models with the estimators `"DL"`
  (DerSimonian-Laird), `"REML"`, `"ML"`, `"PM"` (Paule-Mandel, the same
  as empirical Bayes), `"HE"` (Hedges), `"HS"` (Hunter-Schmidt) and
  `"SJ"` (Sidik-Jonkman).

- `ci_methods`: `"wald"` (normal distribution), `"hk"` (Hartung-Knapp,
  also called Knapp-Hartung or Sidik-Jonkman), `"hk_trunc"`
  (Hartung-Knapp, never with a smaller SE than Wald) and `"t"` (*t*
  distribution without that adjustment).

- `i2_methods`: `"q"` (from Cochran's Q) and `"tau2"` (from the
  estimated variance between studies).

- `prediction_methods`: `"normal"`, `"t_k1"` and `"t_k2"` (*t* with k -
  1 or k - 2 df), and `"t_k1_hk"` and `"t_k2_hk"` (the same with the
  Hartung-Knapp SE).

The common-effect model, DL and REML, with a Wald or Hartung-Knapp
interval, are first tier because they are the defaults of some program.
The other choices are "niche" unless you set them.

**Rounding.** Studies are usually printed to two decimals, although the
software used all of them. Every study is therefore allowed its rounding
range. Use `d_digits = Inf` and so on for values that were typed in as
printed. Within a strategy, each value is compared with its own range,
so two values can fit although no single set of unrounded studies gives
both. Ordinary rounding or truncation has to hold for the whole
meta-analysis.

**"Not judged".** If no strategy fits, but some other value of the
variance between studies would explain everything, an estimator that is
not tried here could be behind the result. That is "not judged", unless
you set `tau2_methods`.

**What it assumes.** One effect size per study, independent of the
others, and inverse-variance weights. Multilevel models, robust variance
estimation, Bayesian models, meta-regression and corrections for
publication bias will often come out as inconsistent, so do not use the
check for them. It pools the values as given, and does not ask whether
the effect size of a study is right; see
[`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md)
for that. It works for any effect size with a symmetric interval, such
as a mean difference.

## References

Viechtbauer, W. (2010). Conducting meta-analyses in R with the metafor
package. *Journal of Statistical Software, 36*(3), 1-48.
[doi:10.18637/jss.v036.i03](https://doi.org/10.18637/jss.v036.i03)

## See also

Other meta-analysis:
[`recalc_meta_software()`](https://ianhussey.github.io/recalc/reference/recalc_meta_software.md)

## Examples

``` r
res <- recalc_meta_smd(
  d = c(0.42, 0.15, 0.61, 0.08, 0.33),
  d_ci_lower = c(0.02, -0.21, 0.13, -0.24, -0.15),
  d_ci_upper = c(0.82, 0.51, 1.09, 0.40, 0.81),
  d_digits = 2, d_ci_digits = 2,
  estimate = 0.27, estimate_digits = 2, ci = c(0.09, 0.45), ci_digits = 2,
  i2 = 8, i2_digits = 0
)
res
#> # A tibble: 5 × 10
#> # recalc:   5 of 5 reported values consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 meta-analysis: pool…     0.27          0.265          0.275             0.257 
#> 2 meta-analysis: CI, …     0.09          0.085          0.095             0.0774
#> 3 meta-analysis: CI, …     0.45          0.445          0.455             0.432 
#> 4 meta-analysis: I-sq…     8             7.5            8.5               0     
#> 5 meta-analysis: ever…    NA            NA             NA                NA     
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
# which strategies give all the values?
strategies <- multiverse(res)$strategies
strategies[strategies$fits_all, c("tau2_method", "ci_method", "i2_method", "software")]
#> # A tibble: 10 × 4
#>    tau2_method ci_method i2_method software                                     
#>    <chr>       <chr>     <chr>     <chr>                                        
#>  1 common      wald      q         metafor, meta, Stata meta, Stata metan, RevM…
#>  2 DL          wald      q         metafor, meta, Stata meta, Stata metan, RevM…
#>  3 REML        wald      q         meta, Stata metan                            
#>  4 REML        wald      tau2      metafor, meta, Stata meta, Stata metan, RevM…
#>  5 ML          wald      q         meta                                         
#>  6 PM          wald      q         meta                                         
#>  7 PM          wald      tau2      metafor, meta, Stata meta                    
#>  8 HE          wald      q         meta                                         
#>  9 HE          wald      tau2      metafor, meta, Stata meta                    
#> 10 HS          wald      q         meta                                         
```
