# Check that an estimate, its confidence interval and its p-value agree

An estimate, its confidence interval and its *p* carry the same
information, so any two give the third. This works for a difference
between means, a regression coefficient, a risk difference, and for
odds, risk and hazard ratios, also when they are adjusted for
covariates. It needs no raw data and no group statistics.

## Usage

``` r
recalc_estimate_ci_p(
  estimate = NULL,
  ci,
  p = NULL,
  scale,
  df = NULL,
  estimate_digits = NULL,
  ci_digits = NULL,
  p_digits = NULL,
  p_op = "eq",
  conf_level = 0.95,
  null = NULL,
  ci_method = NULL,
  rounding = NULL
)
```

## Arguments

- estimate:

  Reported estimate (optional if `ci` and `p` are given).

- ci:

  `c(lower, upper)`. The reported confidence limits.

- p:

  Reported *p* (optional).

- scale:

  `"linear"` for differences and coefficients, `"log"` for odds, risk
  and hazard ratios (as printed, not as logarithms). Required.

- df:

  Degrees of freedom of the *t* distribution behind the interval: one
  number, or `c(lowest, highest)` if they are not known exactly. Use
  `Inf` for a normal distribution. Required with `scale = "linear"`;
  `Inf` by default with `"log"`.

- estimate_digits, ci_digits, p_digits:

  Decimal places of each. `ci_digits` is one number, or one for each
  limit. Required for each value given, except a *p* reported as an
  inequality.

- p_op:

  How *p* was reported: `"eq"`, `"lt"`, `"le"`, `"gt"` or `"ge"`.

- conf_level:

  Confidence level of the interval.

- null:

  Value under the null hypothesis: 0 for `"linear"` and 1 for `"log"` by
  default.

- ci_method:

  `NULL` (default) if the paper does not say how the interval was made,
  `"wald"` if it is a Wald (or, for a difference, a *t*) interval,
  `"other"` for any other kind.

- rounding:

  See
  [recalc_rounding](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

A tibble with the standard columns (see
[recalc](https://ianhussey.github.io/recalc/reference/recalc-package.md)),
one row per check.

## Details

With `scale = "linear"` the interval is estimate +/- critical value x
SE. With `scale = "log"` the same holds for the logarithms, as for a
Wald interval of a ratio. The checks are:

- **estimate inside its CI**;

- **estimate at the centre of its CI** (the geometric centre for
  ratios);

- **p from the estimate and its CI**, or from the CI alone without an
  estimate.

**Ratios.** Profile-likelihood and exact intervals of a ratio are not
symmetric on the log scale, and a likelihood-ratio *p* differs from a
Wald *p*. The difference is large in small samples. A centre or *p* that
does not fit is therefore "not judged" for a ratio, with
`consistent = NA`, unless `ci_method = "wald"` says that the paper used
Wald intervals. An estimate outside its interval is inconsistent with
any of these methods.

**Not for bootstrapped intervals**, nor for *p*-values corrected for
multiple comparisons beside uncorrected intervals. For another kind of
interval, set `ci_method = "other"`; only the first check is then made.

## See also

Other t-tests and ANOVA:
[`recalc_one_sample_t()`](https://ianhussey.github.io/recalc/reference/recalc_one_sample_t.md),
[`recalc_oneway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_oneway_anova.md),
[`recalc_paired_d()`](https://ianhussey.github.io/recalc/reference/recalc_paired_d.md),
[`recalc_paired_t()`](https://ianhussey.github.io/recalc/reference/recalc_paired_t.md),
[`recalc_twoway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_twoway_anova.md)

## Examples

``` r
# a mean difference from 38 people
recalc_estimate_ci_p(
  estimate = 1.93, ci = c(0.41, 3.45), p = 0.014, scale = "linear", df = 37,
  estimate_digits = 2, ci_digits = 2, p_digits = 3
)
#> # A tibble: 3 × 11
#> # recalc:   3 of 3 reported values consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 estimate inside its…    1.93          1.92           1.94               0.405 
#> 2 estimate at the cen…    1.93          1.92           1.94               1.92  
#> 3 p from the estimate…    0.014         0.0135         0.0145             0.0139
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
# an adjusted odds ratio with a Wald interval
recalc_estimate_ci_p(
  estimate = 1.62, ci = c(1.10, 2.39), p = 0.015, scale = "log",
  estimate_digits = 2, ci_digits = 2, p_digits = 3, ci_method = "wald"
)
#> # A tibble: 3 × 11
#> # recalc:   3 of 3 reported values consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 estimate inside its…    1.62          1.62           1.62               1.10  
#> 2 estimate at the cen…    1.62          1.62           1.62               1.62  
#> 3 p from the estimate…    0.015         0.0145         0.0155             0.0136
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
```
