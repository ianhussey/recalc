# Recalculate Cohen's d of a paired t-test

"Cohen's *d*" for a paired design can be any of several effect sizes
that differ in the SD they divide by. This check tries each of them,
with and without Hedges' correction, and names the ones that give the
reported value.

## Usage

``` r
recalc_paired_d(
  d = NULL,
  n,
  t = NULL,
  m1 = NULL,
  m2 = NULL,
  sd1 = NULL,
  sd2 = NULL,
  m_diff = NULL,
  sd_diff = NULL,
  r = NULL,
  r_range = NULL,
  d_digits = NULL,
  t_digits = NULL,
  m_digits = NULL,
  sd_digits = NULL,
  m_diff_digits = NULL,
  sd_diff_digits = NULL,
  r_digits = NULL,
  d_formulas = NULL,
  hedges_correction = NULL,
  software = NULL,
  rounding = NULL
)
```

## Arguments

- d:

  Reported effect size (optional).

- n:

  Number of pairs, or of people in a one-sample test. Exact.

- t:

  Reported *t* (optional).

- m1, m2, sd1, sd2:

  Mean and SD at each time, or in each condition (optional).

- m_diff, sd_diff:

  Reported mean and SD of the change (optional).

- r, r_range:

  The reported correlation, or a range to allow; see
  [`recalc_paired_t()`](https://ianhussey.github.io/recalc/reference/recalc_paired_t.md).

- d_digits, t_digits, m_diff_digits, sd_diff_digits, r_digits:

  Decimal places of each. Required for each value given.

- m_digits, sd_digits:

  Decimal places: one number, or one for each value.

- d_formulas, hedges_correction:

  Choices to try. `NULL` (default) tries all. Set them if the paper says
  what it used. `hedges_correction`: `"none"`, `"approx"`, `"exact"` or
  `"exact_2n"` (with \\2(n - 1)\\ df).

- software:

  Optional: the software the paper used; see
  [`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md).

- rounding:

  See
  [recalc_rounding](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

One-row tibble with the standard columns (see
[recalc](https://ianhussey.github.io/recalc/reference/recalc-package.md)).
A *d* with the opposite sign is consistent, and `matched_by` says so.

## Details

|  |  |  |
|----|----|----|
| `d_formulas` | Divides the mean change by | Needs |
| `"dz"` | the SD of the change; also \\t / \sqrt{n}\\ | `t`, or the mean and SD of the change |
| `"dav"` | the root mean of the two variances | means and SDs |
| `"drm"` | the SD of the change, divided by \\\sqrt{2(1 - r)}\\ | means, SDs, and `t`, `sd_diff` or `r` |
| `"dav_sd"` | the mean of the two SDs | means and SDs |
| `"sd1"`, `"sd2"` | the SD at one time (Becker's *d*, or Glass's delta) | means and SDs |

Formulas that the inputs do not allow are left out, so **give the means
and SDs as well as `t` if the paper has them**. If only `t` and `n` are
given, *d* is compared with d_z alone, and a correct d_av is
inconsistent.

If the correlation between the measurements is needed and none of `t`,
`sd_diff`, `r` and `r_range` is given, any correlation from -1 to 1 is
allowed. Almost every *d* is then possible as a d_z.

**A wrong *d* often fits another formula.** In a simulation, a d_z that
was 20% too large was called inconsistent in about 30% of cases with all
formulas allowed, and in 90% with `d_formulas = "dz"`. Set `d_formulas`
if the paper says which one it used.

**Confidence intervals** of these effect sizes are not checked yet.
There are many ways to calculate them, and the checks for them are
planned for a later version.

**Other packages.** effectsize, MOTE, metafor and TOSTER calculate these
effect sizes from data or exact statistics, and effectcheck compares
them with reported ones in the text of an article, within a fixed
tolerance. This check uses the rounding of each printed number instead.

## References

Jané, M. B., Xiao, Q., Yeung, S. K., et al. (2024). *Guide to effect
sizes and confidence intervals*. <https://matthewbjane.quarto.pub/>

Lakens, D. (2013). Calculating and reporting effect sizes to facilitate
cumulative science: A practical primer for t-tests and ANOVAs.
*Frontiers in Psychology, 4*, 863.
[doi:10.3389/fpsyg.2013.00863](https://doi.org/10.3389/fpsyg.2013.00863)

## See also

Other t-tests and ANOVA:
[`recalc_estimate_ci_p()`](https://ianhussey.github.io/recalc/reference/recalc_estimate_ci_p.md),
[`recalc_one_sample_t()`](https://ianhussey.github.io/recalc/reference/recalc_one_sample_t.md),
[`recalc_oneway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_oneway_anova.md),
[`recalc_paired_t()`](https://ianhussey.github.io/recalc/reference/recalc_paired_t.md),
[`recalc_twoway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_twoway_anova.md)

## Examples

``` r
# d_z from t and n
recalc_paired_d(d = 0.48, d_digits = 2, n = 40, t = 3.02, t_digits = 2)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check            reported reported_lower reported_upper recalculated_lower
#>   <chr>               <dbl>          <dbl>          <dbl>              <dbl>
#> 1 paired t-test: d     0.48          0.475          0.485              0.467
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
# this d is a d_av
recalc_paired_d(
  d = 0.43, d_digits = 2, n = 40, t = 3.02, t_digits = 2,
  m1 = 24.7, m2 = 21.9, sd1 = 6.1, sd2 = 6.8, m_digits = 1, sd_digits = 1
)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check            reported reported_lower reported_upper recalculated_lower
#>   <chr>               <dbl>          <dbl>          <dbl>              <dbl>
#> 1 paired t-test: d     0.43          0.425          0.435              0.387
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
