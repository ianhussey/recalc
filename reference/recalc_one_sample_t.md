# Recalculate a one-sample t-test from the mean, SD and n

Recalculates *t*, *p* and Cohen's *d* of a test of one mean against a
fixed value, such as the midpoint of a scale, chance performance or a
published norm.

## Usage

``` r
recalc_one_sample_t(
  m,
  sd,
  n,
  mu,
  m_digits = NULL,
  sd_digits = NULL,
  t = NULL,
  t_digits = NULL,
  p = NULL,
  p_digits = NULL,
  p_op = "eq",
  d = NULL,
  d_digits = NULL,
  mu_digits = Inf,
  hedges_correction = NULL,
  alternative = "two.sided",
  direction = NULL,
  rounding = NULL
)
```

## Arguments

- m, sd:

  Mean and SD of the scores. If the paper gives the difference from the
  test value instead of the mean, give it as `m`, with `mu = 0`.

- n:

  Number of people. Exact.

- mu:

  The value the mean was tested against.

- m_digits, sd_digits:

  Decimal places of `m` and `sd`.

- t, p, d:

  Reported *t*, *p* and Cohen's *d* (or Hedges' *g*). At least one is
  needed.

- t_digits, p_digits, d_digits:

  Decimal places of each. Required for each value given, except a *p*
  reported as an inequality.

- p_op:

  How *p* was reported: `"eq"`, `"lt"`, `"le"`, `"gt"` or `"ge"`.

- mu_digits:

  Decimal places of `mu`. `Inf` (default) means that it is exact.

- hedges_correction:

  Which small-sample corrections of *d* to try: any of `"none"`,
  `"approx"` and `"exact"`. `NULL` (default) tries all.

- alternative:

  `"two.sided"` or `"one.sided"`.

- direction:

  `NULL` (default) accepts a *t* or *d* with either sign. `"m_minus_mu"`
  or `"mu_minus_m"` allows that order only.

- rounding:

  See
  [recalc_rounding](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

A tibble with the standard columns (see
[recalc](https://ianhussey.github.io/recalc/reference/recalc-package.md)):
a row for each of `t`, `p` and `d` that was given, and one for all of
them together.

## Details

\$\$t = \frac{M - \mu}{SD / \sqrt{n}}, \quad d = \frac{M - \mu}{SD}\$\$

**Relation to the paired *t*-test.** A paired *t*-test is a one-sample
test of the change scores, so *t* and *p* are calculated by
[`recalc_paired_t()`](https://ianhussey.github.io/recalc/reference/recalc_paired_t.md),
with `sd` as the SD of the change. No correlation is involved, so
nothing about the data has to be assumed.

**Cohen's *d*.** The formula is the same as for d_z in a paired design,
and \\d = t / \sqrt{n}\\. The meaning is not the same. Here the SD is
that of the scores themselves, so *d* is in the units of differences
between people, as d_av is, and can be compared with it. d_z is in units
of the SD of the change, which also depends on the correlation between
the two measurements. The *d* checked here has the sample SD as its
denominator. A *d* divided by the SD of the population, for example 15
for an IQ, can be inconsistent without being wrong.

The confidence interval of *d* is not checked yet. There are many ways
to calculate it, so an interval that one method does not give is not
necessarily wrong.

**The test value.** `mu` is taken as exact, because a test uses the
number that was typed in. This holds for a scale midpoint. If the paper
prints a rounded norm and the test may have used more decimals, give
`mu_digits`.

If two or more of *t*, *p* and *d* are reported and each is consistent,
another row asks whether one set of unrounded values gives them all.

For the confidence interval of the mean, or of its difference from `mu`,
see
[`recalc_estimate_ci_p()`](https://ianhussey.github.io/recalc/reference/recalc_estimate_ci_p.md)
with `df = n - 1`.

## See also

Other t-tests and ANOVA:
[`recalc_estimate_ci_p()`](https://ianhussey.github.io/recalc/reference/recalc_estimate_ci_p.md),
[`recalc_oneway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_oneway_anova.md),
[`recalc_paired_d()`](https://ianhussey.github.io/recalc/reference/recalc_paired_d.md),
[`recalc_paired_t()`](https://ianhussey.github.io/recalc/reference/recalc_paired_t.md),
[`recalc_twoway_anova()`](https://ianhussey.github.io/recalc/reference/recalc_twoway_anova.md)

## Examples

``` r
# ratings on a 1 to 7 scale, tested against the midpoint
recalc_one_sample_t(
  m = 4.52, sd = 1.31, n = 48, mu = 4, m_digits = 2, sd_digits = 2,
  t = 2.75, t_digits = 2, p = 0.008, p_digits = 3, d = 0.40, d_digits = 2
)
#> # A tibble: 4 × 11
#> # recalc:   4 of 4 reported values consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 one-sample t-test: t    2.75          2.74           2.76              2.71   
#> 2 one-sample t-test: p    0.008         0.0075         0.0085            0.00765
#> 3 one-sample t-test: d    0.4           0.395          0.405             0.385  
#> 4 one-sample t-test: …   NA            NA             NA                NA      
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
```
