# Test for insufficient variance among subgroup SDs (Bartlett, lower tail)

**\[experimental\]**

## Usage

``` r
recalc_sd_concentration(
  n,
  sd,
  n_digits = Inf,
  sd_digits = NULL,
  rounding = "either",
  ...
)
```

## Arguments

- n:

  Integer vector.

- sd:

  Numeric vector (same length as `n`, at least 2 entries).

- n_digits, sd_digits:

  Integer. Number of decimal places each value was reported to.
  `sd_digits` has no default: the caller must specify the precision of
  every value they supply. Sample sizes are exact counts, so `n_digits`
  defaults to `Inf` (a zero-width interval). `n_digits = 0` treats each
  n as rounded to the nearest integer (+/-0.5), which needlessly widens
  the interval and doubles the number of rounding corners per n.

- rounding:

  See
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md)
  for the accepted values.

- ...:

  Deprecated argument names (the 0.6 names, e.g. `subgroup_ns`,
  `reported_means`, `mean_digits`), accepted with a warning.

## Value

One-row tibble. `recalculated_lower` / `recalculated_upper` bracket the
lower-tail p-value over the rounding box. Small values (e.g. \< 0.05)
are the forensic flag - subject to the caveats in "Limitations".

## Details

**Status: exploratory.** This function is offered as a candidate
forensic signal, not as a calibrated hypothesis test. The chi^2(k-1)
approximation underlying Bartlett's K^2 is documented for the upper
tail; lower-tail calibration in the regimes psychology papers actually
use (k = 2-5, n_g = 20-100, mild non-normality) has not been validated.
Use the output as a flag for closer inspection of a table, not as
evidence on its own. See "Limitations" below.

Bartlett's homogeneity-of-variance test, interpreted as a forensic
check: \$\$K^2 = \big(\ln(s^2\_\text{pooled}) \sum_g (n_g - 1) - \sum_g
(n_g - 1) \ln(s_g^2)\big) \\/\\ C\$\$ \$\$C = 1 + \frac{1}{3(k -
1)}\left(\sum_g \frac{1}{n_g - 1} - \frac{1}{\sum_g (n_g -
1)}\right)\$\$ Under a common-population null, \\K^2 \sim
\chi^2\_{k-1}\\ approximately. Subgroup SDs that cluster *more tightly*
than sampling theory predicts produce a small \\K^2\\ and therefore a
small *lower-tail* p-value. This is TIVA's logic (Test of Insufficient
Variance) applied at the descriptive-statistic level rather than the
test-statistic level.

Sample SD has its own sampling variability - `SE(s)` is of order
\\\sigma / \sqrt{2(n - 1)}\\ for normal data - and a paper whose
subgroup SDs do not exhibit that variability is a candidate for
interpolated or copy-pasted values.

## Limitations

- **Calibration not validated.** Bartlett's chi^2(k - 1) approximation
  was derived for upper-tail variance-heterogeneity testing. Its
  accuracy in the *lower* tail at small `n_g`, modest `k`, or under
  non-normality has not been established. The nominal `p < 0.05`
  threshold may not correspond to a 5\\

- **Power against fabrication is unknown.** There is no published
  evidence that fabricated or interpolated SDs produce the specific
  pattern this test is sensitive to. Treat small p as a flag, not as a
  verdict.

- **Substantive heteroscedasticity is rare in honest data.** A small
  lower-tail p can arise from genuinely homoscedastic sampling
  (stratified designs, capped scales, treatment that homogenizes a
  dependent variable). The signal is "this looks unusual", not "this is
  fabricated".

- **Not yet wired into audit wrappers.** Intentionally excluded from any
  `audit_*()` dispatcher until the points above are resolved by
  simulation.

## See also

Other subgroups:
[`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md),
[`recalc_total_from_subgroups()`](https://ianhussey.github.io/recalc/reference/recalc_total_from_subgroups.md)

## Examples

``` r
recalc_sd_concentration(n  = c(40, 40, 40, 40),
                        sd = c(2.40, 2.40, 2.40, 2.40),
                        n_digits = Inf, sd_digits = 2)
#> # A tibble: 1 × 7
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 E3: Bartlett K^2 lo…       NA             NA             NA                  0
#> # ℹ 2 more variables: recalculated_upper <dbl>, consistent <lgl>
```
