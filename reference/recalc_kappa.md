# Recalculate Cohen's kappa from a table of two raters

Recalculate Cohen's kappa from a table of two raters

## Usage

``` r
recalc_kappa(
  counts,
  kappa = NULL,
  kappa_digits = NULL,
  weights = NULL,
  software = NULL,
  rounding = NULL
)
```

## Arguments

- counts:

  Square table of counts, with a row for each category of rater 1 and a
  column for each category of rater 2, in the same order. A matrix, or a
  vector that lists the table row by row.

- kappa:

  Reported kappa (optional).

- kappa_digits:

  Decimal places of `kappa`. Required if it is given.

- weights:

  Kinds of kappa to try: `"unweighted"`, `"linear"`, `"quadratic"`,
  `"fleiss"`, or `NULL` (default) for all of them.

- software:

  Optional: the software the paper used; see
  [`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md).

- rounding:

  See
  [recalc_rounding](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

One-row tibble with the standard columns (see
[recalc](https://ianhussey.github.io/recalc/reference/recalc-package.md)).

## Details

\$\$\kappa = \frac{p_o - p_e}{1 - p_e}\$\$ with \\p_o\\ the observed
agreement and \\p_e\\ the agreement expected from how often each rater
uses each category.

**Weighted kappa** gives partial credit for categories that are close.
The credit falls with the distance (`"linear"`, Cicchetti-Allison
weights) or the squared distance (`"quadratic"`, Fleiss-Cohen weights).
The categories must be in order and are taken to be equally far apart.
Programs print this as weighted kappa, so for a value reported as kappa
it is a niche choice. If the paper says that kappa is weighted, set
`weights`. With two categories all weights give the same kappa.

**Fleiss' kappa** does not distinguish the two raters. It is a niche
choice too.

Kappa does not exist if both raters put everyone in the same one
category. The confidence interval and *p* are not checked.

## References

Cohen, J. (1960). A coefficient of agreement for nominal scales.
*Educational and Psychological Measurement, 20*(1), 37-46.
[doi:10.1177/001316446002000104](https://doi.org/10.1177/001316446002000104)

## See also

Other results from counts:
[`recalc_diagnostic_accuracy()`](https://ianhussey.github.io/recalc/reference/recalc_diagnostic_accuracy.md),
[`recalc_percentage()`](https://ianhussey.github.io/recalc/reference/recalc_percentage.md),
[`recalc_risks()`](https://ianhussey.github.io/recalc/reference/recalc_risks.md)

## Examples

``` r
ratings <- matrix(c(20, 5,
                    10, 15), nrow = 2, byrow = TRUE)
recalc_kappa(ratings, kappa = 0.40, kappa_digits = 2)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check         reported reported_lower reported_upper recalculated_lower
#>   <chr>            <dbl>          <dbl>          <dbl>              <dbl>
#> 1 Cohen's kappa      0.4          0.395          0.405              0.394
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
