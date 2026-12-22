# Recalculate Cronbach's alpha from a correlation matrix and SD vector

Identity: \\\alpha = \frac{p}{p-1}\left(1 - \sum_j s_j^2 / V\right)\\
where \\V = \sum_j s_j^2 + 2 \sum\_{j\<k} r\_{jk} s_j s_k\\ is the total
variance of the summed score implied by the reported item correlation
matrix `cor_mat` and SD vector `sd`. Rounding is propagated by
enumerating \\2^{p(p+1)/2}\\ corner combinations (\\p\\ item SDs plus
\\p(p-1)/2\\ unique correlations); cost grows quickly past about \\p =
6\\ items.

## Usage

``` r
recalc_alpha_from_cor_sd(
  cor_mat,
  sd,
  alpha = NULL,
  cor_mat_digits = NULL,
  sd_digits = NULL,
  alpha_digits = NULL,
  rounding = NULL
)
```

## Arguments

- cor_mat:

  Numeric. \\p \times p\\ item correlation matrix.

- sd:

  Numeric. Length-\\p\\ vector of item SDs.

- alpha:

  Numeric. Reported Cronbach's alpha (optional).

- cor_mat_digits, sd_digits, alpha_digits:

  Integer. Number of decimal places each value was reported to. No
  defaults: the caller must specify the precision of every value they
  supply. `alpha_digits` is required only when `alpha` is provided.
  `sd_digits` takes one number for all items, or one per item, and
  `cor_mat_digits` one number, or a matrix with one per correlation.

- rounding:

  See
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md)
  for the accepted values.

## Value

One-row tibble. A warning is given when the correlations cannot all
occur in one sample, which happens when a value is wrong, but also when
each correlation was computed from the cases available for that pair.

## Details

Mismatch with the reported alpha is a forensic signal: `cor_mat` and
`sd` were not computed from the same data, or `alpha` was computed from
a different covariance / scoring rule (e.g. with imputed items).

## Examples

``` r
R <- matrix(c(1.00, 0.50, 0.40,
              0.50, 1.00, 0.60,
              0.40, 0.60, 1.00), 3, 3)
recalc_alpha_from_cor_sd(cor_mat = R, sd = c(1.20, 1.10, 0.90),
                         alpha = 0.78,
                         cor_mat_digits = 2, sd_digits = 2,
                         alpha_digits = 2)
#> # A tibble: 1 × 10
#> # recalc:   0 of 1 reported value consistent, 1 inconsistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 D1: alpha = (p/(p-1…     0.78          0.775          0.785              0.736
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
