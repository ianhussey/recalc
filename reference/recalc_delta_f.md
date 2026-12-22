# Recalculate Delta F for a hierarchical R^2 increment

Identity: \\\Delta F = ((R^2_2 - R^2_1)/\Delta k) / ((1 - R^2_2)/(N -
k_2 - 1))\\. Composes with
[`recalc_p_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_f.md)
to recalculate the p-value for the increment on (Delta k, N - k_2 - 1)
df.

## Usage

``` r
recalc_delta_f(
  r2_full,
  r2_reduced,
  delta_k,
  n,
  k_full,
  delta_f = NULL,
  r2_full_digits = NULL,
  r2_reduced_digits = NULL,
  delta_k_digits = Inf,
  n_digits = Inf,
  k_full_digits = Inf,
  delta_f_digits = NULL,
  rounding = NULL
)
```

## Arguments

- r2_full, r2_reduced:

  Numeric. Reported R^2 of the full and the reduced model.

- delta_k:

  Numeric. Number of predictors added.

- n, k_full:

  Numeric. Sample size and number of predictors in the full model.

- delta_f:

  Numeric. Reported Delta F (optional).

- r2_full_digits, r2_reduced_digits, delta_k_digits, n_digits,
  k_full_digits, delta_f_digits:

  Integer. Number of decimal places each value was reported to. Required
  for every value supplied (no defaults). `delta_k_digits`, `n_digits`,
  `k_full_digits` default to `Inf`: counts are exact.

- rounding:

  How the reported values were rounded; see
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

One-row tibble.

## See also

Other regression:
[`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md),
[`recalc_adj_r2()`](https://ianhussey.github.io/recalc/reference/recalc_adj_r2.md),
[`recalc_beta_from_b()`](https://ianhussey.github.io/recalc/reference/recalc_beta_from_b.md),
[`recalc_betas_from_corrs_k2()`](https://ianhussey.github.io/recalc/reference/recalc_betas_from_corrs_k2.md),
[`recalc_ci_from_b_se()`](https://ianhussey.github.io/recalc/reference/recalc_ci_from_b_se.md),
[`recalc_f_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_f_from_betas_corrs.md),
[`recalc_f_from_r2()`](https://ianhussey.github.io/recalc/reference/recalc_f_from_r2.md),
[`recalc_p_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_f.md),
[`recalc_p_from_r2()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r2.md),
[`recalc_p_from_t_df()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_t_df.md),
[`recalc_r12_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_r12_from_betas_corrs.md),
[`recalc_r2_floor_from_correlations()`](https://ianhussey.github.io/recalc/reference/recalc_r2_floor_from_correlations.md),
[`recalc_r2_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_r2_from_betas_corrs.md),
[`recalc_r2_from_blocks()`](https://ianhussey.github.io/recalc/reference/recalc_r2_from_blocks.md),
[`recalc_r2_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_r2_from_f.md),
[`recalc_regression_from_cor_mat()`](https://ianhussey.github.io/recalc/reference/recalc_regression_from_cor_mat.md),
[`recalc_se_from_ci()`](https://ianhussey.github.io/recalc/reference/recalc_se_from_ci.md),
[`recalc_semipartial_r2_from_t()`](https://ianhussey.github.io/recalc/reference/recalc_semipartial_r2_from_t.md),
[`recalc_t_bound_from_beta()`](https://ianhussey.github.io/recalc/reference/recalc_t_bound_from_beta.md),
[`recalc_t_from_b_se()`](https://ianhussey.github.io/recalc/reference/recalc_t_from_b_se.md),
[`summarise_audit()`](https://ianhussey.github.io/recalc/reference/summarise_audit.md),
[`triangle_to_cor_matrix()`](https://ianhussey.github.io/recalc/reference/triangle_to_cor_matrix.md)

## Examples

``` r
recalc_delta_f(r2_full = 0.41, r2_reduced = 0.18, delta_k = 1,
               n = 1923, k_full = 2, delta_f = 750.1,
               r2_full_digits = 2, r2_reduced_digits = 2,
               delta_f_digits = 1)
#> # A tibble: 1 × 10
#> # recalc:   1 of 1 reported value consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 C5: Delta F = ((R^2…     750.           750.           750.               710.
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
