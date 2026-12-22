# Two derivations of r_12 from k = 2 standardized normal equations

For an internally consistent OLS fit the two derivations of r_12 must
agree: \\r\_{12} = (r\_{Y1} - \beta_1)/\beta_2 = (r\_{Y2} -
\beta_2)/\beta_1\\. Composes with
[`recalc_betas_from_corrs_k2()`](https://ianhussey.github.io/recalc/reference/recalc_betas_from_corrs_k2.md):
if Table 1 reports r_12, the same value should also satisfy B4 via C2's
closed form.

## Usage

``` r
recalc_r12_from_betas_corrs(
  beta1,
  beta2,
  r_y1,
  r_y2,
  beta1_digits = NULL,
  beta2_digits = NULL,
  r_y1_digits = NULL,
  r_y2_digits = NULL,
  rounding = NULL
)
```

## Arguments

- beta1, beta2:

  Numeric. Standardized regression coefficients.

- r_y1, r_y2:

  Numeric. Zero-order correlations with Y.

- beta1_digits, beta2_digits, r_y1_digits, r_y2_digits:

  Integer. Number of decimal places each value was reported to. Required
  for every value supplied (no defaults).

- rounding:

  How the reported values were rounded; see
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

Two-row tibble: one row per derivation of r_12. The second row uses the
first derivation's interval as its reference to show whether both
derivations agree. A row is also inconsistent if its r_12 cannot lie
between -1 and 1.

## See also

Other regression:
[`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md),
[`recalc_adj_r2()`](https://ianhussey.github.io/recalc/reference/recalc_adj_r2.md),
[`recalc_beta_from_b()`](https://ianhussey.github.io/recalc/reference/recalc_beta_from_b.md),
[`recalc_betas_from_corrs_k2()`](https://ianhussey.github.io/recalc/reference/recalc_betas_from_corrs_k2.md),
[`recalc_ci_from_b_se()`](https://ianhussey.github.io/recalc/reference/recalc_ci_from_b_se.md),
[`recalc_delta_f()`](https://ianhussey.github.io/recalc/reference/recalc_delta_f.md),
[`recalc_f_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_f_from_betas_corrs.md),
[`recalc_f_from_r2()`](https://ianhussey.github.io/recalc/reference/recalc_f_from_r2.md),
[`recalc_p_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_f.md),
[`recalc_p_from_r2()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r2.md),
[`recalc_p_from_t_df()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_t_df.md),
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
recalc_r12_from_betas_corrs(beta1 = -0.39, beta2 = 0.47,
                            r_y1 = -0.53, r_y2 = 0.61,
                            beta1_digits = 2, beta2_digits = 2,
                            r_y1_digits = 2, r_y2_digits = 2)
#> # A tibble: 2 × 10
#> # recalc:   0 of 1 reported value consistent, 1 inconsistent; 1 row with no
#> #   reported value
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 C1: r_12 = (r_Y1 - …       NA         NA             NA                 -0.323
#> 2 C1: r_12 = (r_Y2 - …       NA         -0.323         -0.274             -0.390
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
