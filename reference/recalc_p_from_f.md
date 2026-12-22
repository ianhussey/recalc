# Recalculate omnibus model p from F and df

Identity: \\p\_\text{model} = 1 - F_F(F; k, N-k-1)\\. Composes with
[`recalc_f_from_r2()`](https://ianhussey.github.io/recalc/reference/recalc_f_from_r2.md):
when F is not reported, recompute it from R^2 first, then call this
function. See also
[`recalc_p_from_r2()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_r2.md)
for the chained version with rounding propagated across both stages.

## Usage

``` r
recalc_p_from_f(
  f,
  df1,
  df2,
  p = NULL,
  p_op = "eq",
  f_digits = NULL,
  df1_digits = Inf,
  df2_digits = Inf,
  p_digits = NULL,
  rounding = NULL
)
```

## Arguments

- f, df1, df2:

  Numeric. Reported F and its numerator and denominator degrees of
  freedom.

- p:

  Numeric. Reported model p (optional).

- p_op:

  One of `"eq"`, `"lt"`, `"le"`, `"gt"`, `"ge"`.

- f_digits, df1_digits, df2_digits, p_digits:

  Integer. Number of decimal places each value was reported to. Required
  for every value supplied (no defaults). `df1_digits`, `df2_digits`
  default to `Inf`: counts are exact.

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
[`recalc_delta_f()`](https://ianhussey.github.io/recalc/reference/recalc_delta_f.md),
[`recalc_f_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_f_from_betas_corrs.md),
[`recalc_f_from_r2()`](https://ianhussey.github.io/recalc/reference/recalc_f_from_r2.md),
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
recalc_p_from_f(f = 665.4, df1 = 2, df2 = 1920, f_digits = 1,
                p = 0.001, p_op = "lt")
#> # A tibble: 1 × 11
#> # recalc:   1 of 1 reported value consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 B2: p_model = 1 - F…    0.001           -Inf          0.001          2.79e-220
#> # ℹ 6 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>
```
