# Recalculate a Wald CI from b, SE, and df

Identity: \\\text{CI}\_{1-\alpha} = b_i \pm t\_{1-\alpha/2, \text{df}}
\cdot \text{SE}\_i\\. Useful in reverse: when SE is missing,
[`recalc_se_from_ci()`](https://ianhussey.github.io/recalc/reference/recalc_se_from_ci.md)
recovers it from the CI, which then feeds
[`recalc_t_from_b_se()`](https://ianhussey.github.io/recalc/reference/recalc_t_from_b_se.md)
and
[`recalc_p_from_t_df()`](https://ianhussey.github.io/recalc/reference/recalc_p_from_t_df.md).

## Usage

``` r
recalc_ci_from_b_se(
  b,
  se,
  df,
  conf_level = 0.95,
  ci = NULL,
  b_digits = NULL,
  se_digits = NULL,
  df_digits = Inf,
  ci_digits = NULL,
  rounding = NULL
)
```

## Arguments

- b, se, df:

  Numeric. Reported unstandardised coefficient, its standard error, and
  the residual degrees of freedom.

- conf_level:

  Numeric. Confidence level of the CI. Default 0.95.

- ci:

  Optional length-2 numeric `c(lower, upper)`.

- b_digits, se_digits, df_digits, ci_digits:

  Integer. Number of decimal places each value was reported to. Required
  for every value supplied (no defaults). `ci_digits` takes one number
  for both limits, or one for each. `df_digits` defaults to `Inf`:
  counts are exact.

- rounding:

  How the reported values were rounded; see
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

Two-row tibble, one row per bound. If the t distribution does not
reproduce the CI but \\b \pm z \times SE\\ (such as \\b \pm 1.96 SE\\)
gives both bounds, the rows show that range and their `verdict` is
`"consistent but niche choices"`. For a CI that is known to use z, give
`df = Inf`.

## See also

Other regression:
[`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md),
[`recalc_adj_r2()`](https://ianhussey.github.io/recalc/reference/recalc_adj_r2.md),
[`recalc_beta_from_b()`](https://ianhussey.github.io/recalc/reference/recalc_beta_from_b.md),
[`recalc_betas_from_corrs_k2()`](https://ianhussey.github.io/recalc/reference/recalc_betas_from_corrs_k2.md),
[`recalc_delta_f()`](https://ianhussey.github.io/recalc/reference/recalc_delta_f.md),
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
recalc_ci_from_b_se(b = -5.34, se = 0.56, df = 30,
                    ci = c(-6.49, -4.20),
                    b_digits = 2, se_digits = 2, ci_digits = 2)
#> # A tibble: 2 × 10
#> # recalc:   2 of 2 reported values consistent
#>   check                reported reported_lower reported_upper recalculated_lower
#>   <chr>                   <dbl>          <dbl>          <dbl>              <dbl>
#> 1 A3: CI lower = b - …    -6.49          -6.50          -6.48              -6.50
#> 2 A3: CI upper = b + …    -4.2           -4.20          -4.20              -4.21
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
