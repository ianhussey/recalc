# Recalculate a linear regression from a reported correlation matrix

Fits an OLS regression `Y ~ X1 + X2 + ...` directly from a reported
correlation matrix and sample size. Returns recalculated intervals on
the standardized regression coefficients, their Wald CIs, t statistics,
and p values. When a vector of SDs is supplied, unstandardized
coefficients \\b_i = \beta_i \cdot \text{SD}\_Y / \text{SD}\_{X_i}\\ and
their CIs are also returned.

## Usage

``` r
recalc_regression_from_cor_mat(
  formula,
  cor_mat,
  n,
  sd = NULL,
  betas = NULL,
  b = NULL,
  cor_mat_digits = NULL,
  n_digits = Inf,
  sd_digits = NULL,
  betas_digits = NULL,
  b_digits = NULL,
  conf_level = 0.95,
  rounding = NULL
)
```

## Arguments

- formula:

  A Wilkinson-notation regression formula, e.g. `y ~ x1 + x2`. Variables
  must appear as row and column names of `cor_mat` (and of `sd` when
  supplied).

- cor_mat:

  Numeric. A symmetric correlation matrix with row and column names. May
  contain extra variables not used in `formula`.

- n:

  Integer. Sample size.

- sd:

  Optional named numeric vector of variable SDs. When supplied,
  unstandardized regression coefficients and their CIs are also
  recalculated. Must include all variables in `formula`.

- betas:

  Optional named numeric vector of reported standardized regression
  coefficients, one per predictor. When supplied, each value is compared
  against the recalculated `Std.Beta` interval and `consistent` is
  filled in for those rows.

- b:

  Optional named numeric vector of reported unstandardized regression
  coefficients, one per predictor. Compared against the recalculated `b`
  interval. Only meaningful when `sd` is supplied (otherwise the
  function does not return `b` rows).

- cor_mat_digits, n_digits, sd_digits, betas_digits, b_digits:

  Integer. Number of decimal places each value was reported to. Required
  for every value supplied (no defaults), except `n_digits`, which
  defaults to `Inf` (counts are exact). `sd_digits`, `betas_digits` and
  `b_digits` take one number for all values, or one per value.
  `cor_mat_digits` takes one number, or a matrix like `cor_mat` with one
  per correlation.

- conf_level:

  Numeric. Confidence level of the CIs. Default 0.95.

- rounding:

  How the reported values were rounded; see
  [recalc_rounding](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

A long-format tibble with one row per (predictor x quantity). The
`check` column names the identity recomputed (e.g. `"Std.Beta"`,
`"Std.Beta CI lower"`, `"p"`, `"b"`); `predictor` is the predictor name
from `formula`. `reported`, `reported_lower`, `reported_upper`, and
`consistent` are populated for `Std.Beta` rows when `betas` is supplied,
and for `b` rows when `b` is supplied; `NA` otherwise.

## Details

Identities used (OLS from a standardized covariance matrix): \\\beta =
R\_{xx}^{-1} r\_{xy}\\; \\R^2 = \beta^\top r\_{xy}\\;
\\\text{SE}(\beta_i) = \sqrt{(1-R^2)/(N-k-1) \cdot
\[R\_{xx}^{-1}\]\_{ii}}\\; \\t_i = \beta_i / \text{SE}(\beta_i)\\;
\\\text{CI}\_{1-\alpha} = \beta_i \pm t\_{1-\alpha/2,\\N-k-1} \cdot
\text{SE}(\beta_i)\\.

Rounding intervals are propagated by enumerating \\2^{p(p-1)/2 + 1 +
p\_{\text{sd}}}\\ corner combinations, where \\p\\ is the number of
variables in the model and \\p\_{\text{sd}}\\ is the number of supplied
SDs. Practical up to about \\p = 6\\.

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
[`recalc_r12_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_r12_from_betas_corrs.md),
[`recalc_r2_floor_from_correlations()`](https://ianhussey.github.io/recalc/reference/recalc_r2_floor_from_correlations.md),
[`recalc_r2_from_betas_corrs()`](https://ianhussey.github.io/recalc/reference/recalc_r2_from_betas_corrs.md),
[`recalc_r2_from_blocks()`](https://ianhussey.github.io/recalc/reference/recalc_r2_from_blocks.md),
[`recalc_r2_from_f()`](https://ianhussey.github.io/recalc/reference/recalc_r2_from_f.md),
[`recalc_se_from_ci()`](https://ianhussey.github.io/recalc/reference/recalc_se_from_ci.md),
[`recalc_semipartial_r2_from_t()`](https://ianhussey.github.io/recalc/reference/recalc_semipartial_r2_from_t.md),
[`recalc_t_bound_from_beta()`](https://ianhussey.github.io/recalc/reference/recalc_t_bound_from_beta.md),
[`recalc_t_from_b_se()`](https://ianhussey.github.io/recalc/reference/recalc_t_from_b_se.md),
[`summarise_audit()`](https://ianhussey.github.io/recalc/reference/summarise_audit.md),
[`triangle_to_cor_matrix()`](https://ianhussey.github.io/recalc/reference/triangle_to_cor_matrix.md)

## Examples

``` r
# Haller et al. (2022) correlation matrix and N
nm <- c("prosocial", "wellbeing", "support",
        "stress", "flexibility", "affect")
R <- matrix(c(1.00,  0.32,  0.34, -0.09,  0.21,  0.30,
              0.32,  1.00,  0.45, -0.54,  0.54,  0.64,
              0.34,  0.45,  1.00, -0.26,  0.32,  0.34,
             -0.09, -0.54, -0.26,  1.00, -0.52, -0.49,
              0.21,  0.54,  0.32, -0.52,  1.00,  0.50,
              0.30,  0.64,  0.34, -0.49,  0.50,  1.00),
            nrow = 6, dimnames = list(nm, nm))
recalc_regression_from_cor_mat(
  formula = prosocial ~ stress + affect + flexibility + support,
  cor_mat = R, n = 9496,
  cor_mat_digits = 2
)
#> # A tibble: 16 × 11
#> # recalc:   no reported value to check
#>    check     predictor reported reported_lower reported_upper recalculated_lower
#>    <chr>     <chr>        <dbl>          <dbl>          <dbl>              <dbl>
#>  1 Std.Beta  stress          NA             NA             NA          1.16e-  1
#>  2 Std.Beta  affect          NA             NA             NA          2.18e-  1
#>  3 Std.Beta  flexibil…       NA             NA             NA          5.48e-  2
#>  4 Std.Beta  support         NA             NA             NA          2.59e-  1
#>  5 Std.Beta… stress          NA             NA             NA          9.31e-  2
#>  6 Std.Beta… affect          NA             NA             NA          1.96e-  1
#>  7 Std.Beta… flexibil…       NA             NA             NA          3.17e-  2
#>  8 Std.Beta… support         NA             NA             NA          2.39e-  1
#>  9 Std.Beta… stress          NA             NA             NA          1.38e-  1
#> 10 Std.Beta… affect          NA             NA             NA          2.41e-  1
#> 11 Std.Beta… flexibil…       NA             NA             NA          7.79e-  2
#> 12 Std.Beta… support         NA             NA             NA          2.79e-  1
#> 13 p         stress          NA             NA             NA          2.85e- 41
#> 14 p         affect          NA             NA             NA          1.01e-104
#> 15 p         flexibil…       NA             NA             NA          3.02e- 16
#> 16 p         support         NA             NA             NA          4.74e-164
#> # ℹ 5 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>
```
