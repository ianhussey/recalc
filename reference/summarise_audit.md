# Natural-language summary of an audit_regression() result

Categorises rows into failed, passed, reconstruction-only, and
diagnostic groups; computes overall consistency verdict; and prints a
human-readable report listing each failure with reported value,
recalculated interval, and minimum interval gap. The overall conclusion
accounts for diagnostic resolutions: if a main check fails but exactly
one labeling interpretation (E1 / E2 / E3) is consistent with the
report, the conclusion is "inconsistent as reported, but resolved by
`labeling`".

## Usage

``` r
summarise_audit(audit, quiet = FALSE)
```

## Arguments

- audit:

  Tibble returned by
  [`audit_regression()`](https://ianhussey.github.io/recalc/reference/audit_regression.md).

- quiet:

  Logical. If `FALSE` (default), print the report.

## Value

Invisibly returns the report as a character scalar.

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
[`recalc_regression_from_cor_mat()`](https://ianhussey.github.io/recalc/reference/recalc_regression_from_cor_mat.md),
[`recalc_se_from_ci()`](https://ianhussey.github.io/recalc/reference/recalc_se_from_ci.md),
[`recalc_semipartial_r2_from_t()`](https://ianhussey.github.io/recalc/reference/recalc_semipartial_r2_from_t.md),
[`recalc_t_bound_from_beta()`](https://ianhussey.github.io/recalc/reference/recalc_t_bound_from_beta.md),
[`recalc_t_from_b_se()`](https://ianhussey.github.io/recalc/reference/recalc_t_from_b_se.md),
[`triangle_to_cor_matrix()`](https://ianhussey.github.io/recalc/reference/triangle_to_cor_matrix.md)

## Examples

``` r
a <- audit_regression(
  n = 1923, k = 2, r2 = 0.41,
  beta = c(-0.39, 0.47), r_y = c(-0.53, 0.61),
  sd_y = 1.4, sd_x = c(1.2, 0.5),
  r2_digits = 2, beta_digits = 2, r_y_digits = 2,
  sd_y_digits = 1, sd_x_digits = 1
)
summarise_audit(a)
#> Regression report audit
#> =========================
#> 
#> Conclusion: REPORTED QUANTITIES ARE NOT MUTUALLY CONSISTENT.
#> 2 of 3 direct checks fail, and no standard label confusion (beta vs b, R^2 vs adjusted R^2, p tails) resolves the discrepancy.
#> Checks that share a value fail together, so one wrong number can cause several failures. Do not count them as separate errors.
#> 
#> Failed checks:
#>   B4: R^2 = sum_i beta_i * r_Yi
#>     reported:     0.41 (rounding interval [0.405, 0.415])
#>     recalculated:  [0.4835, 0.5034]
#>     interval gap: 0.06845
#> 
#>   C1: r_12 = (r_Y2 - beta_2)/beta_1
#>     reference:   [-0.3226, -0.2737]
#>     recalculated:  [-0.3896, -0.3291]
#>     interval gap: 0.006533
#> 
#> Passed checks:
#>   C4: R^2 >= max_i r_Yi^2: reported  0.41, recalculated [0.366, 0.3782]
#> 
#> Reconstructed quantities (no reported value to compare):
#>   A6 bound: |t| <= |beta| sqrt((N-k-1)/(1-R^2)) [1]: [21.87, 22.63]
#>   A6 bound: |t| <= |beta| sqrt((N-k-1)/(1-R^2)) [2]: [26.41, 27.21]
#>   B1: F = (R^2/k) / ((1-R^2)/(N-k-1)): [653.4,   681]
#>   B3: R^2_adj = 1 - (1-R^2)(N-1)/(N-k-1): [0.4044, 0.4144]
#>   F: p from R^2 (B1 -> B2): [2.949e-224, 3.438e-217]
#>   C1: r_12 = (r_Y1 - beta_1)/beta_2: [-0.3226, -0.2737]
#> 
#> Misreporting diagnostics:
#>   E1: standardized beta vs unstandardized b labeling
#>     - E1 (Interp A): column is true beta: reported [0.405, 0.415], recalculated [0.4835, 0.5034] -> not consistent
#>     - E1 (Interp B): column is b mislabeled as beta: reported [0.405, 0.415], recalculated [0.2476, 0.3147] -> not consistent
#>     Labeling verdict: does NOT explain the discrepancy (neither interpretation is consistent).
#> 
#>   E2: R^2 vs adjusted R^2 labeling
#>     - E2 (Interp A): reported is raw R^2: reported [0.405, 0.415], recalculated [0.4835, 0.5034] -> not consistent
#>     - E2 (Interp B): reported is adjusted R^2 (back out raw): reported [0.4056, 0.4156], recalculated [0.4835, 0.5034] -> not consistent
#>     Labeling verdict: does NOT explain the discrepancy (neither interpretation is consistent).
#> 
```
