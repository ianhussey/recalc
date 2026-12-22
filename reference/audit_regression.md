# Run every applicable recalc check on a regression report

Takes the full set of quantities a paper might report and dispatches
every check whose inputs are all available. Per-predictor checks (A1-A4,
A6 bound, A8) run once per predictor whose inputs are present;
model-level (B1-B5) and cross-equation (C1, C2, C4, C6) checks run once
when their inputs are present. Missing inputs cause the corresponding
checks to be skipped silently. By default also runs the section-E
label-confusion diagnostics (E1 beta vs b, E2 R^2 vs adj R^2, E3 one- vs
two-tailed p) where their inputs are available.

## Usage

``` r
audit_regression(
  n = NULL,
  k = NULL,
  r2 = NULL,
  adj_r2 = NULL,
  f = NULL,
  p_model = NULL,
  p_model_op = "eq",
  sd_y = NULL,
  b = NULL,
  se = NULL,
  t = NULL,
  p = NULL,
  p_op = "eq",
  beta = NULL,
  ci_lower = NULL,
  ci_upper = NULL,
  r_y = NULL,
  sd_x = NULL,
  sr2 = NULL,
  predictor_names = NULL,
  r_12 = NULL,
  delta_r2_blocks = NULL,
  conf_level = 0.95,
  diagnostics = TRUE,
  n_digits = Inf,
  k_digits = Inf,
  r2_digits = NULL,
  adj_r2_digits = NULL,
  f_digits = NULL,
  p_model_digits = NULL,
  sd_y_digits = NULL,
  b_digits = NULL,
  se_digits = NULL,
  t_digits = NULL,
  p_digits = NULL,
  beta_digits = NULL,
  ci_digits = NULL,
  r_y_digits = NULL,
  sd_x_digits = NULL,
  sr2_digits = NULL,
  r_12_digits = NULL,
  delta_r2_blocks_digits = NULL,
  ci_upper_digits = NULL,
  rounding = NULL
)
```

## Arguments

- n, k:

  Numeric scalars.

- r2, adj_r2, f:

  Numeric scalars (optional).

- p_model:

  Numeric scalar (optional). Reported model p.

- p_model_op:

  Comparison op for `p_model`.

- sd_y:

  Numeric scalar (optional).

- b, se, t, p, beta:

  Numeric vectors of length k (optional).

- p_op:

  Comparison op for per-predictor p: one for all, or a vector with one
  per predictor, e.g. `c("eq", "lt")` for `p = .04` and `p < .001`.

- ci_lower, ci_upper:

  Numeric vectors of length k (optional).

- r_y, sd_x, sr2:

  Numeric vectors of length k (optional).

- predictor_names:

  Character vector of length k (optional).

- r_12:

  Numeric scalar (optional, k = 2 only).

- delta_r2_blocks:

  Numeric vector (optional, B5 only).

- conf_level:

  Numeric. Confidence level of the reported CIs. Default 0.95.

- diagnostics:

  Logical. If TRUE (default), run E1, E2, E3 diagnostics where their
  inputs are available.

- n_digits, k_digits:

  Integer. Decimal places of N and k. Default `Inf`: counts are exact.

- r2_digits, adj_r2_digits, f_digits, p_model_digits, sd_y_digits,
  b_digits, se_digits, t_digits, p_digits, beta_digits, ci_digits,
  r_y_digits, sd_x_digits, sr2_digits, r_12_digits,
  delta_r2_blocks_digits:

  Integer. Number of decimal places each value was reported to. For
  quantities with one value per predictor, give one number for all or
  one per predictor, e.g. `b_digits = c(1, 3)` for 1.2 and 0.034.
  Required for every value supplied (no defaults); `p_digits` and
  `p_model_digits` are not needed when the p is reported as an
  inequality.

- ci_upper_digits:

  Integer. Decimal places of the upper confidence limits, if they differ
  from the lower ones (`ci_digits`). One number for all predictors, or
  one per predictor.

- rounding:

  How the reported values were rounded; see
  [`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md).

## Value

Tibble of every applicable check, with an extra `predictor` column
(`"model"` or a predictor name/index).

## Details

C5 (hierarchical Delta F) is structurally distinct (requires a
nested-model pair with separate R^2, k, and increment metadata) and is
not dispatched by this wrapper - call
[`recalc_delta_f()`](https://ianhussey.github.io/recalc/reference/recalc_delta_f.md)
directly.

## See also

Other regression:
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
[`summarise_audit()`](https://ianhussey.github.io/recalc/reference/summarise_audit.md),
[`triangle_to_cor_matrix()`](https://ianhussey.github.io/recalc/reference/triangle_to_cor_matrix.md)

## Examples

``` r
audit_regression(
  n = 1923, k = 2, r2 = 0.41,
  beta = c(-0.39, 0.47), r_y = c(-0.53, 0.61),
  sd_y = 1.4, sd_x = c(1.2, 0.5),
  r2_digits = 2, beta_digits = 2, r_y_digits = 2,
  sd_y_digits = 1, sd_x_digits = 1,
  predictor_names = c("AI_reliance", "override_freq")
)
#> # A tibble: 13 × 12
#> # recalc:   1 of 3 reported values consistent, 2 inconsistent; 6 rows with no
#> #   reported value; 0 of 4 possible readings of a label fit
#>    check               reported reported_lower reported_upper recalculated_lower
#>    <chr>                  <dbl>          <dbl>          <dbl>              <dbl>
#>  1 A6 bound: |t| <= |…    NA            NA             NA              2.19e+  1
#>  2 A6 bound: |t| <= |…    NA            NA             NA              2.64e+  1
#>  3 B1: F = (R^2/k) / …    NA            NA             NA              6.53e+  2
#>  4 B3: R^2_adj = 1 - …    NA            NA             NA              4.04e-  1
#>  5 F: p from R^2 (B1 …    NA            NA             NA              2.95e-224
#>  6 B4: R^2 = sum_i be…     0.41          0.405          0.415          4.83e-  1
#>  7 C1: r_12 = (r_Y1 -…    NA            NA             NA             -3.23e-  1
#>  8 C1: r_12 = (r_Y2 -…    NA            -0.323         -0.274         -3.90e-  1
#>  9 C4: R^2 >= max_i r…     0.41          0.405          0.415          3.66e-  1
#> 10 E1 (Interp A): col…     0.41          0.405          0.415          4.83e-  1
#> 11 E1 (Interp B): col…     0.41          0.405          0.415          2.48e-  1
#> 12 E2 (Interp A): rep…     0.41          0.405          0.415          4.83e-  1
#> 13 E2 (Interp B): rep…    NA             0.406          0.416          4.83e-  1
#> # ℹ 7 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, predictor <chr>,
#> #   significance <chr>
```
