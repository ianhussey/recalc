# Refitting an OLS Regression from a Reported Correlation Matrix

## Purpose

OLS regression on continuous predictors is fully determined by the
covariance (or correlation) matrix of the variables and the sample size.
So a paper that reports a correlation matrix and $`N`$ — typical for
psychology Table 1 — implicitly reports *every* coefficient, standard
error, CI, and $`p`$-value of every regression that could be fit on
those variables. The regression table the paper actually prints is one
such fit; the reader can independently refit it and compare.

This vignette covers
[`recalc_regression_from_cor_mat()`](https://ianhussey.github.io/recalc/reference/recalc_regression_from_cor_mat.md),
which performs that refit directly from a reported correlation matrix
and $`N`$, propagating the rounding precision of every correlation
through the refit so that each output is returned as a recalculated
$`[\text{lower}, \text{upper}]`$ interval. A reported regression
coefficient (or its CI, or its $`p`$) that lies outside the recalculated
interval is incompatible with the reported Table 1 — a hard forensic
signal, not rounding noise.

When the user additionally supplies a vector of SDs for the variables,
the function also returns bounds on the *unstandardized* coefficients
via $`b_i = \beta_i \cdot \text{SD}_Y / \text{SD}_{X_i}`$.

**Identities used.** Given the correlation matrix $`R`$, partitioned as
$`R_{xx}`$ (predictors with themselves) and $`r_{xy}`$ (predictors with
$`Y`$):

``` math
\beta = R_{xx}^{-1} r_{xy}, \quad R^2 = \beta^\top r_{xy}, \quad \text{SE}(\beta_i) = \sqrt{\frac{(1-R^2)}{N-k-1} \cdot [R_{xx}^{-1}]_{ii}}.
```

The $`t`$, $`p`$, and Wald CI follow from $`\beta`$,
$`\text{SE}(\beta)`$, and $`N - k - 1`$ residual degrees of freedom.

**Rounding propagation.** Each reported correlation $`r`$ to $`d`$
decimal places implies a true value in
$`[r - 0.5 \cdot 10^{-d}, r + 0.5 \cdot 10^{-d}]`$ (under round-half
rules). The function enumerates the $`2^{p(p-1)/2 + 1}`$ corner
combinations of the unique off-diagonal correlations and $`N`$ (and SDs,
when supplied) and returns the achievable min/max for every recalculated
output. Cost grows quickly past $`p \approx 6`$; this is the same
combinatorial pattern as
[`recalc_alpha_from_cor_sd()`](https://ianhussey.github.io/recalc/reference/recalc_alpha_from_cor_sd.md).

``` r

library(recalc)
library(dplyr, warn.conflicts = FALSE)
```

## Triangle helper

Correlation matrices in papers are usually reported as a triangle (lower
or upper) rather than as the full symmetric matrix.
[`triangle_to_cor_matrix()`](https://ianhussey.github.io/recalc/reference/triangle_to_cor_matrix.md)
auto-detects which half is populated, mirrors it, and fills the diagonal
with ones.

``` r

nm <- c("y", "x1", "x2")
lower <- matrix(NA_real_, 3, 3, dimnames = list(nm, nm))
lower[lower.tri(lower, diag = TRUE)] <- c(1.00, 0.50, 0.30,
                                          1.00, 0.20,
                                          1.00)
lower
#>      y  x1 x2
#> y  1.0  NA NA
#> x1 0.5 1.0 NA
#> x2 0.3 0.2  1

triangle_to_cor_matrix(lower)
#>      y  x1  x2
#> y  1.0 0.5 0.3
#> x1 0.5 1.0 0.2
#> x2 0.3 0.2 1.0
```

The same helper accepts an upper triangle without any flag:

``` r

upper <- t(lower)
upper
#>     y  x1  x2
#> y   1 0.5 0.3
#> x1 NA 1.0 0.2
#> x2 NA  NA 1.0

triangle_to_cor_matrix(upper)
#>      y  x1  x2
#> y  1.0 0.5 0.3
#> x1 0.5 1.0 0.2
#> x2 0.3 0.2 1.0
```

## Worked example: Haller et al. (2022)

Haller and colleagues’ study of prosocial behaviour during COVID-19
reports zero-order correlations among six measures in a Table 1
($`N = 9{,}496`$, correlations to 2 d.p.), and a multivariable
regression of prosocial behaviour on perceived stress, positive affect,
psychological flexibility, and social support. Independent of the
reported regression table, we can refit it from Table 1 alone.

``` r

nm <- c("prosocial", "wellbeing", "support",
        "stress",    "flexibility", "affect")

R <- matrix(c(
  1.00,  0.32,  0.34, -0.09,  0.21,  0.30,
  0.32,  1.00,  0.45, -0.54,  0.54,  0.64,
  0.34,  0.45,  1.00, -0.26,  0.32,  0.34,
 -0.09, -0.54, -0.26,  1.00, -0.52, -0.49,
  0.21,  0.54,  0.32, -0.52,  1.00,  0.50,
  0.30,  0.64,  0.34, -0.49,  0.50,  1.00
), nrow = 6, dimnames = list(nm, nm))
```

### Standardized regression

``` r

fit <- recalc_regression_from_cor_mat(
  formula = prosocial ~ stress + affect + flexibility + support,
  cor_mat = R,
  n = 9496,
  cor_mat_digits = 2
)

fit
#> # A tibble: 16 × 11
#> # recalc:   no reported value to check
#>    check       predictor reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict
#>    <chr>       <chr>        <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>  
#>  1 Std.Beta    stress          NA             NA             NA          1.16e-  1          1.56e-  1 NA         NA     
#>  2 Std.Beta    affect          NA             NA             NA          2.18e-  1          2.55e-  1 NA         NA     
#>  3 Std.Beta    flexibil…       NA             NA             NA          5.48e-  2          9.62e-  2 NA         NA     
#>  4 Std.Beta    support         NA             NA             NA          2.59e-  1          2.82e-  1 NA         NA     
#>  5 Std.Beta C… stress          NA             NA             NA          9.31e-  2          1.34e-  1 NA         NA     
#>  6 Std.Beta C… affect          NA             NA             NA          1.96e-  1          2.32e-  1 NA         NA     
#>  7 Std.Beta C… flexibil…       NA             NA             NA          3.17e-  2          7.32e-  2 NA         NA     
#>  8 Std.Beta C… support         NA             NA             NA          2.39e-  1          2.62e-  1 NA         NA     
#>  9 Std.Beta C… stress          NA             NA             NA          1.38e-  1          1.79e-  1 NA         NA     
#> 10 Std.Beta C… affect          NA             NA             NA          2.41e-  1          2.78e-  1 NA         NA     
#> 11 Std.Beta C… flexibil…       NA             NA             NA          7.79e-  2          1.19e-  1 NA         NA     
#> 12 Std.Beta C… support         NA             NA             NA          2.79e-  1          3.02e-  1 NA         NA     
#> 13 p           stress          NA             NA             NA          2.85e- 41          1.62e- 23 NA         NA     
#> 14 p           affect          NA             NA             NA          1.01e-104          3.01e- 77 NA         NA     
#> 15 p           flexibil…       NA             NA             NA          3.02e- 16          3.23e-  6 NA         NA     
#> 16 p           support         NA             NA             NA          4.74e-164          1.77e-138 NA         NA     
#> # ℹ 2 more variables: matched_by <chr>, last_digits_off <dbl>
```

The output is in the standard
[recalc](https://ianhussey.github.io/recalc/) long format: one row per
(predictor × quantity), with `recalculated_lower` and
`recalculated_upper` giving the interval implied by the rounding of
every Table 1 correlation and the integer $`N`$. Quantities returned:
`Std.Beta`, `Std.Beta CI lower`, `Std.Beta CI upper`, and `p`.
`reported` / `consistent` are `NA` here because this function refits
rather than checking a separately-reported value; comparison is the
reader’s responsibility (illustrated below).

For a more readable view, pivot to wide:

``` r

fit |>
  filter(check == "Std.Beta") |>
  select(predictor, std_beta_lower = recalculated_lower,
         std_beta_upper = recalculated_upper)
#> # A tibble: 4 × 3
#> # recalc:   no reported value to check
#>   predictor   std_beta_lower std_beta_upper
#>   <chr>                <dbl>          <dbl>
#> 1 stress              0.116          0.156 
#> 2 affect              0.218          0.255 
#> 3 flexibility         0.0548         0.0962
#> 4 support             0.259          0.282
```

### Comparing the reader’s refit to the paper’s reported coefficients

Haller et al.’s regression table reports four standardized betas;
suppose the printed values are $`\beta = (0.14, 0.24, 0.08, 0.27)`$ for
stress, affect, flexibility, support. Pass them as the `betas` argument
(a named vector matching predictor names) and the function fills in
`reported`, `reported_lower`, `reported_upper`, and `consistent` for
each `Std.Beta` row:

``` r

fit_checked <- recalc_regression_from_cor_mat(
  formula        = prosocial ~ stress + affect + flexibility + support,
  cor_mat        = R,
  n              = 9496,
  betas          = c(stress = 0.14, affect = 0.24,
                     flexibility = 0.08, support = 0.27),
  cor_mat_digits = 2,
  betas_digits   = 2
)

fit_checked |>
  filter(check == "Std.Beta")
#> # A tibble: 4 × 11
#> # recalc:   4 of 4 reported values consistent
#>   check    predictor   reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict  
#>   <chr>    <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>    
#> 1 Std.Beta stress          0.14          0.135          0.145             0.116              0.156  TRUE       consiste…
#> 2 Std.Beta affect          0.24          0.235          0.245             0.218              0.255  TRUE       consiste…
#> 3 Std.Beta flexibility     0.08          0.075          0.085             0.0548             0.0962 TRUE       consiste…
#> 4 Std.Beta support         0.27          0.265          0.275             0.259              0.282  TRUE       consiste…
#> # ℹ 2 more variables: matched_by <chr>, last_digits_off <dbl>
```

All four `consistent` flags are `TRUE` — the published regression table
is reconcilable with the published Table 1.

To see the diagnostic in action when a reported coefficient *is*
incompatible with Table 1, inject a deliberately wrong value:

``` r

recalc_regression_from_cor_mat(
  formula        = prosocial ~ stress + affect + flexibility + support,
  cor_mat        = R,
  n              = 9496,
  betas          = c(stress = 0.99, affect = 0.24,
                     flexibility = 0.08, support = 0.27),
  cor_mat_digits = 2,
  betas_digits   = 2
) |>
  filter(check == "Std.Beta")
#> # A tibble: 4 × 11
#> # recalc:   3 of 4 reported values consistent, 1 inconsistent
#>   check    predictor   reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict  
#>   <chr>    <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>    
#> 1 Std.Beta stress          0.99          0.985          0.995             0.116              0.156  FALSE      inconsis…
#> 2 Std.Beta affect          0.24          0.235          0.245             0.218              0.255  TRUE       consiste…
#> 3 Std.Beta flexibility     0.08          0.075          0.085             0.0548             0.0962 TRUE       consiste…
#> 4 Std.Beta support         0.27          0.265          0.275             0.259              0.282  TRUE       consiste…
#> # ℹ 2 more variables: matched_by <chr>, last_digits_off <dbl>
```

The `stress` row now reads `consistent = FALSE`: the reported
$`\beta_\text{stress} = 0.99`$ lies outside the recalculated interval
$`[0.116, 0.156]`$ implied by Table 1 and $`N`$.

### Unstandardized coefficients via SDs

When the paper also reports SDs for $`Y`$ and the predictors, the
function returns bounds on the unstandardized coefficients
$`b_i = \beta_i \cdot \text{SD}_Y / \text{SD}_{X_i}`$ and their CIs.
Pass a *named* SD vector that covers every variable in the formula. If
reported unstandardized coefficients are also available, pass them via
`b` to populate the `consistent` column for the `b` rows:

``` r

sds <- c(prosocial = 0.83, wellbeing = 1.10, support = 0.72,
         stress    = 0.66, flexibility = 0.90, affect = 0.74)

fit_b <- recalc_regression_from_cor_mat(
  formula        = prosocial ~ stress + affect + flexibility + support,
  cor_mat        = R,
  n              = 9496,
  sd             = sds,
  b              = c(stress = 0.18, affect = 0.27,
                     flexibility = 0.07, support = 0.31),
  cor_mat_digits = 2,
  sd_digits      = 2,
  b_digits       = 2
)

fit_b |>
  filter(check %in% c("b", "b CI lower", "b CI upper")) |>
  select(check, predictor, reported, recalculated_lower,
         recalculated_upper, consistent)
#> # A tibble: 12 × 6
#> # recalc:   4 of 4 reported values consistent; 8 rows with no reported value
#>    check      predictor   reported recalculated_lower recalculated_upper consistent
#>    <chr>      <chr>          <dbl>              <dbl>              <dbl> <lgl>     
#>  1 b          stress          0.18             0.144              0.199  TRUE      
#>  2 b          affect          0.27             0.242              0.290  TRUE      
#>  3 b          flexibility     0.07             0.0500             0.0898 TRUE      
#>  4 b          support         0.31             0.295              0.329  TRUE      
#>  5 b CI lower stress         NA                0.115              0.170  NA        
#>  6 b CI lower affect         NA                0.217              0.264  NA        
#>  7 b CI lower flexibility    NA                0.0289             0.0683 NA        
#>  8 b CI lower support        NA                0.272              0.306  NA        
#>  9 b CI upper stress         NA                0.172              0.228  NA        
#> 10 b CI upper affect         NA                0.267              0.315  NA        
#> 11 b CI upper flexibility    NA                0.0710             0.111  NA        
#> 12 b CI upper support        NA                0.318              0.352  NA
```

The SD rounding intervals widen the unstandardized-coefficient intervals
beyond what would follow from the correlation matrix alone — a wider SD
interval directly scales the recalculated $`b`$ interval. The
`b CI lower` and `b CI upper` rows still have `consistent = NA` because
the function only accepts reported point estimates (`betas`, `b`), not
reported CIs.

## Notes and caveats

**Scope.** This function targets the most common case: a single OLS
regression on continuous predictors with a complete reported correlation
matrix and known $`N`$. Categorical predictors with $`>2`$ levels would
require expanding into dummies; pairwise-deleted correlation matrices
(different $`N`$ per cell) violate the single-$`N`$ assumption.

**Computational cost.** Corner enumeration is exact for monotone
functions of each input, but the corner count is
$`2^{p(p-1)/2 + 1 + p_{\text{sd}}}`$. With $`p = 6`$ variables and SDs
supplied, that is $`2^{22} \approx 4.2`$ M corners. Practical limits are
around $`p = 6`$; for larger models, drop variables not used in the
focal regression before passing `cor_mat` (the function subsets to
formula variables automatically).

**Interval width vs. signal.** Wider intervals mean less power to detect
inconsistency, not less validity of the check. A reported coefficient
inside a wide interval is consistent with Table 1, but the test was
weak; a reported coefficient outside even a wide interval is a strong
incompatibility signal.

**Sign / labeling errors.** Like the rest of
[recalc](https://ianhussey.github.io/recalc/), the check is sensitive to
sign flips and value transcription. Label confusions (e.g. $`b`$ printed
in a column titled $`\beta`$) are not auto-diagnosed here, but the
standardization identity in
[`recalc_beta_from_b()`](https://ianhussey.github.io/recalc/reference/recalc_beta_from_b.md)
and
[`diagnose_beta_label()`](https://ianhussey.github.io/recalc/reference/diagnose_beta_label.md)
covers that diagnosis when SDs are available.
