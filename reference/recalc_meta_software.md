# Which software can make which kind of meta-analysis

**\[experimental\]**

## Usage

``` r
recalc_meta_software()
```

## Value

A tibble with one row per program: `program`, `family`, `versions`,
`tau2_methods`, `ci_methods`, `i2_methods`, `prediction_methods` (each a
list of names used by
[`recalc_meta_smd()`](https://ianhussey.github.io/recalc/reference/recalc_meta_smd.md)),
`complete`, `defaults` and `source`.

## Details

What
[`recalc_meta_smd()`](https://ianhussey.github.io/recalc/reference/recalc_meta_smd.md)
knows about each program: the estimators of the variance between
studies, the confidence and prediction intervals and the definitions of
I-squared that it offers, and which of them are its defaults.

`family` is the wider program, so that `software = "R"` stands for
metafor and meta, `"Stata"` for its `meta` and `metan` commands, and
`"RevMan"` for both versions. A choice that is not listed is one that
the program does not offer if its kind is in `complete`. Otherwise it is
unknown, and an unknown never counts against a reported value.

The entries come from documentation and source code. Only metafor was
run to confirm them.

## See also

Other meta-analysis:
[`recalc_meta_smd()`](https://ianhussey.github.io/recalc/reference/recalc_meta_smd.md)

## Examples

``` r
recalc_meta_software()
#> # A tibble: 10 × 10
#>    program family versions tau2_methods ci_methods i2_methods prediction_methods
#>    <chr>   <chr>  <chr>    <chr>        <chr>      <chr>      <chr>             
#>  1 metafor R      4.4      common, DL,… wald, hk,… "tau2"     "normal, t_k1, t_…
#>  2 meta    R      up to 8  common, DL,… wald, hk,… "q, tau2"  "normal, t_k1, t_…
#>  3 Stata … Stata  16 and … common, DL,… wald, hk,… "tau2"     "t_k2"            
#>  4 Stata … Stata  all      common, DL,… wald       "q, tau2"  "t_k2"            
#>  5 RevMan… RevMan 5        common, DL   wald       "q"        ""                
#>  6 RevMan… RevMan current  common, DL,… wald, hk   "tau2"     "normal, t_k1_hk" 
#>  7 CMA     CMA    3        common, DL   wald, t    ""         ""                
#>  8 SPSS    SPSS   28 and … DL, REML, M… hk, hk_tr… ""         ""                
#>  9 JASP    JASP   0.19 an… REML         hk         "tau2"     "t_k1_hk"         
#> 10 Meta-E… Meta-… 1        common, DL   hk         ""         ""                
#> # ℹ 3 more variables: complete <chr>, defaults <chr>, source <chr>
```
