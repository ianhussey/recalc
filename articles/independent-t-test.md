# Independent t-test: p and Cohen's d from M, SD and N

``` r

library(recalc)
```

## Overview

The package exposes three entry points for the independent-samples
*t*-test consistency check:

- **[`recalc_independent_t_p()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_p.md)**:
  *p*-value multiverse only.
- **[`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md)**:
  Cohen’s *d* / Hedges’ *g* and CI multiverse only.
- **[`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md)**:
  calls both and returns all the rows together.

Each function takes the reported summary statistics (M, SD, *N* per
group), the reporting precision (`m_digits`, `sd_digits`, and `p_digits`
/ `d_digits`), and a description of the rounding convention. The
functions iterate over the analytic choices the user does *not* know —
e.g. Student’s vs Welch’s *t*, alternative hypothesis, Hedges correction
variant, SE-of-*d* formula — and return the full range of *p* and *d*
values that any combination of those choices could have produced.

Like every `recalc_*()` check, they return a tibble with one row per
reported value: `reported`, the interval the reported value could have
come from given its rounding (`reported_lower`, `reported_upper`), the
range the multiverse can produce (`recalculated_lower`,
`recalculated_upper`) and a `consistent` flag. The full multiverse
(every combination of analytic choices, with unrounded and rounded
bounds) is attached to the result and can be pulled out with
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md).

## Recalculate p and d together

The most common workflow: a paper reports M, SD, *N*, a *p*-value, and a
Cohen’s *d* with 95% CI. Pass them all to
[`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md)
and read off whether the reported numbers are consistent with each
other.

``` r

res <- recalc_independent_t(
  # essential arguments: M / SD / N for the two groups and their reported precision
  m1        = 10.30,
  m2        = 8.71,
  sd1       = 3.12,
  sd2       = 2.80,
  n1        = 50,
  n2        = 48,
  m_digits  = 2,
  sd_digits = 2,
  # rounding mode used by the report. One of:
  #   "up_or_down" (default; half up or half down, same closed interval)
  #   "up", "down", "even", "trunc", "anti_trunc", "ceiling", "floor",
  #   "ceiling_or_floor" (see ?recalc_rounding)
  rounding  = "up_or_down",

  # ---- reported p-value (optional) -------------------------------------
  p          = 0.01,
  p_digits   = 2,
  p_op       = "lt",             # "eq", "lt", "le", "gt" or "ge"
  # The set of t-test variants and alternatives the original analyst could
  # plausibly have used. Pass NULL on p_methods to iterate over both
  # Student's pooled and Welch's. Pass a single string on alternative if
  # the paper reports which alternative was used (recommended — see note
  # in the validation simulation about why iterating over all three
  # alternatives produces intervals spanning [0, 1] and is undiagnostic).
  p_methods   = NULL,
  alternative = "two.sided",

  # ---- reported effect size (optional) ---------------------------------
  d           = 0.53,
  d_ci_lower  = 0.20,
  d_ci_upper  = 0.90,
  d_digits    = 2,
  # d-formula variants the original analyst could have used:
  #   "pooled_df"  — sp from df-weighted pooled variance (the usual default)
  #   "pooled_n"   — sp from N-weighted pooled variance
  #   "simple_avg" — sp = sqrt((sd1^2 + sd2^2)/2) (Cohen 1988 original)
  d_formulas        = NULL,         # NULL = all three
  # Hedges' small-sample correction:
  #   "none"   — plain Cohen's d
  #   "approx" — 1 - 3/(4*df - 1)  (standard small-sample approximation)
  #   "exact"  — gamma-based exact correction
  hedges_correction = NULL,         # NULL = all three
  # CI method:
  #   "wald_t"  — d ± qt(.975, df_pooled) × SE(d)
  #   "wald_z"  — d ± qnorm(.975)         × SE(d)
  #   "welch_t" — Wald with Welch df
  #   "nct"     — noncentral-t inversion
  ci_methods        = NULL,         # NULL = all four
  # SE-of-d formula (Wald methods only):
  #   "hedges_olkin"  — sqrt((n1+n2)/(n1*n2) + d^2/(2*(n1+n2)))
  #   "cumming"       — sqrt((n1+n2)/(n1*n2) + d^2/(2*(n1+n2-2)))
  #   "uncorrected"   — sqrt((n1+n2)/(n1*n2))   (drops the d^2 bias term)
  se_formulas       = NULL,         # NULL = all three
  conf_level        = 0.95,

  # ---- direction and the SE / SD confusion branch ----------------------
  direction               = "m1_minus_m2",   # or "m2_minus_m1", "both"
  include_se_sd_confusion = FALSE
)
```

### Reading the result

``` r

res
#> # A tibble: 5 × 7
#> # recalc:   2 of 5 reported values consistent, 3 inconsistent
#>   check                          reported reported_lower reported_upper recalculated_lower recalculated_upper consistent
#>   <chr>                             <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>     
#> 1 t-test: p                          0.01       -Inf              0.01             0.00871            0.00994 TRUE      
#> 2 t-test: d                          0.53          0.525          0.535            0.527              0.541   TRUE      
#> 3 t-test: d CI lower                 0.2           0.195          0.205            0.119              0.145   FALSE     
#> 4 t-test: d CI upper                 0.9           0.895          0.905            0.923              0.949   FALSE     
#> 5 t-test: d CI (both bounds fro…    NA             0.2            0.9             NA                 NA       FALSE
```

The reported *p* and *d* are consistent with the summary statistics, but
neither bound of the reported CI is: no combination of *d* formula,
Hedges correction, CI method and SE formula produces a lower bound of
.20 or an upper bound of .90 from these M, SD and N. The last row asks
the stricter question of whether one combination produces both bounds at
once.

The full multiverse is attached to the result.
`multiverse(res)$reproduced` is a one-row summary with the unrounded and
rounded bounds, and `multiverse(res)$ci_method_intervals` gives the CI
range for each combination of analytic choices:

``` r

multiverse(res)$ci_method_intervals
#>                                                   method ci_lower_min ci_lower_max ci_lower_min_rounded
#> 1               pooled_df|approx|m1_minus_m2|sd|nct|none    0.1260668    0.1343035                 0.13
#> 2         pooled_df|approx|m1_minus_m2|sd|wald_t|cumming    0.1191877    0.1274365                 0.12
#> 3    pooled_df|approx|m1_minus_m2|sd|wald_t|hedges_olkin    0.1193304    0.1275837                 0.12
#> 4     pooled_df|approx|m1_minus_m2|sd|wald_t|uncorrected    0.1262398    0.1347150                 0.13
#> 5         pooled_df|approx|m1_minus_m2|sd|wald_z|cumming    0.1243325    0.1325841                 0.12
#> 6    pooled_df|approx|m1_minus_m2|sd|wald_z|hedges_olkin    0.1244734    0.1327295                 0.12
#> 7     pooled_df|approx|m1_minus_m2|sd|wald_z|uncorrected    0.1312957    0.1397709                 0.13
#> 8        pooled_df|approx|m1_minus_m2|sd|welch_t|cumming    0.1191646    0.1274131                 0.12
#> 9   pooled_df|approx|m1_minus_m2|sd|welch_t|hedges_olkin    0.1193073    0.1275604                 0.12
#> 10   pooled_df|approx|m1_minus_m2|sd|welch_t|uncorrected    0.1262171    0.1346920                 0.13
#> 11               pooled_df|exact|m1_minus_m2|sd|nct|none    0.1260664    0.1343030                 0.13
#> 12         pooled_df|exact|m1_minus_m2|sd|wald_t|cumming    0.1191859    0.1274347                 0.12
#> 13    pooled_df|exact|m1_minus_m2|sd|wald_t|hedges_olkin    0.1193286    0.1275819                 0.12
#> 14     pooled_df|exact|m1_minus_m2|sd|wald_t|uncorrected    0.1262379    0.1347131                 0.13
#> 15         pooled_df|exact|m1_minus_m2|sd|wald_z|cumming    0.1243307    0.1325823                 0.12
#> 16    pooled_df|exact|m1_minus_m2|sd|wald_z|hedges_olkin    0.1244716    0.1327277                 0.12
#> 17     pooled_df|exact|m1_minus_m2|sd|wald_z|uncorrected    0.1312939    0.1397691                 0.13
#> 18        pooled_df|exact|m1_minus_m2|sd|welch_t|cumming    0.1191628    0.1274113                 0.12
#> 19   pooled_df|exact|m1_minus_m2|sd|welch_t|hedges_olkin    0.1193055    0.1275586                 0.12
#> 20    pooled_df|exact|m1_minus_m2|sd|welch_t|uncorrected    0.1262153    0.1346902                 0.13
#> 21                pooled_df|none|m1_minus_m2|sd|nct|none    0.1270621    0.1353638                 0.13
#> 22          pooled_df|none|m1_minus_m2|sd|wald_t|cumming    0.1232402    0.1315523                 0.12
#> 23     pooled_df|none|m1_minus_m2|sd|wald_t|hedges_olkin    0.1233851    0.1317019                 0.12
#> 24      pooled_df|none|m1_minus_m2|sd|wald_t|uncorrected    0.1304031    0.1389452                 0.13
#> 25          pooled_df|none|m1_minus_m2|sd|wald_z|cumming    0.1283864    0.1367014                 0.13
#> 26     pooled_df|none|m1_minus_m2|sd|wald_z|hedges_olkin    0.1285295    0.1368491                 0.13
#> 27      pooled_df|none|m1_minus_m2|sd|wald_z|uncorrected    0.1354590    0.1440011                 0.14
#> 28         pooled_df|none|m1_minus_m2|sd|welch_t|cumming    0.1232171    0.1315290                 0.12
#> 29    pooled_df|none|m1_minus_m2|sd|welch_t|hedges_olkin    0.1233620    0.1316785                 0.12
#> 30     pooled_df|none|m1_minus_m2|sd|welch_t|uncorrected    0.1303804    0.1389223                 0.13
#> 31               pooled_n|approx|m1_minus_m2|sd|nct|none    0.1260668    0.1343035                 0.13
#> 32         pooled_n|approx|m1_minus_m2|sd|wald_t|cumming    0.1191994    0.1274484                 0.12
#> 33    pooled_n|approx|m1_minus_m2|sd|wald_t|hedges_olkin    0.1193421    0.1275957                 0.12
#> 34     pooled_n|approx|m1_minus_m2|sd|wald_t|uncorrected    0.1262518    0.1347273                 0.13
#> 35         pooled_n|approx|m1_minus_m2|sd|wald_z|cumming    0.1243442    0.1325961                 0.12
#> 36    pooled_n|approx|m1_minus_m2|sd|wald_z|hedges_olkin    0.1244851    0.1327415                 0.12
#> 37     pooled_n|approx|m1_minus_m2|sd|wald_z|uncorrected    0.1313077    0.1397832                 0.13
#> 38        pooled_n|approx|m1_minus_m2|sd|welch_t|cumming    0.1191763    0.1274250                 0.12
#> 39   pooled_n|approx|m1_minus_m2|sd|welch_t|hedges_olkin    0.1193190    0.1275723                 0.12
#> 40    pooled_n|approx|m1_minus_m2|sd|welch_t|uncorrected    0.1262291    0.1347043                 0.13
#> 41                pooled_n|exact|m1_minus_m2|sd|nct|none    0.1260664    0.1343030                 0.13
#> 42          pooled_n|exact|m1_minus_m2|sd|wald_t|cumming    0.1191976    0.1274466                 0.12
#> 43     pooled_n|exact|m1_minus_m2|sd|wald_t|hedges_olkin    0.1193403    0.1275939                 0.12
#> 44      pooled_n|exact|m1_minus_m2|sd|wald_t|uncorrected    0.1262500    0.1347254                 0.13
#> 45          pooled_n|exact|m1_minus_m2|sd|wald_z|cumming    0.1243425    0.1325943                 0.12
#> 46     pooled_n|exact|m1_minus_m2|sd|wald_z|hedges_olkin    0.1244834    0.1327397                 0.12
#> 47      pooled_n|exact|m1_minus_m2|sd|wald_z|uncorrected    0.1313059    0.1397813                 0.13
#> 48         pooled_n|exact|m1_minus_m2|sd|welch_t|cumming    0.1191746    0.1274233                 0.12
#> 49    pooled_n|exact|m1_minus_m2|sd|welch_t|hedges_olkin    0.1193173    0.1275705                 0.12
#> 50     pooled_n|exact|m1_minus_m2|sd|welch_t|uncorrected    0.1262273    0.1347025                 0.13
#> 51                 pooled_n|none|m1_minus_m2|sd|nct|none    0.1270621    0.1353638                 0.13
#> 52           pooled_n|none|m1_minus_m2|sd|wald_t|cumming    0.1232520    0.1315644                 0.12
#> 53      pooled_n|none|m1_minus_m2|sd|wald_t|hedges_olkin    0.1233969    0.1317139                 0.12
#> 54       pooled_n|none|m1_minus_m2|sd|wald_t|uncorrected    0.1304152    0.1389576                 0.13
#> 55           pooled_n|none|m1_minus_m2|sd|wald_z|cumming    0.1283982    0.1367135                 0.13
#> 56      pooled_n|none|m1_minus_m2|sd|wald_z|hedges_olkin    0.1285413    0.1368611                 0.13
#> 57       pooled_n|none|m1_minus_m2|sd|wald_z|uncorrected    0.1354711    0.1440135                 0.14
#> 58          pooled_n|none|m1_minus_m2|sd|welch_t|cumming    0.1232289    0.1315410                 0.12
#> 59     pooled_n|none|m1_minus_m2|sd|welch_t|hedges_olkin    0.1233738    0.1316906                 0.12
#> 60      pooled_n|none|m1_minus_m2|sd|welch_t|uncorrected    0.1303925    0.1389346                 0.13
#> 61             simple_avg|approx|m1_minus_m2|sd|nct|none    0.1260668    0.1343035                 0.13
#> 62       simple_avg|approx|m1_minus_m2|sd|wald_t|cumming    0.1197628    0.1280226                 0.12
#> 63  simple_avg|approx|m1_minus_m2|sd|wald_t|hedges_olkin    0.1199058    0.1281701                 0.12
#> 64   simple_avg|approx|m1_minus_m2|sd|wald_t|uncorrected    0.1268306    0.1353173                 0.13
#> 65       simple_avg|approx|m1_minus_m2|sd|wald_z|cumming    0.1249078    0.1331704                 0.12
#> 66  simple_avg|approx|m1_minus_m2|sd|wald_z|hedges_olkin    0.1250491    0.1333161                 0.13
#> 67   simple_avg|approx|m1_minus_m2|sd|wald_z|uncorrected    0.1318865    0.1403732                 0.13
#> 68      simple_avg|approx|m1_minus_m2|sd|welch_t|cumming    0.1197397    0.1279992                 0.12
#> 69 simple_avg|approx|m1_minus_m2|sd|welch_t|hedges_olkin    0.1198828    0.1281468                 0.12
#> 70  simple_avg|approx|m1_minus_m2|sd|welch_t|uncorrected    0.1268079    0.1352944                 0.13
#> 71              simple_avg|exact|m1_minus_m2|sd|nct|none    0.1260664    0.1343030                 0.13
#> 72        simple_avg|exact|m1_minus_m2|sd|wald_t|cumming    0.1197611    0.1280208                 0.12
#> 73   simple_avg|exact|m1_minus_m2|sd|wald_t|hedges_olkin    0.1199041    0.1281683                 0.12
#> 74    simple_avg|exact|m1_minus_m2|sd|wald_t|uncorrected    0.1268287    0.1353155                 0.13
#> 75        simple_avg|exact|m1_minus_m2|sd|wald_z|cumming    0.1249061    0.1331686                 0.12
#> 76   simple_avg|exact|m1_minus_m2|sd|wald_z|hedges_olkin    0.1250473    0.1333143                 0.13
#> 77    simple_avg|exact|m1_minus_m2|sd|wald_z|uncorrected    0.1318847    0.1403714                 0.13
#> 78       simple_avg|exact|m1_minus_m2|sd|welch_t|cumming    0.1197380    0.1279974                 0.12
#> 79  simple_avg|exact|m1_minus_m2|sd|welch_t|hedges_olkin    0.1198810    0.1281450                 0.12
#> 80   simple_avg|exact|m1_minus_m2|sd|welch_t|uncorrected    0.1268061    0.1352925                 0.13
#> 81               simple_avg|none|m1_minus_m2|sd|nct|none    0.1270621    0.1353638                 0.13
#> 82         simple_avg|none|m1_minus_m2|sd|wald_t|cumming    0.1238197    0.1321429                 0.12
#> 83    simple_avg|none|m1_minus_m2|sd|wald_t|hedges_olkin    0.1239650    0.1322928                 0.12
#> 84     simple_avg|none|m1_minus_m2|sd|wald_t|uncorrected    0.1309985    0.1395523                 0.13
#> 85         simple_avg|none|m1_minus_m2|sd|wald_z|cumming    0.1289661    0.1372922                 0.13
#> 86    simple_avg|none|m1_minus_m2|sd|wald_z|hedges_olkin    0.1291096    0.1374402                 0.13
#> 87     simple_avg|none|m1_minus_m2|sd|wald_z|uncorrected    0.1360544    0.1446082                 0.14
#> 88        simple_avg|none|m1_minus_m2|sd|welch_t|cumming    0.1237966    0.1321196                 0.12
#> 89   simple_avg|none|m1_minus_m2|sd|welch_t|hedges_olkin    0.1239419    0.1322694                 0.12
#> 90    simple_avg|none|m1_minus_m2|sd|welch_t|uncorrected    0.1309758    0.1395293                 0.13
#>    ci_lower_max_rounded ci_upper_min ci_upper_max ci_upper_min_rounded ci_upper_max_rounded ci_lower_inbounds
#> 1                  0.13    0.9259812    0.9346522                 0.93                 0.93             FALSE
#> 2                  0.13    0.9355137    0.9442154                 0.94                 0.94             FALSE
#> 3                  0.13    0.9353710    0.9440681                 0.94                 0.94             FALSE
#> 4                  0.13    0.9284616    0.9369368                 0.93                 0.94             FALSE
#> 5                  0.13    0.9303689    0.9390677                 0.93                 0.94             FALSE
#> 6                  0.13    0.9302280    0.9389223                 0.93                 0.94             FALSE
#> 7                  0.14    0.9234057    0.9318809                 0.92                 0.93             FALSE
#> 8                  0.13    0.9355368    0.9442387                 0.94                 0.94             FALSE
#> 9                  0.13    0.9353941    0.9440915                 0.94                 0.94             FALSE
#> 10                 0.13    0.9284843    0.9369598                 0.93                 0.94             FALSE
#> 11                 0.13    0.9259781    0.9346490                 0.93                 0.93             FALSE
#> 12                 0.13    0.9355118    0.9442135                 0.94                 0.94             FALSE
#> 13                 0.13    0.9353691    0.9440662                 0.94                 0.94             FALSE
#> 14                 0.13    0.9284598    0.9369350                 0.93                 0.94             FALSE
#> 15                 0.13    0.9303670    0.9390658                 0.93                 0.94             FALSE
#> 16                 0.13    0.9302261    0.9389204                 0.93                 0.94             FALSE
#> 17                 0.14    0.9234039    0.9318791                 0.92                 0.93             FALSE
#> 18                 0.13    0.9355349    0.9442368                 0.94                 0.94             FALSE
#> 19                 0.13    0.9353922    0.9440896                 0.94                 0.94             FALSE
#> 20                 0.13    0.9284825    0.9369579                 0.93                 0.94             FALSE
#> 21                 0.14    0.9332916    0.9420310                 0.93                 0.94             FALSE
#> 22                 0.13    0.9397878    0.9485599                 0.94                 0.95             FALSE
#> 23                 0.13    0.9396429    0.9484104                 0.94                 0.95             FALSE
#> 24                 0.14    0.9326249    0.9411671                 0.93                 0.94             FALSE
#> 25                 0.14    0.9346416    0.9434108                 0.93                 0.94             FALSE
#> 26                 0.14    0.9344985    0.9432631                 0.93                 0.94             FALSE
#> 27                 0.14    0.9275690    0.9361111                 0.93                 0.94             FALSE
#> 28                 0.13    0.9398109    0.9485833                 0.94                 0.95             FALSE
#> 29                 0.13    0.9396659    0.9484337                 0.94                 0.95             FALSE
#> 30                 0.14    0.9326476    0.9411900                 0.93                 0.94             FALSE
#> 31                 0.13    0.9259812    0.9346522                 0.93                 0.93             FALSE
#> 32                 0.13    0.9355260    0.9442280                 0.94                 0.94             FALSE
#> 33                 0.13    0.9353833    0.9440807                 0.94                 0.94             FALSE
#> 34                 0.13    0.9284737    0.9369491                 0.93                 0.94             FALSE
#> 35                 0.13    0.9303812    0.9390803                 0.93                 0.94             FALSE
#> 36                 0.13    0.9302403    0.9389349                 0.93                 0.94             FALSE
#> 37                 0.14    0.9234177    0.9318932                 0.92                 0.93             FALSE
#> 38                 0.13    0.9355491    0.9442513                 0.94                 0.94             FALSE
#> 39                 0.13    0.9354064    0.9441041                 0.94                 0.94             FALSE
#> 40                 0.13    0.9284963    0.9369721                 0.93                 0.94             FALSE
#> 41                 0.13    0.9259781    0.9346490                 0.93                 0.93             FALSE
#> 42                 0.13    0.9355242    0.9442261                 0.94                 0.94             FALSE
#> 43                 0.13    0.9353815    0.9440788                 0.94                 0.94             FALSE
#> 44                 0.13    0.9284718    0.9369473                 0.93                 0.94             FALSE
#> 45                 0.13    0.9303794    0.9390784                 0.93                 0.94             FALSE
#> 46                 0.13    0.9302385    0.9389330                 0.93                 0.94             FALSE
#> 47                 0.14    0.9234159    0.9318914                 0.92                 0.93             FALSE
#> 48                 0.13    0.9355473    0.9442494                 0.94                 0.94             FALSE
#> 49                 0.13    0.9354046    0.9441022                 0.94                 0.94             FALSE
#> 50                 0.13    0.9284945    0.9369702                 0.93                 0.94             FALSE
#> 51                 0.14    0.9332916    0.9420310                 0.93                 0.94             FALSE
#> 52                 0.13    0.9398002    0.9485726                 0.94                 0.95             FALSE
#> 53                 0.13    0.9396553    0.9484231                 0.94                 0.95             FALSE
#> 54                 0.14    0.9326370    0.9411794                 0.93                 0.94             FALSE
#> 55                 0.14    0.9346540    0.9434235                 0.93                 0.94             FALSE
#> 56                 0.14    0.9345109    0.9432758                 0.93                 0.94             FALSE
#> 57                 0.14    0.9275811    0.9361235                 0.93                 0.94             FALSE
#> 58                 0.13    0.9398233    0.9485960                 0.94                 0.95             FALSE
#> 59                 0.13    0.9396784    0.9484464                 0.94                 0.95             FALSE
#> 60                 0.14    0.9326597    0.9412024                 0.93                 0.94             FALSE
#> 61                 0.13    0.9259812    0.9346522                 0.93                 0.93             FALSE
#> 62                 0.13    0.9361202    0.9448339                 0.94                 0.94             FALSE
#> 63                 0.13    0.9359772    0.9446863                 0.94                 0.94             FALSE
#> 64                 0.14    0.9290524    0.9375392                 0.93                 0.94             FALSE
#> 65                 0.13    0.9309752    0.9396860                 0.93                 0.94             FALSE
#> 66                 0.13    0.9308339    0.9395403                 0.93                 0.94             FALSE
#> 67                 0.14    0.9239965    0.9324832                 0.92                 0.93             FALSE
#> 68                 0.13    0.9361433    0.9448573                 0.94                 0.94             FALSE
#> 69                 0.13    0.9360002    0.9447097                 0.94                 0.94             FALSE
#> 70                 0.14    0.9290751    0.9375621                 0.93                 0.94             FALSE
#> 71                 0.13    0.9259781    0.9346490                 0.93                 0.93             FALSE
#> 72                 0.13    0.9361183    0.9448320                 0.94                 0.94             FALSE
#> 73                 0.13    0.9359753    0.9446845                 0.94                 0.94             FALSE
#> 74                 0.14    0.9290506    0.9375373                 0.93                 0.94             FALSE
#> 75                 0.13    0.9309733    0.9396842                 0.93                 0.94             FALSE
#> 76                 0.13    0.9308321    0.9395384                 0.93                 0.94             FALSE
#> 77                 0.14    0.9239947    0.9324814                 0.92                 0.93             FALSE
#> 78                 0.13    0.9361414    0.9448554                 0.94                 0.94             FALSE
#> 79                 0.13    0.9359984    0.9447078                 0.94                 0.94             FALSE
#> 80                 0.14    0.9290733    0.9375603                 0.93                 0.94             FALSE
#> 81                 0.14    0.9332916    0.9420310                 0.93                 0.94             FALSE
#> 82                 0.13    0.9403992    0.9491835                 0.94                 0.95             FALSE
#> 83                 0.13    0.9402539    0.9490336                 0.94                 0.95             FALSE
#> 84                 0.14    0.9332204    0.9417741                 0.93                 0.94             FALSE
#> 85                 0.14    0.9352528    0.9440341                 0.94                 0.94             FALSE
#> 86                 0.14    0.9351094    0.9438862                 0.94                 0.94             FALSE
#> 87                 0.14    0.9281645    0.9367182                 0.93                 0.94             FALSE
#> 88                 0.13    0.9404223    0.9492068                 0.94                 0.95             FALSE
#> 89                 0.13    0.9402770    0.9490570                 0.94                 0.95             FALSE
#> 90                 0.14    0.9332431    0.9417971                 0.93                 0.94             FALSE
#>    ci_upper_inbounds ci_inbounds
#> 1              FALSE       FALSE
#> 2              FALSE       FALSE
#> 3              FALSE       FALSE
#> 4              FALSE       FALSE
#> 5              FALSE       FALSE
#> 6              FALSE       FALSE
#> 7              FALSE       FALSE
#> 8              FALSE       FALSE
#> 9              FALSE       FALSE
#> 10             FALSE       FALSE
#> 11             FALSE       FALSE
#> 12             FALSE       FALSE
#> 13             FALSE       FALSE
#> 14             FALSE       FALSE
#> 15             FALSE       FALSE
#> 16             FALSE       FALSE
#> 17             FALSE       FALSE
#> 18             FALSE       FALSE
#> 19             FALSE       FALSE
#> 20             FALSE       FALSE
#> 21             FALSE       FALSE
#> 22             FALSE       FALSE
#> 23             FALSE       FALSE
#> 24             FALSE       FALSE
#> 25             FALSE       FALSE
#> 26             FALSE       FALSE
#> 27             FALSE       FALSE
#> 28             FALSE       FALSE
#> 29             FALSE       FALSE
#> 30             FALSE       FALSE
#> 31             FALSE       FALSE
#> 32             FALSE       FALSE
#> 33             FALSE       FALSE
#> 34             FALSE       FALSE
#> 35             FALSE       FALSE
#> 36             FALSE       FALSE
#> 37             FALSE       FALSE
#> 38             FALSE       FALSE
#> 39             FALSE       FALSE
#> 40             FALSE       FALSE
#> 41             FALSE       FALSE
#> 42             FALSE       FALSE
#> 43             FALSE       FALSE
#> 44             FALSE       FALSE
#> 45             FALSE       FALSE
#> 46             FALSE       FALSE
#> 47             FALSE       FALSE
#> 48             FALSE       FALSE
#> 49             FALSE       FALSE
#> 50             FALSE       FALSE
#> 51             FALSE       FALSE
#> 52             FALSE       FALSE
#> 53             FALSE       FALSE
#> 54             FALSE       FALSE
#> 55             FALSE       FALSE
#> 56             FALSE       FALSE
#> 57             FALSE       FALSE
#> 58             FALSE       FALSE
#> 59             FALSE       FALSE
#> 60             FALSE       FALSE
#> 61             FALSE       FALSE
#> 62             FALSE       FALSE
#> 63             FALSE       FALSE
#> 64             FALSE       FALSE
#> 65             FALSE       FALSE
#> 66             FALSE       FALSE
#> 67             FALSE       FALSE
#> 68             FALSE       FALSE
#> 69             FALSE       FALSE
#> 70             FALSE       FALSE
#> 71             FALSE       FALSE
#> 72             FALSE       FALSE
#> 73             FALSE       FALSE
#> 74             FALSE       FALSE
#> 75             FALSE       FALSE
#> 76             FALSE       FALSE
#> 77             FALSE       FALSE
#> 78             FALSE       FALSE
#> 79             FALSE       FALSE
#> 80             FALSE       FALSE
#> 81             FALSE       FALSE
#> 82             FALSE       FALSE
#> 83             FALSE       FALSE
#> 84             FALSE       FALSE
#> 85             FALSE       FALSE
#> 86             FALSE       FALSE
#> 87             FALSE       FALSE
#> 88             FALSE       FALSE
#> 89             FALSE       FALSE
#> 90             FALSE       FALSE
```

### Multiverse of *p*-values

``` r

plot_multiverse_p(res)
```

![](independent-t-test_files/figure-html/unnamed-chunk-5-1.png)

### Multiverse of *d* and 95% CIs

``` r

plot_multiverse_d(res)
```

![](independent-t-test_files/figure-html/unnamed-chunk-6-1.png)

## Use only the *p*-value check

If you only have a reported *p* (or only care about *p*), use the
focused entry point. It avoids enumerating the (often much larger)
*d*-multiverse and gives you a smaller result list.

``` r

res_p <- recalc_independent_t_p(
  m1 = 10.30, m2 = 8.71, sd1 = 3.12, sd2 = 2.80, n1 = 50, n2 = 48,
  m_digits = 2, sd_digits = 2,
  p = 0.01, p_digits = 2, p_op = "lt",
  rounding     = "up_or_down",
  p_methods    = NULL,            # both Student's and Welch's
  alternative  = "two.sided"      # what the paper says
)

res_p
#> # A tibble: 1 × 7
#> # recalc:   1 of 1 reported value consistent
#>   check     reported reported_lower reported_upper recalculated_lower recalculated_upper consistent
#>   <chr>        <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>     
#> 1 t-test: p     0.01           -Inf           0.01            0.00871            0.00994 TRUE
```

## Use only the *d* check

Symmetrically, when the paper reports an effect size but no *p*, or you
only care about whether the reported *d* is in the SMD multiverse.

``` r

res_d <- recalc_independent_t_d(
  m1 = 10.30, m2 = 8.71, sd1 = 3.12, sd2 = 2.80, n1 = 50, n2 = 48,
  m_digits = 2, sd_digits = 2,
  d = 0.53, d_ci_lower = 0.20, d_ci_upper = 0.90, d_digits = 2,
  rounding          = "up_or_down",
  d_formulas        = NULL,
  hedges_correction = NULL,
  ci_methods        = NULL,
  se_formulas       = NULL,
  conf_level        = 0.95,
  direction         = "m1_minus_m2"
)

res_d
#> # A tibble: 4 × 7
#> # recalc:   1 of 4 reported values consistent, 3 inconsistent
#>   check                          reported reported_lower reported_upper recalculated_lower recalculated_upper consistent
#>   <chr>                             <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>     
#> 1 t-test: d                          0.53          0.525          0.535              0.527              0.541 TRUE      
#> 2 t-test: d CI lower                 0.2           0.195          0.205              0.119              0.145 FALSE     
#> 3 t-test: d CI upper                 0.9           0.895          0.905              0.923              0.949 FALSE     
#> 4 t-test: d CI (both bounds fro…    NA             0.2            0.9               NA                 NA     FALSE
```

## Narrowing the multiverse

Each axis the user knows from the report can be passed as a single
string to tighten the interval. For example, if the paper explicitly
says it used a Welch *t*-test, two-sided, with half-up rounding
throughout:

``` r

res_narrow <- recalc_independent_t_p(
  m1 = 10.30, m2 = 8.71, sd1 = 3.12, sd2 = 2.80, n1 = 50, n2 = 48,
  m_digits = 2, sd_digits = 2,
  p = 0.01, p_digits = 2, p_op = "lt",
  rounding    = "up",        # the actual reporting convention
  p_methods   = "welch_t",        # the actual test used
  alternative = "two.sided"       # the actual alternative
)

res_narrow
#> # A tibble: 1 × 7
#> # recalc:   1 of 1 reported value consistent
#>   check     reported reported_lower reported_upper recalculated_lower recalculated_upper consistent
#>   <chr>        <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>     
#> 1 t-test: p     0.01           -Inf           0.01            0.00871            0.00979 TRUE
```

Each constraint narrows the multiverse and makes any inconsistency
easier to detect; conversely, when the report doesn’t disclose one of
these choices, leaving the corresponding argument at its default (or
`NULL`) widens the interval to cover all of the choices the analyst
could have made.

## Notes on rounding modes

`rounding = "up_or_down"` (the default) covers the symmetric half-up /
half-down / half-to-even interval (`[value − ½ULP, value + ½ULP]`),
which is what most journals use. If the report instead **truncates**
(e.g. `M = 3.1` for an actual mean of 3.18), pass `rounding = "trunc"`
explicitly — `"up_or_down"` does not cover truncated reports and will
produce false-positive inconsistency flags on them. See the validation
simulation for a quantitative breakdown.

## Direction of effect and SE / SD confusion

The package exposes two further axes that are not enabled by default:

- `direction = "both"` iterates over M1 − M2 and M2 − M1, useful when
  the report’s sign convention is unclear.
- `include_se_sd_confusion = TRUE` adds a branch where the reported
  “SDs” are reinterpreted as misreported SEs (`SD = SE × sqrt(n)`). This
  is a known reporting error in some literatures; enabling the branch
  lets you check whether the reported numbers become consistent under
  that interpretation.

Both widen the multiverse and should only be enabled when you have
specific reason to consider them.
