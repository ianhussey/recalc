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
  #   NULL (default; "up_or_down", then "trunc" for a value that does not fit)
  #   "up_or_down" (half up or half down, same closed interval)
  #   "up", "down", "even", "trunc", "anti_trunc", "ceiling", "floor",
  #   "ceiling_or_floor" (see ?recalc_rounding)
  rounding  = NULL,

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
  #   "exact_unequal" — the same, with the unequal-variance df (effectsize)
  hedges_correction = NULL,         # NULL = all of them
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
  se_formulas       = NULL,         # NULL = all of them
  conf_level        = 0.95,

  # ---- direction and the SDs read as SEs -------------------------------
  # NULL = M1 - M2, or the opposite sign if only that fits;
  # "m1_minus_m2", "m2_minus_m1" or "both" to set it yourself
  direction               = NULL,
  include_se_sd_confusion = NULL   # NULL = only when nothing else fits
)
```

### Reading the result

``` r

res
#> # A tibble: 6 × 11
#> # recalc:   4 of 6 reported values consistent (1 only with a niche choice), 2 inconsistent
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 t-test: p       0.01       -Inf              0.01             0.00871            0.00994 TRUE       consis… Welch's t…
#> 2 t-test: d       0.53          0.525          0.535            0.498              0.572   TRUE       consis… pooled SD…
#> 3 t-test: d …     0.2           0.195          0.205            0.0943             0.168   FALSE      incons… NA        
#> 4 t-test: d …     0.9           0.895          0.905            0.878              1.00    TRUE       consis… Glass's d…
#> 5 t-test: d …    NA             0.2            0.9             NA                 NA       FALSE      incons… NA        
#> 6 t-test: p,…    NA            NA             NA               NA                 NA       TRUE       consis… NA        
#> # ℹ 2 more variables: last_digits_off <dbl>, significance <chr>
```

The reported *p* and *d* are consistent with the summary statistics, but
the reported CI is not: no combination of *d* formula, Hedges
correction, CI method and SE formula produces a lower bound of .20 from
these M, SD and N. The upper bound of .90 can be reached, but only by a
choice that common statistics packages do not make, so its `verdict` is
“consistent but niche choices” and `matched_by` names the choice. The
last row asks the stricter question of whether one combination produces
both bounds at once.

The full multiverse is attached to the result.
`multiverse(res)$reproduced` is a one-row summary with the unrounded and
rounded bounds, and `multiverse(res)$ci_method_intervals` gives the CI
range for each combination of analytic choices:

``` r

multiverse(res)$ci_method_intervals
#>                                                       method ci_lower_min ci_lower_max ci_lower_min_rounded
#> 1                      from_t|approx|m1_minus_m2|sd|nct|none   0.13127266    0.1395847                 0.13
#> 2           from_t|approx|m1_minus_m2|sd|wald_t|hedges_olkin   0.12454455    0.1328795                 0.12
#> 3         from_t|approx|m1_minus_m2|sd|wald_t|hedges_olkin_j   0.12774163    0.1360783                 0.13
#> 4           from_t|approx|m1_minus_m2|sd|wald_z|hedges_olkin   0.12968933    0.1380271                 0.13
#> 5         from_t|approx|m1_minus_m2|sd|wald_z|hedges_olkin_j   0.13284611    0.1411856                 0.13
#> 6                       from_t|exact|m1_minus_m2|sd|nct|none   0.13127220    0.1395842                 0.13
#> 7            from_t|exact|m1_minus_m2|sd|wald_t|hedges_olkin   0.12454277    0.1328777                 0.12
#> 8          from_t|exact|m1_minus_m2|sd|wald_t|hedges_olkin_j   0.12774124    0.1360779                 0.13
#> 9            from_t|exact|m1_minus_m2|sd|wald_z|hedges_olkin   0.12968754    0.1380253                 0.13
#> 10         from_t|exact|m1_minus_m2|sd|wald_z|hedges_olkin_j   0.13284570    0.1411852                 0.13
#> 11                       from_t|none|m1_minus_m2|sd|nct|none   0.13230902    0.1406867                 0.13
#> 12            from_t|none|m1_minus_m2|sd|wald_t|hedges_olkin   0.12863936    0.1370383                 0.13
#> 13            from_t|none|m1_minus_m2|sd|wald_z|hedges_olkin   0.13378553    0.1421874                 0.13
#> 14          glass_sd1|approx|m1_minus_m2|sd|nct_unequal|none   0.11248848    0.1200308                 0.11
#> 15                  glass_sd1|approx|m1_minus_m2|sd|nct|none   0.10108306    0.1088432                 0.10
#> 16       glass_sd1|approx|m1_minus_m2|sd|wald_t|hedges_olkin   0.09427166    0.1020532                 0.09
#> 17     glass_sd1|approx|m1_minus_m2|sd|wald_t|hedges_olkin_j   0.09746253    0.1052457                 0.10
#> 18       glass_sd1|approx|m1_minus_m2|sd|wald_z|hedges_olkin   0.09940645    0.1071905                 0.10
#> 19     glass_sd1|approx|m1_minus_m2|sd|wald_z|hedges_olkin_j   0.10255710    0.1103427                 0.10
#> 20   glass_sd1|exact_unequal|m1_minus_m2|sd|nct_unequal|none   0.11248697    0.1200292                 0.11
#> 21           glass_sd1|exact|m1_minus_m2|sd|nct_unequal|none   0.11248697    0.1200292                 0.11
#> 22                   glass_sd1|exact|m1_minus_m2|sd|nct|none   0.10108271    0.1088428                 0.10
#> 23        glass_sd1|exact|m1_minus_m2|sd|wald_t|hedges_olkin   0.09426997    0.1020515                 0.09
#> 24      glass_sd1|exact|m1_minus_m2|sd|wald_t|hedges_olkin_j   0.09746224    0.1052453                 0.10
#> 25        glass_sd1|exact|m1_minus_m2|sd|wald_z|hedges_olkin   0.09940476    0.1071888                 0.10
#> 26      glass_sd1|exact|m1_minus_m2|sd|wald_z|hedges_olkin_j   0.10255679    0.1103424                 0.10
#> 27            glass_sd1|none|m1_minus_m2|sd|nct_unequal|none   0.11424611    0.1219063                 0.11
#> 28                    glass_sd1|none|m1_minus_m2|sd|nct|none   0.10188108    0.1097025                 0.10
#> 29         glass_sd1|none|m1_minus_m2|sd|wald_t|hedges_olkin   0.09813356    0.1059750                 0.10
#> 30         glass_sd1|none|m1_minus_m2|sd|wald_z|hedges_olkin   0.10326959    0.1111136                 0.10
#> 31          glass_sd2|approx|m1_minus_m2|sd|nct_unequal|none   0.12453883    0.1329650                 0.12
#> 32                  glass_sd2|approx|m1_minus_m2|sd|nct|none   0.15666318    0.1654861                 0.16
#> 33       glass_sd2|approx|m1_minus_m2|sd|wald_t|hedges_olkin   0.15000497    0.1588521                 0.15
#> 34     glass_sd2|approx|m1_minus_m2|sd|wald_t|hedges_olkin_j   0.15320755    0.1620566                 0.15
#> 35       glass_sd2|approx|m1_minus_m2|sd|wald_z|hedges_olkin   0.15515860    0.1640089                 0.16
#> 36     glass_sd2|approx|m1_minus_m2|sd|wald_z|hedges_olkin_j   0.15832081    0.1671731                 0.16
#> 37   glass_sd2|exact_unequal|m1_minus_m2|sd|nct_unequal|none   0.12453702    0.1329630                 0.12
#> 38           glass_sd2|exact|m1_minus_m2|sd|nct_unequal|none   0.12453702    0.1329630                 0.12
#> 39                   glass_sd2|exact|m1_minus_m2|sd|nct|none   0.15666264    0.1654855                 0.16
#> 40        glass_sd2|exact|m1_minus_m2|sd|wald_t|hedges_olkin   0.15000309    0.1588502                 0.15
#> 41      glass_sd2|exact|m1_minus_m2|sd|wald_t|hedges_olkin_j   0.15320707    0.1620561                 0.15
#> 42        glass_sd2|exact|m1_minus_m2|sd|wald_z|hedges_olkin   0.15515673    0.1640070                 0.16
#> 43      glass_sd2|exact|m1_minus_m2|sd|wald_z|hedges_olkin_j   0.15832032    0.1671725                 0.16
#> 44            glass_sd2|none|m1_minus_m2|sd|nct_unequal|none   0.12656936    0.1351329                 0.13
#> 45                    glass_sd2|none|m1_minus_m2|sd|nct|none   0.15790000    0.1667925                 0.16
#> 46         glass_sd2|none|m1_minus_m2|sd|wald_t|hedges_olkin   0.15429538    0.1632104                 0.15
#> 47         glass_sd2|none|m1_minus_m2|sd|wald_z|hedges_olkin   0.15945055    0.1683688                 0.16
#> 48                  n_divisor|approx|m1_minus_m2|sd|nct|none   0.13138042    0.1396941                 0.13
#> 49       n_divisor|approx|m1_minus_m2|sd|wald_t|hedges_olkin   0.12465261    0.1329892                 0.12
#> 50     n_divisor|approx|m1_minus_m2|sd|wald_t|hedges_olkin_j   0.12784971    0.1361881                 0.13
#> 51       n_divisor|approx|m1_minus_m2|sd|wald_z|hedges_olkin   0.12979742    0.1381369                 0.13
#> 52     n_divisor|approx|m1_minus_m2|sd|wald_z|hedges_olkin_j   0.13295422    0.1412954                 0.13
#> 53                   n_divisor|exact|m1_minus_m2|sd|nct|none   0.13137996    0.1396936                 0.13
#> 54        n_divisor|exact|m1_minus_m2|sd|wald_t|hedges_olkin   0.12465082    0.1329874                 0.12
#> 55      n_divisor|exact|m1_minus_m2|sd|wald_t|hedges_olkin_j   0.12784932    0.1361877                 0.13
#> 56        n_divisor|exact|m1_minus_m2|sd|wald_z|hedges_olkin   0.12979564    0.1381351                 0.13
#> 57      n_divisor|exact|m1_minus_m2|sd|wald_z|hedges_olkin_j   0.13295381    0.1412950                 0.13
#> 58                    n_divisor|none|m1_minus_m2|sd|nct|none   0.13241763    0.1407970                 0.13
#> 59         n_divisor|none|m1_minus_m2|sd|wald_t|hedges_olkin   0.12874824    0.1371489                 0.13
#> 60         n_divisor|none|m1_minus_m2|sd|wald_z|hedges_olkin   0.13389445    0.1422980                 0.13
#> 61                  pooled_df|approx|m1_minus_m2|sd|nct|none   0.12607283    0.1343035                 0.13
#> 62            pooled_df|approx|m1_minus_m2|sd|wald_t|cumming   0.11918769    0.1274365                 0.12
#> 63       pooled_df|approx|m1_minus_m2|sd|wald_t|hedges_olkin   0.11933039    0.1275837                 0.12
#> 64     pooled_df|approx|m1_minus_m2|sd|wald_t|hedges_olkin_j   0.12252637    0.1307814                 0.12
#> 65        pooled_df|approx|m1_minus_m2|sd|wald_t|uncorrected   0.12623976    0.1347150                 0.13
#> 66            pooled_df|approx|m1_minus_m2|sd|wald_z|cumming   0.12433250    0.1325841                 0.12
#> 67       pooled_df|approx|m1_minus_m2|sd|wald_z|hedges_olkin   0.12447341    0.1327295                 0.12
#> 68     pooled_df|approx|m1_minus_m2|sd|wald_z|hedges_olkin_j   0.12762910    0.1358869                 0.13
#> 69        pooled_df|approx|m1_minus_m2|sd|wald_z|uncorrected   0.13129568    0.1397709                 0.13
#> 70           pooled_df|approx|m1_minus_m2|sd|welch_t|cumming   0.11916460    0.1274131                 0.12
#> 71      pooled_df|approx|m1_minus_m2|sd|welch_t|hedges_olkin   0.11930731    0.1275604                 0.12
#> 72    pooled_df|approx|m1_minus_m2|sd|welch_t|hedges_olkin_j   0.12250347    0.1307583                 0.12
#> 73       pooled_df|approx|m1_minus_m2|sd|welch_t|uncorrected   0.12621707    0.1346920                 0.13
#> 74                   pooled_df|exact|m1_minus_m2|sd|nct|none   0.12607239    0.1343030                 0.13
#> 75             pooled_df|exact|m1_minus_m2|sd|wald_t|cumming   0.11918592    0.1274347                 0.12
#> 76        pooled_df|exact|m1_minus_m2|sd|wald_t|hedges_olkin   0.11932862    0.1275819                 0.12
#> 77      pooled_df|exact|m1_minus_m2|sd|wald_t|hedges_olkin_j   0.12252600    0.1307810                 0.12
#> 78         pooled_df|exact|m1_minus_m2|sd|wald_t|uncorrected   0.12623794    0.1347131                 0.13
#> 79             pooled_df|exact|m1_minus_m2|sd|wald_z|cumming   0.12433073    0.1325823                 0.12
#> 80        pooled_df|exact|m1_minus_m2|sd|wald_z|hedges_olkin   0.12447164    0.1327277                 0.12
#> 81      pooled_df|exact|m1_minus_m2|sd|wald_z|hedges_olkin_j   0.12762871    0.1358865                 0.13
#> 82         pooled_df|exact|m1_minus_m2|sd|wald_z|uncorrected   0.13129386    0.1397691                 0.13
#> 83            pooled_df|exact|m1_minus_m2|sd|welch_t|cumming   0.11916283    0.1274113                 0.12
#> 84       pooled_df|exact|m1_minus_m2|sd|welch_t|hedges_olkin   0.11930554    0.1275586                 0.12
#> 85     pooled_df|exact|m1_minus_m2|sd|welch_t|hedges_olkin_j   0.12250310    0.1307579                 0.12
#> 86        pooled_df|exact|m1_minus_m2|sd|welch_t|uncorrected   0.12621525    0.1346902                 0.13
#> 87                    pooled_df|none|m1_minus_m2|sd|nct|none   0.12706814    0.1353637                 0.13
#> 88              pooled_df|none|m1_minus_m2|sd|wald_t|cumming   0.12324018    0.1315523                 0.12
#> 89         pooled_df|none|m1_minus_m2|sd|wald_t|hedges_olkin   0.12338510    0.1317019                 0.12
#> 90          pooled_df|none|m1_minus_m2|sd|wald_t|uncorrected   0.13040305    0.1389452                 0.13
#> 91              pooled_df|none|m1_minus_m2|sd|wald_z|cumming   0.12838639    0.1367014                 0.13
#> 92         pooled_df|none|m1_minus_m2|sd|wald_z|hedges_olkin   0.12852949    0.1368491                 0.13
#> 93          pooled_df|none|m1_minus_m2|sd|wald_z|uncorrected   0.13545897    0.1440011                 0.14
#> 94             pooled_df|none|m1_minus_m2|sd|welch_t|cumming   0.12321708    0.1315290                 0.12
#> 95        pooled_df|none|m1_minus_m2|sd|welch_t|hedges_olkin   0.12336201    0.1316785                 0.12
#> 96         pooled_df|none|m1_minus_m2|sd|welch_t|uncorrected   0.13038036    0.1389223                 0.13
#> 97                   pooled_n|approx|m1_minus_m2|sd|nct|none   0.12608452    0.1343154                 0.13
#> 98             pooled_n|approx|m1_minus_m2|sd|wald_t|cumming   0.11919941    0.1274484                 0.12
#> 99        pooled_n|approx|m1_minus_m2|sd|wald_t|hedges_olkin   0.11934212    0.1275957                 0.12
#> 100     pooled_n|approx|m1_minus_m2|sd|wald_t|hedges_olkin_j   0.12253810    0.1307934                 0.12
#> 101        pooled_n|approx|m1_minus_m2|sd|wald_t|uncorrected   0.12625180    0.1347273                 0.13
#> 102            pooled_n|approx|m1_minus_m2|sd|wald_z|cumming   0.12434423    0.1325961                 0.12
#> 103       pooled_n|approx|m1_minus_m2|sd|wald_z|hedges_olkin   0.12448513    0.1327415                 0.12
#> 104     pooled_n|approx|m1_minus_m2|sd|wald_z|hedges_olkin_j   0.12764083    0.1358989                 0.13
#> 105        pooled_n|approx|m1_minus_m2|sd|wald_z|uncorrected   0.13130772    0.1397832                 0.13
#> 106           pooled_n|approx|m1_minus_m2|sd|welch_t|cumming   0.11917632    0.1274250                 0.12
#> 107      pooled_n|approx|m1_minus_m2|sd|welch_t|hedges_olkin   0.11931903    0.1275723                 0.12
#> 108    pooled_n|approx|m1_minus_m2|sd|welch_t|hedges_olkin_j   0.12251520    0.1307702                 0.12
#> 109       pooled_n|approx|m1_minus_m2|sd|welch_t|uncorrected   0.12622910    0.1347043                 0.13
#> 110                   pooled_n|exact|m1_minus_m2|sd|nct|none   0.12608409    0.1343149                 0.13
#> 111             pooled_n|exact|m1_minus_m2|sd|wald_t|cumming   0.11919764    0.1274466                 0.12
#> 112        pooled_n|exact|m1_minus_m2|sd|wald_t|hedges_olkin   0.11934035    0.1275939                 0.12
#> 113      pooled_n|exact|m1_minus_m2|sd|wald_t|hedges_olkin_j   0.12253773    0.1307930                 0.12
#> 114         pooled_n|exact|m1_minus_m2|sd|wald_t|uncorrected   0.12624998    0.1347254                 0.13
#> 115             pooled_n|exact|m1_minus_m2|sd|wald_z|cumming   0.12434246    0.1325943                 0.12
#> 116        pooled_n|exact|m1_minus_m2|sd|wald_z|hedges_olkin   0.12448337    0.1327397                 0.12
#> 117      pooled_n|exact|m1_minus_m2|sd|wald_z|hedges_olkin_j   0.12764044    0.1358985                 0.13
#> 118         pooled_n|exact|m1_minus_m2|sd|wald_z|uncorrected   0.13130590    0.1397813                 0.13
#> 119            pooled_n|exact|m1_minus_m2|sd|welch_t|cumming   0.11917455    0.1274233                 0.12
#> 120       pooled_n|exact|m1_minus_m2|sd|welch_t|hedges_olkin   0.11931727    0.1275705                 0.12
#> 121     pooled_n|exact|m1_minus_m2|sd|welch_t|hedges_olkin_j   0.12251482    0.1307698                 0.12
#> 122        pooled_n|exact|m1_minus_m2|sd|welch_t|uncorrected   0.12622729    0.1347025                 0.13
#> 123                    pooled_n|none|m1_minus_m2|sd|nct|none   0.12707992    0.1353758                 0.13
#> 124              pooled_n|none|m1_minus_m2|sd|wald_t|cumming   0.12325199    0.1315644                 0.12
#> 125         pooled_n|none|m1_minus_m2|sd|wald_t|hedges_olkin   0.12339692    0.1317139                 0.12
#> 126          pooled_n|none|m1_minus_m2|sd|wald_t|uncorrected   0.13041519    0.1389576                 0.13
#> 127              pooled_n|none|m1_minus_m2|sd|wald_z|cumming   0.12839820    0.1367135                 0.13
#> 128         pooled_n|none|m1_minus_m2|sd|wald_z|hedges_olkin   0.12854130    0.1368611                 0.13
#> 129          pooled_n|none|m1_minus_m2|sd|wald_z|uncorrected   0.13547111    0.1440135                 0.14
#> 130             pooled_n|none|m1_minus_m2|sd|welch_t|cumming   0.12322889    0.1315410                 0.12
#> 131        pooled_n|none|m1_minus_m2|sd|welch_t|hedges_olkin   0.12337383    0.1316906                 0.12
#> 132         pooled_n|none|m1_minus_m2|sd|welch_t|uncorrected   0.13039249    0.1389346                 0.13
#> 133        simple_avg|approx|m1_minus_m2|sd|nct_unequal|none   0.12703004    0.1352710                 0.13
#> 134                simple_avg|approx|m1_minus_m2|sd|nct|none   0.12664670    0.1348883                 0.13
#> 135          simple_avg|approx|m1_minus_m2|sd|wald_t|cumming   0.11976283    0.1280226                 0.12
#> 136     simple_avg|approx|m1_minus_m2|sd|wald_t|hedges_olkin   0.11990584    0.1281701                 0.12
#> 137   simple_avg|approx|m1_minus_m2|sd|wald_t|hedges_olkin_j   0.12310194    0.1313680                 0.12
#> 138      simple_avg|approx|m1_minus_m2|sd|wald_t|uncorrected   0.12683057    0.1353173                 0.13
#> 139          simple_avg|approx|m1_minus_m2|sd|wald_z|cumming   0.12490784    0.1331704                 0.12
#> 140     simple_avg|approx|m1_minus_m2|sd|wald_z|hedges_olkin   0.12504905    0.1333161                 0.13
#> 141   simple_avg|approx|m1_minus_m2|sd|wald_z|hedges_olkin_j   0.12820487    0.1364737                 0.13
#> 142      simple_avg|approx|m1_minus_m2|sd|wald_z|uncorrected   0.13188649    0.1403732                 0.13
#> 143         simple_avg|approx|m1_minus_m2|sd|welch_t|cumming   0.11973974    0.1279992                 0.12
#> 144    simple_avg|approx|m1_minus_m2|sd|welch_t|hedges_olkin   0.11988276    0.1281468                 0.12
#> 145  simple_avg|approx|m1_minus_m2|sd|welch_t|hedges_olkin_j   0.12307904    0.1313448                 0.12
#> 146     simple_avg|approx|m1_minus_m2|sd|welch_t|uncorrected   0.12680788    0.1352944                 0.13
#> 147 simple_avg|exact_unequal|m1_minus_m2|sd|nct_unequal|none   0.12702960    0.1352705                 0.13
#> 148         simple_avg|exact|m1_minus_m2|sd|nct_unequal|none   0.12702960    0.1352705                 0.13
#> 149                 simple_avg|exact|m1_minus_m2|sd|nct|none   0.12664626    0.1348878                 0.13
#> 150           simple_avg|exact|m1_minus_m2|sd|wald_t|cumming   0.11976106    0.1280208                 0.12
#> 151      simple_avg|exact|m1_minus_m2|sd|wald_t|hedges_olkin   0.11990407    0.1281683                 0.12
#> 152    simple_avg|exact|m1_minus_m2|sd|wald_t|hedges_olkin_j   0.12310157    0.1313676                 0.12
#> 153       simple_avg|exact|m1_minus_m2|sd|wald_t|uncorrected   0.12682875    0.1353155                 0.13
#> 154           simple_avg|exact|m1_minus_m2|sd|wald_z|cumming   0.12490607    0.1331686                 0.12
#> 155      simple_avg|exact|m1_minus_m2|sd|wald_z|hedges_olkin   0.12504728    0.1333143                 0.13
#> 156    simple_avg|exact|m1_minus_m2|sd|wald_z|hedges_olkin_j   0.12820447    0.1364733                 0.13
#> 157       simple_avg|exact|m1_minus_m2|sd|wald_z|uncorrected   0.13188467    0.1403714                 0.13
#> 158          simple_avg|exact|m1_minus_m2|sd|welch_t|cumming   0.11973797    0.1279974                 0.12
#> 159     simple_avg|exact|m1_minus_m2|sd|welch_t|hedges_olkin   0.11988099    0.1281450                 0.12
#> 160   simple_avg|exact|m1_minus_m2|sd|welch_t|hedges_olkin_j   0.12307867    0.1313444                 0.12
#> 161      simple_avg|exact|m1_minus_m2|sd|welch_t|uncorrected   0.12680606    0.1352925                 0.13
#> 162          simple_avg|none|m1_minus_m2|sd|nct_unequal|none   0.12803740    0.1363438                 0.13
#> 163                  simple_avg|none|m1_minus_m2|sd|nct|none   0.12764654    0.1359532                 0.13
#> 164            simple_avg|none|m1_minus_m2|sd|wald_t|cumming   0.12381974    0.1321429                 0.12
#> 165       simple_avg|none|m1_minus_m2|sd|wald_t|hedges_olkin   0.12396498    0.1322928                 0.12
#> 166        simple_avg|none|m1_minus_m2|sd|wald_t|uncorrected   0.13099853    0.1395523                 0.13
#> 167            simple_avg|none|m1_minus_m2|sd|wald_z|cumming   0.12896614    0.1372922                 0.13
#> 168       simple_avg|none|m1_minus_m2|sd|wald_z|hedges_olkin   0.12910956    0.1374402                 0.13
#> 169        simple_avg|none|m1_minus_m2|sd|wald_z|uncorrected   0.13605445    0.1446082                 0.14
#> 170           simple_avg|none|m1_minus_m2|sd|welch_t|cumming   0.12379664    0.1321196                 0.12
#> 171      simple_avg|none|m1_minus_m2|sd|welch_t|hedges_olkin   0.12394189    0.1322694                 0.12
#> 172       simple_avg|none|m1_minus_m2|sd|welch_t|uncorrected   0.13097584    0.1395293                 0.13
#>     ci_lower_max_rounded ci_upper_min ci_upper_max ci_upper_min_rounded ci_upper_max_rounded ci_lower_inbounds
#> 1                   0.14    0.9314592    0.9402297                 0.93                 0.94             FALSE
#> 2                   0.13    0.9408647    0.9496524                 0.94                 0.95             FALSE
#> 3                   0.14    0.9376676    0.9464535                 0.94                 0.95             FALSE
#> 4                   0.14    0.9357199    0.9445047                 0.94                 0.94             FALSE
#> 5                   0.14    0.9325632    0.9413462                 0.93                 0.94             FALSE
#> 6                   0.14    0.9314560    0.9402265                 0.93                 0.94             FALSE
#> 7                   0.13    0.9408628    0.9496504                 0.94                 0.95             FALSE
#> 8                   0.14    0.9376644    0.9464502                 0.94                 0.95             FALSE
#> 9                   0.14    0.9357181    0.9445028                 0.94                 0.94             FALSE
#> 10                  0.14    0.9325599    0.9413429                 0.93                 0.94             FALSE
#> 11                  0.14    0.9388129    0.9476526                 0.94                 0.95             FALSE
#> 12                  0.14    0.9451810    0.9540398                 0.95                 0.95             FALSE
#> 13                  0.14    0.9400349    0.9488907                 0.94                 0.95             FALSE
#> 14                  0.12    0.8778276    0.8872234                 0.88                 0.89             FALSE
#> 15                  0.11    0.8996654    0.9078288                 0.90                 0.91             FALSE
#> 16                  0.10    0.9090077    0.9171875                 0.91                 0.92             FALSE
#> 17                  0.11    0.9058168    0.9139950                 0.91                 0.91             FALSE
#> 18                  0.11    0.9038729    0.9120502                 0.90                 0.91             FALSE
#> 19                  0.11    0.9007223    0.9088980                 0.90                 0.91             FALSE
#> 20                  0.12    0.8778158    0.8872115                 0.88                 0.89             FALSE
#> 21                  0.12    0.8778158    0.8872115                 0.88                 0.89             FALSE
#> 22                  0.11    0.8996623    0.9078257                 0.90                 0.91             FALSE
#> 23                  0.10    0.9090059    0.9171857                 0.91                 0.92             FALSE
#> 24                  0.11    0.9058137    0.9139918                 0.91                 0.91             FALSE
#> 25                  0.11    0.9038712    0.9120484                 0.90                 0.91             FALSE
#> 26                  0.11    0.9007191    0.9088948                 0.90                 0.91             FALSE
#> 27                  0.12    0.8915436    0.9010862                 0.89                 0.90             FALSE
#> 28                  0.11    0.9067680    0.9149959                 0.91                 0.91             FALSE
#> 29                  0.11    0.9130664    0.9213123                 0.91                 0.92             FALSE
#> 30                  0.11    0.9079304    0.9161737                 0.91                 0.92             FALSE
#> 31                  0.13    0.9777635    0.9886918                 0.98                 0.99             FALSE
#> 32                  0.17    0.9582729    0.9676061                 0.96                 0.97             FALSE
#> 33                  0.16    0.9677305    0.9770816                 0.97                 0.98             FALSE
#> 34                  0.16    0.9645279    0.9738771                 0.96                 0.97             FALSE
#> 35                  0.16    0.9625769    0.9719248                 0.96                 0.97             FALSE
#> 36                  0.17    0.9594147    0.9687606                 0.96                 0.97             FALSE
#> 37                  0.13    0.9777492    0.9886774                 0.98                 0.99             FALSE
#> 38                  0.13    0.9777492    0.9886774                 0.98                 0.99             FALSE
#> 39                  0.17    0.9582696    0.9676028                 0.96                 0.97             FALSE
#> 40                  0.16    0.9677285    0.9770796                 0.97                 0.98             FALSE
#> 41                  0.16    0.9645246    0.9738737                 0.96                 0.97             FALSE
#> 42                  0.16    0.9625749    0.9719228                 0.96                 0.97             FALSE
#> 43                  0.17    0.9594113    0.9687573                 0.96                 0.97             FALSE
#> 44                  0.14    0.9937053    1.0048118                 0.99                 1.00             FALSE
#> 45                  0.17    0.9658382    0.9752451                 0.97                 0.98             FALSE
#> 46                  0.16    0.9722643    0.9816912                 0.97                 0.98             FALSE
#> 47                  0.17    0.9671092    0.9765328                 0.97                 0.98             FALSE
#> 48                  0.14    0.9315729    0.9403452                 0.93                 0.94             FALSE
#> 49                  0.13    0.9409786    0.9497681                 0.94                 0.95             FALSE
#> 50                  0.14    0.9377815    0.9465692                 0.94                 0.95             FALSE
#> 51                  0.14    0.9358338    0.9446205                 0.94                 0.94             FALSE
#> 52                  0.14    0.9326770    0.9414619                 0.93                 0.94             FALSE
#> 53                  0.14    0.9315697    0.9403420                 0.93                 0.94             FALSE
#> 54                  0.13    0.9409767    0.9497662                 0.94                 0.95             FALSE
#> 55                  0.14    0.9377782    0.9465659                 0.94                 0.95             FALSE
#> 56                  0.14    0.9358319    0.9446185                 0.94                 0.94             FALSE
#> 57                  0.14    0.9326737    0.9414586                 0.93                 0.94             FALSE
#> 58                  0.14    0.9389274    0.9477690                 0.94                 0.95             FALSE
#> 59                  0.14    0.9452958    0.9541565                 0.95                 0.95             FALSE
#> 60                  0.14    0.9401496    0.9490074                 0.94                 0.95             FALSE
#> 61                  0.13    0.9259763    0.9346564                 0.93                 0.93             FALSE
#> 62                  0.13    0.9355137    0.9442154                 0.94                 0.94             FALSE
#> 63                  0.13    0.9353710    0.9440681                 0.94                 0.94             FALSE
#> 64                  0.13    0.9321750    0.9408704                 0.93                 0.94             FALSE
#> 65                  0.13    0.9284616    0.9369368                 0.93                 0.94             FALSE
#> 66                  0.13    0.9303689    0.9390677                 0.93                 0.94             FALSE
#> 67                  0.13    0.9302280    0.9389223                 0.93                 0.94             FALSE
#> 68                  0.14    0.9270723    0.9357649                 0.93                 0.94             FALSE
#> 69                  0.14    0.9234057    0.9318809                 0.92                 0.93             FALSE
#> 70                  0.13    0.9355368    0.9442387                 0.94                 0.94             FALSE
#> 71                  0.13    0.9353941    0.9440915                 0.94                 0.94             FALSE
#> 72                  0.13    0.9321979    0.9408936                 0.93                 0.94             FALSE
#> 73                  0.13    0.9284843    0.9369598                 0.93                 0.94             FALSE
#> 74                  0.13    0.9259731    0.9346531                 0.93                 0.93             FALSE
#> 75                  0.13    0.9355118    0.9442135                 0.94                 0.94             FALSE
#> 76                  0.13    0.9353691    0.9440662                 0.94                 0.94             FALSE
#> 77                  0.13    0.9321717    0.9408671                 0.93                 0.94             FALSE
#> 78                  0.13    0.9284598    0.9369350                 0.93                 0.94             FALSE
#> 79                  0.13    0.9303670    0.9390658                 0.93                 0.94             FALSE
#> 80                  0.13    0.9302261    0.9389204                 0.93                 0.94             FALSE
#> 81                  0.14    0.9270690    0.9357616                 0.93                 0.94             FALSE
#> 82                  0.14    0.9234039    0.9318791                 0.92                 0.93             FALSE
#> 83                  0.13    0.9355349    0.9442368                 0.94                 0.94             FALSE
#> 84                  0.13    0.9353922    0.9440896                 0.94                 0.94             FALSE
#> 85                  0.13    0.9321946    0.9408903                 0.93                 0.94             FALSE
#> 86                  0.13    0.9284825    0.9369579                 0.93                 0.94             FALSE
#> 87                  0.14    0.9332866    0.9420352                 0.93                 0.94             FALSE
#> 88                  0.13    0.9397878    0.9485599                 0.94                 0.95             FALSE
#> 89                  0.13    0.9396429    0.9484104                 0.94                 0.95             FALSE
#> 90                  0.14    0.9326249    0.9411671                 0.93                 0.94             FALSE
#> 91                  0.14    0.9346416    0.9434108                 0.93                 0.94             FALSE
#> 92                  0.14    0.9344985    0.9432631                 0.93                 0.94             FALSE
#> 93                  0.14    0.9275690    0.9361111                 0.93                 0.94             FALSE
#> 94                  0.13    0.9398109    0.9485833                 0.94                 0.95             FALSE
#> 95                  0.13    0.9396659    0.9484337                 0.94                 0.95             FALSE
#> 96                  0.14    0.9326476    0.9411900                 0.93                 0.94             FALSE
#> 97                  0.13    0.9259886    0.9346689                 0.93                 0.93             FALSE
#> 98                  0.13    0.9355260    0.9442280                 0.94                 0.94             FALSE
#> 99                  0.13    0.9353833    0.9440807                 0.94                 0.94             FALSE
#> 100                 0.13    0.9321873    0.9408830                 0.93                 0.94             FALSE
#> 101                 0.13    0.9284737    0.9369491                 0.93                 0.94             FALSE
#> 102                 0.13    0.9303812    0.9390803                 0.93                 0.94             FALSE
#> 103                 0.13    0.9302403    0.9389349                 0.93                 0.94             FALSE
#> 104                 0.14    0.9270846    0.9357775                 0.93                 0.94             FALSE
#> 105                 0.14    0.9234177    0.9318932                 0.92                 0.93             FALSE
#> 106                 0.13    0.9355491    0.9442513                 0.94                 0.94             FALSE
#> 107                 0.13    0.9354064    0.9441041                 0.94                 0.94             FALSE
#> 108                 0.13    0.9322102    0.9409062                 0.93                 0.94             FALSE
#> 109                 0.13    0.9284963    0.9369721                 0.93                 0.94             FALSE
#> 110                 0.13    0.9259854    0.9346657                 0.93                 0.93             FALSE
#> 111                 0.13    0.9355242    0.9442261                 0.94                 0.94             FALSE
#> 112                 0.13    0.9353815    0.9440788                 0.94                 0.94             FALSE
#> 113                 0.13    0.9321841    0.9408797                 0.93                 0.94             FALSE
#> 114                 0.13    0.9284718    0.9369473                 0.93                 0.94             FALSE
#> 115                 0.13    0.9303794    0.9390784                 0.93                 0.94             FALSE
#> 116                 0.13    0.9302385    0.9389330                 0.93                 0.94             FALSE
#> 117                 0.14    0.9270814    0.9357742                 0.93                 0.94             FALSE
#> 118                 0.14    0.9234159    0.9318914                 0.92                 0.93             FALSE
#> 119                 0.13    0.9355473    0.9442494                 0.94                 0.94             FALSE
#> 120                 0.13    0.9354046    0.9441022                 0.94                 0.94             FALSE
#> 121                 0.13    0.9322070    0.9409029                 0.93                 0.94             FALSE
#> 122                 0.13    0.9284945    0.9369702                 0.93                 0.94             FALSE
#> 123                 0.14    0.9332990    0.9420479                 0.93                 0.94             FALSE
#> 124                 0.13    0.9398002    0.9485726                 0.94                 0.95             FALSE
#> 125                 0.13    0.9396553    0.9484231                 0.94                 0.95             FALSE
#> 126                 0.14    0.9326370    0.9411794                 0.93                 0.94             FALSE
#> 127                 0.14    0.9346540    0.9434235                 0.93                 0.94             FALSE
#> 128                 0.14    0.9345109    0.9432758                 0.93                 0.94             FALSE
#> 129                 0.14    0.9275811    0.9361235                 0.93                 0.94             FALSE
#> 130                 0.13    0.9398233    0.9485960                 0.94                 0.95             FALSE
#> 131                 0.13    0.9396784    0.9484464                 0.94                 0.95             FALSE
#> 132                 0.14    0.9326597    0.9412024                 0.93                 0.94             FALSE
#> 133                 0.14    0.9261498    0.9348413                 0.93                 0.93             FALSE
#> 134                 0.13    0.9265813    0.9352734                 0.93                 0.94             FALSE
#> 135                 0.13    0.9361202    0.9448339                 0.94                 0.94             FALSE
#> 136                 0.13    0.9359772    0.9446863                 0.94                 0.94             FALSE
#> 137                 0.13    0.9327810    0.9414885                 0.93                 0.94             FALSE
#> 138                 0.14    0.9290524    0.9375392                 0.93                 0.94             FALSE
#> 139                 0.13    0.9309752    0.9396860                 0.93                 0.94             FALSE
#> 140                 0.13    0.9308339    0.9395403                 0.93                 0.94             FALSE
#> 141                 0.14    0.9276781    0.9363828                 0.93                 0.94             FALSE
#> 142                 0.14    0.9239965    0.9324832                 0.92                 0.93             FALSE
#> 143                 0.13    0.9361433    0.9448573                 0.94                 0.94             FALSE
#> 144                 0.13    0.9360002    0.9447097                 0.94                 0.94             FALSE
#> 145                 0.13    0.9328040    0.9415117                 0.93                 0.94             FALSE
#> 146                 0.14    0.9290751    0.9375621                 0.93                 0.94             FALSE
#> 147                 0.14    0.9261466    0.9348380                 0.93                 0.93             FALSE
#> 148                 0.14    0.9261466    0.9348380                 0.93                 0.93             FALSE
#> 149                 0.13    0.9265781    0.9352702                 0.93                 0.94             FALSE
#> 150                 0.13    0.9361183    0.9448320                 0.94                 0.94             FALSE
#> 151                 0.13    0.9359753    0.9446845                 0.94                 0.94             FALSE
#> 152                 0.13    0.9327778    0.9414852                 0.93                 0.94             FALSE
#> 153                 0.14    0.9290506    0.9375373                 0.93                 0.94             FALSE
#> 154                 0.13    0.9309733    0.9396842                 0.93                 0.94             FALSE
#> 155                 0.13    0.9308321    0.9395384                 0.93                 0.94             FALSE
#> 156                 0.14    0.9276749    0.9363795                 0.93                 0.94             FALSE
#> 157                 0.14    0.9239947    0.9324814                 0.92                 0.93             FALSE
#> 158                 0.13    0.9361414    0.9448554                 0.94                 0.94             FALSE
#> 159                 0.13    0.9359984    0.9447078                 0.94                 0.94             FALSE
#> 160                 0.13    0.9328007    0.9415084                 0.93                 0.94             FALSE
#> 161                 0.14    0.9290733    0.9375603                 0.93                 0.94             FALSE
#> 162                 0.14    0.9334943    0.9422550                 0.93                 0.94             FALSE
#> 163                 0.14    0.9338964    0.9426571                 0.93                 0.94             FALSE
#> 164                 0.13    0.9403992    0.9491835                 0.94                 0.95             FALSE
#> 165                 0.13    0.9402539    0.9490336                 0.94                 0.95             FALSE
#> 166                 0.14    0.9332204    0.9417741                 0.93                 0.94             FALSE
#> 167                 0.14    0.9352528    0.9440341                 0.94                 0.94             FALSE
#> 168                 0.14    0.9351094    0.9438862                 0.94                 0.94             FALSE
#> 169                 0.14    0.9281645    0.9367182                 0.93                 0.94             FALSE
#> 170                 0.13    0.9404223    0.9492068                 0.94                 0.95             FALSE
#> 171                 0.13    0.9402770    0.9490570                 0.94                 0.95             FALSE
#> 172                 0.14    0.9332431    0.9417971                 0.93                 0.94             FALSE
#>     ci_upper_inbounds ci_inbounds
#> 1               FALSE       FALSE
#> 2               FALSE       FALSE
#> 3               FALSE       FALSE
#> 4               FALSE       FALSE
#> 5               FALSE       FALSE
#> 6               FALSE       FALSE
#> 7               FALSE       FALSE
#> 8               FALSE       FALSE
#> 9               FALSE       FALSE
#> 10              FALSE       FALSE
#> 11              FALSE       FALSE
#> 12              FALSE       FALSE
#> 13              FALSE       FALSE
#> 14              FALSE       FALSE
#> 15               TRUE       FALSE
#> 16              FALSE       FALSE
#> 17              FALSE       FALSE
#> 18               TRUE       FALSE
#> 19               TRUE       FALSE
#> 20              FALSE       FALSE
#> 21              FALSE       FALSE
#> 22               TRUE       FALSE
#> 23              FALSE       FALSE
#> 24              FALSE       FALSE
#> 25               TRUE       FALSE
#> 26               TRUE       FALSE
#> 27               TRUE       FALSE
#> 28              FALSE       FALSE
#> 29              FALSE       FALSE
#> 30              FALSE       FALSE
#> 31              FALSE       FALSE
#> 32              FALSE       FALSE
#> 33              FALSE       FALSE
#> 34              FALSE       FALSE
#> 35              FALSE       FALSE
#> 36              FALSE       FALSE
#> 37              FALSE       FALSE
#> 38              FALSE       FALSE
#> 39              FALSE       FALSE
#> 40              FALSE       FALSE
#> 41              FALSE       FALSE
#> 42              FALSE       FALSE
#> 43              FALSE       FALSE
#> 44              FALSE       FALSE
#> 45              FALSE       FALSE
#> 46              FALSE       FALSE
#> 47              FALSE       FALSE
#> 48              FALSE       FALSE
#> 49              FALSE       FALSE
#> 50              FALSE       FALSE
#> 51              FALSE       FALSE
#> 52              FALSE       FALSE
#> 53              FALSE       FALSE
#> 54              FALSE       FALSE
#> 55              FALSE       FALSE
#> 56              FALSE       FALSE
#> 57              FALSE       FALSE
#> 58              FALSE       FALSE
#> 59              FALSE       FALSE
#> 60              FALSE       FALSE
#> 61              FALSE       FALSE
#> 62              FALSE       FALSE
#> 63              FALSE       FALSE
#> 64              FALSE       FALSE
#> 65              FALSE       FALSE
#> 66              FALSE       FALSE
#> 67              FALSE       FALSE
#> 68              FALSE       FALSE
#> 69              FALSE       FALSE
#> 70              FALSE       FALSE
#> 71              FALSE       FALSE
#> 72              FALSE       FALSE
#> 73              FALSE       FALSE
#> 74              FALSE       FALSE
#> 75              FALSE       FALSE
#> 76              FALSE       FALSE
#> 77              FALSE       FALSE
#> 78              FALSE       FALSE
#> 79              FALSE       FALSE
#> 80              FALSE       FALSE
#> 81              FALSE       FALSE
#> 82              FALSE       FALSE
#> 83              FALSE       FALSE
#> 84              FALSE       FALSE
#> 85              FALSE       FALSE
#> 86              FALSE       FALSE
#> 87              FALSE       FALSE
#> 88              FALSE       FALSE
#> 89              FALSE       FALSE
#> 90              FALSE       FALSE
#> 91              FALSE       FALSE
#> 92              FALSE       FALSE
#> 93              FALSE       FALSE
#> 94              FALSE       FALSE
#> 95              FALSE       FALSE
#> 96              FALSE       FALSE
#> 97              FALSE       FALSE
#> 98              FALSE       FALSE
#> 99              FALSE       FALSE
#> 100             FALSE       FALSE
#> 101             FALSE       FALSE
#> 102             FALSE       FALSE
#> 103             FALSE       FALSE
#> 104             FALSE       FALSE
#> 105             FALSE       FALSE
#> 106             FALSE       FALSE
#> 107             FALSE       FALSE
#> 108             FALSE       FALSE
#> 109             FALSE       FALSE
#> 110             FALSE       FALSE
#> 111             FALSE       FALSE
#> 112             FALSE       FALSE
#> 113             FALSE       FALSE
#> 114             FALSE       FALSE
#> 115             FALSE       FALSE
#> 116             FALSE       FALSE
#> 117             FALSE       FALSE
#> 118             FALSE       FALSE
#> 119             FALSE       FALSE
#> 120             FALSE       FALSE
#> 121             FALSE       FALSE
#> 122             FALSE       FALSE
#> 123             FALSE       FALSE
#> 124             FALSE       FALSE
#> 125             FALSE       FALSE
#> 126             FALSE       FALSE
#> 127             FALSE       FALSE
#> 128             FALSE       FALSE
#> 129             FALSE       FALSE
#> 130             FALSE       FALSE
#> 131             FALSE       FALSE
#> 132             FALSE       FALSE
#> 133             FALSE       FALSE
#> 134             FALSE       FALSE
#> 135             FALSE       FALSE
#> 136             FALSE       FALSE
#> 137             FALSE       FALSE
#> 138             FALSE       FALSE
#> 139             FALSE       FALSE
#> 140             FALSE       FALSE
#> 141             FALSE       FALSE
#> 142             FALSE       FALSE
#> 143             FALSE       FALSE
#> 144             FALSE       FALSE
#> 145             FALSE       FALSE
#> 146             FALSE       FALSE
#> 147             FALSE       FALSE
#> 148             FALSE       FALSE
#> 149             FALSE       FALSE
#> 150             FALSE       FALSE
#> 151             FALSE       FALSE
#> 152             FALSE       FALSE
#> 153             FALSE       FALSE
#> 154             FALSE       FALSE
#> 155             FALSE       FALSE
#> 156             FALSE       FALSE
#> 157             FALSE       FALSE
#> 158             FALSE       FALSE
#> 159             FALSE       FALSE
#> 160             FALSE       FALSE
#> 161             FALSE       FALSE
#> 162             FALSE       FALSE
#> 163             FALSE       FALSE
#> 164             FALSE       FALSE
#> 165             FALSE       FALSE
#> 166             FALSE       FALSE
#> 167             FALSE       FALSE
#> 168             FALSE       FALSE
#> 169             FALSE       FALSE
#> 170             FALSE       FALSE
#> 171             FALSE       FALSE
#> 172             FALSE       FALSE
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
  rounding     = NULL,
  p_methods    = NULL,            # both Student's and Welch's
  alternative  = "two.sided"      # what the paper says
)

res_p
#> # A tibble: 1 × 11
#> # recalc:   1 of 1 reported value consistent
#>   check     reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict   matched_by
#>   <chr>        <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>     <chr>     
#> 1 t-test: p     0.01           -Inf           0.01            0.00871            0.00994 TRUE       consiste… Welch's t…
#> # ℹ 2 more variables: last_digits_off <dbl>, significance <chr>
```

## Use only the *d* check

Symmetrically, when the paper reports an effect size but no *p*, or you
only care about whether the reported *d* is in the SMD multiverse.

``` r

res_d <- recalc_independent_t_d(
  m1 = 10.30, m2 = 8.71, sd1 = 3.12, sd2 = 2.80, n1 = 50, n2 = 48,
  m_digits = 2, sd_digits = 2,
  d = 0.53, d_ci_lower = 0.20, d_ci_upper = 0.90, d_digits = 2,
  rounding          = NULL,
  d_formulas        = NULL,
  hedges_correction = NULL,
  ci_methods        = NULL,
  se_formulas       = NULL,
  conf_level        = 0.95,
  direction         = "m1_minus_m2"
)

res_d
#> # A tibble: 4 × 10
#> # recalc:   2 of 4 reported values consistent (1 only with a niche choice), 2 inconsistent
#>   check       reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict matched_by
#>   <chr>          <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>   <chr>     
#> 1 t-test: d       0.53          0.525          0.535             0.498               0.572 TRUE       consis… pooled SD…
#> 2 t-test: d …     0.2           0.195          0.205             0.0943              0.168 FALSE      incons… NA        
#> 3 t-test: d …     0.9           0.895          0.905             0.878               1.00  TRUE       consis… Glass's d…
#> 4 t-test: d …    NA             0.2            0.9              NA                  NA     FALSE      incons… NA        
#> # ℹ 1 more variable: last_digits_off <dbl>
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
#> # A tibble: 1 × 11
#> # recalc:   1 of 1 reported value consistent
#>   check     reported reported_lower reported_upper recalculated_lower recalculated_upper consistent verdict   matched_by
#>   <chr>        <dbl>          <dbl>          <dbl>              <dbl>              <dbl> <lgl>      <chr>     <chr>     
#> 1 t-test: p     0.01           -Inf           0.01            0.00871            0.00979 TRUE       consiste… Welch's t…
#> # ℹ 2 more variables: last_digits_off <dbl>, significance <chr>
```

Each constraint narrows the multiverse and makes any inconsistency
easier to detect; conversely, when the report doesn’t disclose one of
these choices, leaving the corresponding argument at its default (or
`NULL`) widens the interval to cover all of the choices the analyst
could have made.

## Notes on rounding modes

`rounding = "up_or_down"` covers the symmetric half-up / half-down /
half-to-even interval (`[value − ½ULP, value + ½ULP]`), which is what
most journals use. If the report instead **truncates** (e.g. `M = 3.1`
for an actual mean of 3.18), a check with `"up_or_down"` flags many
correct results. The default, `rounding = NULL`, therefore tries
truncation for a value that ordinary rounding does not reproduce, and
gives it the verdict “consistent but niche choices”. If you know that
the report truncates, pass `rounding = "trunc"`: the numbers are then
checked as truncated only, and a fit is plain “consistent”. See the
[decision
rules](https://ianhussey.github.io/recalc/articles/decision-rules.md).

## Direction of effect, and SDs read as SEs

Two further axes do not widen the default multiverse:

- `direction` is M1 − M2 by default. If a reported *d*, its CI or *t*
  does not fit, M2 − M1 is tried too, and `matched_by` says when the
  opposite sign was needed. Set `"m1_minus_m2"` or `"m2_minus_m1"` to
  allow only that order. `"both"` puts both in the multiverse and its
  plots.
- `include_se_sd_confusion` controls whether the reported “SDs” are read
  as SEs (`SD = SE × sqrt(n)`). By default this is tried only for a
  value that nothing else reproduces. If the value then fits, it stays
  inconsistent, with the verdict “inconsistent, fits if SE”. This says
  what would follow if the SDs were SEs, not that they are. `TRUE` also
  adds the reading to the multiverse and its plots; `FALSE` leaves it
  out altogether.

`direction = "both"` also widens one-sided *p*-values, so enable it only
when you have a specific reason to.
