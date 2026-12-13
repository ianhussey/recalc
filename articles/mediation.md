# Mediation (experimental)

``` r

library(recalc)
```

The mediation checks are **experimental**: their behaviour has not yet
been validated by simulation the way the t-test and chi-squared checks
have, and their arguments and results may change without a deprecation
period.

A simple mediation model reports the path from X to the mediator (*a*),
the path from the mediator to Y (*b*), and the indirect effect *ab*,
often with a Sobel-type *p*-value. These are tied together:

- the indirect effect is the product *a* × *b*, so a reported *ab* must
  lie in the range of products of the rounded *a* and *b*;
- the SEs of *a* and *b* can be backed out of their *p*-values, and the
  Sobel, Aroian and Goodman tests then give the *p*-value of *ab*.

[`recalc_mediation()`](https://ianhussey.github.io/recalc/reference/recalc_mediation.md)
runs both checks. In the example from Rutherford et al., the reported
indirect effect matches *a* × *b*, but no Sobel-family test, with a
normal or *t* reference distribution, reproduces the reported *p* =
.046:

``` r

res <- recalc_mediation(
  a = 0.268, p_a = 0.038, b = -0.279, p_b = 0.005,
  ab = -0.075, p = 0.046, df_t = c(32, 47),
  a_digits = 3, p_a_digits = 3, b_digits = 3, p_b_digits = 3,
  ab_digits = 3, p_digits = 3
)
summary(res)
#> recalc: 1 of 10 reported values consistent, 9 inconsistent
#> 
#> Inconsistent:
#>   M2: Sobel p (sobel): reported 0.046, recalculated [0.09327, 0.09707]
#>   M2: Sobel p (sobel): reported 0.046, recalculated [0.08633, 0.09013]
#>   M2: Sobel p (sobel): reported 0.046, recalculated [0.08849, 0.09229]
#>   M2: Sobel p (aroian): reported 0.046, recalculated [0.1064, 0.1109]
#>   M2: Sobel p (aroian): reported 0.046, recalculated [0.09699, 0.1015]
#>   M2: Sobel p (aroian): reported 0.046, recalculated [0.0999, 0.1044]
#>   M2: Sobel p (goodman): reported 0.046, recalculated [0.08004, 0.08309]
#>   M2: Sobel p (goodman): reported 0.046, recalculated [0.07565, 0.07875]
#>   M2: Sobel p (goodman): reported 0.046, recalculated [0.07703, 0.08012]
```

A mismatch like this is common when the paper’s *p* comes from a
bootstrap test, which these checks do not reproduce. Read a failure of
the *p*-value check as a question to ask about the method, not as an
error.
