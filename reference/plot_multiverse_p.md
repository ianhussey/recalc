# Plot multiverse of p-values

Each point is one recalculated p-value; the shaded band spans them. When
`res` has a reported `p`, it is drawn as a dashed red line.

## Usage

``` r
plot_multiverse_p(res)
```

## Arguments

- res:

  A result returned by
  [`recalc_independent_t_p`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_p.md)
  or
  [`recalc_independent_t`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md).

## Value

A ggplot object.

## See also

Other t-tests:
[`plot_multiverse_d()`](https://ianhussey.github.io/recalc/reference/plot_multiverse_d.md),
[`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md),
[`recalc_independent_t_d()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_d.md),
[`recalc_independent_t_p()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t_p.md)

## Examples

``` r
res <- recalc_independent_t(
  m1 = 10.3, m2 = 8.7, sd1 = 3.1, sd2 = 2.8, n1 = 50, n2 = 48,
  m_digits = 1, sd_digits = 1,
  p = 0.012, p_digits = 3
)
plot_multiverse_p(res)
```
