# Do the results from one source share their analytic choices?

A table in a paper is usually made in one go, by one person with one
program. It is less plausible that one row was rounded and the next
truncated, or that the formula for *d* changes halfway.
[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md)
with a `source` compares the rows of each source, and `recalc_sources()`
returns what it found.

## Usage

``` r
recalc_sources(x, by_choice = FALSE)
```

## Arguments

- x:

  A result of
  [`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md)
  with a `source`. Filtering its rows removes the comparison, because it
  no longer describes them.

- by_choice:

  If `TRUE`, one row for each kind of choice within each source.

## Value

A tibble with the source columns and, by default, `rows` (rows of the
data), `values` (reported values checked), `inconsistent` (how many of
them are), `verdict`, `uniformity` and `mixed_in` (the kinds of choice
that are mixed).

With `by_choice = TRUE`: `kind`, `uniformity`, `choice` (a choice that
fits the most rows), `rows_compared`, `rows_informative` (rows that rule
out at least one choice that fits another row), `rows_differ` (a list:
the rows that `choice` does not fit) and `note` (what those rows fit
instead). `uniformity` is `NA` for "rounding (between kinds of value)",
which is mentioned but does not make a source mixed.

## Two separate answers

`verdict` says whether the values can be reproduced. It is the verdict
of the worst value:

- consistent:

  A standard choice reproduces every value.

- consistent but niche choices:

  Every value can be reproduced, but at least one only with a niche
  choice, or with one that the stated software does not offer.

- inconsistent:

  At least one value cannot be reproduced.

`uniformity` says whether one choice explains all rows:

- uniform:

  For each kind of choice, at least one choice fits every row.

- mixed:

  For at least one kind of choice, none does.

- not compared:

  No kind of choice could be compared in two or more rows.

With the same `verdict`, mixed is weaker than uniform. Otherwise the two
are not ranked: recalc takes no position on whether "consistent, mixed"
is better or worse than "consistent but niche choices, uniform".

Uniformity never changes a verdict. A mixed source is a reason to look
again, not an error. One wrong row is enough to cause it, and authors
can have a good reason, such as Welch's test after a test of equal
variances, or Fisher's test for small counts. "Uniform" is not evidence
that a source is right either: most rows fit several choices.
`rows_informative` says how many rule one out.

## What is compared

Rounding or truncation, and the sign of *t* and *d*, are compared within
one kind of value: *p* with *p*, *d* with *d*. The test, the formula for
*d* with its correction, the CI method and the odds ratio estimator are
compared over all values. Values that are inconsistent fit no choice and
are left out. So is a choice that you set yourself. "Printed without a
sign" counts as a sign convention.

## See also

Other helpers:
[`interval_from_digits()`](https://ianhussey.github.io/recalc/reference/interval_from_digits.md),
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md),
[`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md),
[`recalc_batch()`](https://ianhussey.github.io/recalc/reference/recalc_batch.md),
[`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md),
[`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md),
[`recalc_summary`](https://ianhussey.github.io/recalc/reference/recalc_summary.md),
[`reported_interval()`](https://ianhussey.github.io/recalc/reference/reported_interval.md)

## Examples

``` r
coefficients <- data.frame(
  table = "Table 2",
  b = c(1.0213, 2.1342, 1), se = c(0.3207, 0.7126, 0.32),
  b_digits = c(4, 4, 2), se_digits = c(4, 4, 2),
  t = c(3.19, 3.00, 3.05), t_digits = 2
)
res <- recalc_batch(coefficients, recalc_t_from_b_se, source = "table")
recalc_sources(res)
#> # A tibble: 1 × 7
#>   table    rows values inconsistent verdict                  uniformity mixed_in
#>   <chr>   <int>  <int>        <int> <chr>                    <chr>      <chr>   
#> 1 Table 2     3      3            0 consistent but niche ch… mixed      roundin…
recalc_sources(res, by_choice = TRUE)
#> # A tibble: 1 × 8
#>   table kind  uniformity choice rows_compared rows_informative rows_differ note 
#>   <chr> <chr> <chr>      <chr>          <int>            <int> <list>      <chr>
#> 1 Tabl… roun… mixed      round…             3                3 <int [1]>   row …
```
