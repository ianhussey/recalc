# Run a check on every row of a data frame

Forensic work usually checks many reported results at once: every t-test
in a paper, or the same test across many papers. `recalc_batch()` runs
one check on each row of a data frame whose columns are named after the
check's arguments, and stacks the results into one tibble.

## Usage

``` r
recalc_batch(data, check, ..., source = NULL, stop_on_error = FALSE)
```

## Arguments

- data:

  A data frame with one row per reported result. Columns whose names
  match arguments of `check` are passed to it; a list-column passes a
  vector per row (e.g. subgroup `n`, `m`, `sd`, or a matrix of
  `counts`). `NA` means "not reported": that argument is left out for
  that row, so the check's default applies. Other columns (paper or
  study ids, notes) are copied to the output to identify each row.

- check:

  The check to run: a function such as
  [recalc_independent_t](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md)
  or its name as a string.

- ...:

  Arguments passed to every call, for values that are the same in every
  row (e.g. `m_digits = 2` or `rounding = "up"`). A column of `data`
  with the same name takes precedence.

- source:

  Optional. The name of the column of `data` that says which rows come
  from the same source, such as a table in a paper; or several names,
  such as `c("paper", "table")`. The rows of each source are then
  compared: can one form of rounding, one test, one formula and one sign
  convention explain all of them? The answer is in
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`recalc_sources()`](https://ianhussey.github.io/recalc/reference/recalc_sources.md),
  and does not change the verdict on any value. Rows where a source
  column is `NA` are not compared. A table is usually a better source
  than a whole paper. This about doubles the running time.

- stop_on_error:

  If `FALSE` (default), a row whose check fails (for example, an input
  out of range) gives one output row with the error message in the
  `error` column, and the other rows still run. If `TRUE`, the first
  error stops the batch.

## Value

A tibble of class `recalc_tbl`: the identifying columns of `data`, `row`
(the row of `data` each result came from), the check's own columns, and
`error` (`NA` when the row ran). A check that returns several rows (e.g.
p and d for a t-test) gives several output rows per input row. Printing
it, or calling [`summary()`](https://rdrr.io/r/base/summary.html), gives
the verdict across the whole batch (see
[recalc_summary](https://ianhussey.github.io/recalc/reference/recalc_summary.md)).
The multiverse of each row is not kept; rerun that row's check and use
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md)
to see it.

## See also

Other helpers:
[`interval_from_digits()`](https://ianhussey.github.io/recalc/reference/interval_from_digits.md),
[`multiverse()`](https://ianhussey.github.io/recalc/reference/multiverse.md),
[`propagate_intervals()`](https://ianhussey.github.io/recalc/reference/propagate_intervals.md),
[`recalc_choices()`](https://ianhussey.github.io/recalc/reference/recalc_choices.md),
[`recalc_rounding`](https://ianhussey.github.io/recalc/reference/recalc_rounding.md),
[`recalc_sources()`](https://ianhussey.github.io/recalc/reference/recalc_sources.md),
[`recalc_summary`](https://ianhussey.github.io/recalc/reference/recalc_summary.md),
[`reported_interval()`](https://ianhussey.github.io/recalc/reference/reported_interval.md)

## Examples

``` r
studies <- data.frame(
  study = c("Study 1", "Study 2", "Study 3"),
  m1 = c(10.3, 5.2, 3.10), m2 = c(8.7, 4.9, 2.60),
  sd1 = c(3.1, 1.1, 0.90), sd2 = c(2.8, 1.3, 0.80),
  n1 = c(50, 30, 24), n2 = c(48, 30, 25),
  p = c(0.012, 0.34, 0.04)
)
res <- recalc_batch(
  studies, recalc_independent_t_p,
  m_digits = 1, sd_digits = 1, p_digits = 3
)
res
#> # A tibble: 3 × 14
#> # recalc:   3 of 3 reported values consistent
#>   study     row check  reported reported_lower reported_upper recalculated_lower
#>   <chr>   <int> <chr>     <dbl>          <dbl>          <dbl>              <dbl>
#> 1 Study 1     1 t-tes…    0.012         0.0115         0.0125            0.00463
#> 2 Study 2     2 t-tes…    0.34          0.340          0.340             0.185  
#> 3 Study 3     3 t-tes…    0.04          0.0395         0.0405            0.0117 
#> # ℹ 7 more variables: recalculated_upper <dbl>, consistent <lgl>,
#> #   verdict <chr>, matched_by <chr>, last_digits_off <dbl>, significance <chr>,
#> #   error <chr>
summary(res)
#> recalc: 3 of 3 reported values consistent

# do the rows of one table share a form of rounding, a test and a formula?
studies$table <- "Table 1"
recalc_sources(recalc_batch(
  studies, recalc_independent_t_p, source = "table",
  m_digits = 1, sd_digits = 1, p_digits = 3
))
#> # A tibble: 1 × 7
#>   table    rows values inconsistent verdict    uniformity mixed_in
#>   <chr>   <int>  <int>        <int> <chr>      <chr>      <chr>   
#> 1 Table 1     3      3            0 consistent uniform    NA      
```
