# Run a recalc Shiny app

Opens one of the point-and-click apps that ship with recalc:

- `"t-test"`:

  The bounds of an independent *t*-test's *p*-value and Cohen's *d* from
  reported means, SDs and group sizes, with the multiverse plots and a
  downloadable HTML report. Built on
  [`recalc_independent_t()`](https://ianhussey.github.io/recalc/reference/recalc_independent_t.md).
  Online at <https://ianhussey.github.io/recalc/app/t-test/>.

- `"whole-vs-subgroups"`:

  Whether a whole sample's N, mean and SD are consistent with its
  subgroups, and what a missing subgroup must look like. Built on
  [`recalc_total_from_subgroups()`](https://ianhussey.github.io/recalc/reference/recalc_total_from_subgroups.md)
  and
  [`recalc_missing_subgroup()`](https://ianhussey.github.io/recalc/reference/recalc_missing_subgroup.md).
  Online at
  <https://ianhussey.github.io/recalc/app/whole-vs-subgroups/>.

## Usage

``` r
run_app(app = c("t-test", "whole-vs-subgroups"), ...)

list_apps()
```

## Arguments

- app:

  Name of the app to run, one of `list_apps()`.

- ...:

  Passed to
  [`shiny::runApp()`](https://rdrr.io/pkg/shiny/man/runApp.html), e.g.
  `launch.browser` or `port`.

## Value

`run_app()` is called for its side effect of starting the app and
returns what
[`shiny::runApp()`](https://rdrr.io/pkg/shiny/man/runApp.html) returns
once the app is closed. `list_apps()` returns a character vector of app
names.

## Details

The apps need packages that recalc only suggests ('shiny', plus
'rmarkdown', 'ggplot2' and 'scales' for the *t*-test app, and 'DT' and
'openxlsx' for the subgroups app). `run_app()` stops with the install
command if any are missing.

## Examples

``` r
list_apps()
#> [1] "t-test"             "whole-vs-subgroups"
if (interactive()) {
  run_app("t-test")
}
```
