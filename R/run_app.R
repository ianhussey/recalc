#' Run a recalc Shiny app
#'
#' Opens one of the point-and-click apps that ship with recalc:
#' \describe{
#'   \item{`"t-test"`}{The bounds of an independent *t*-test's *p*-value and
#'     Cohen's *d* from reported means, SDs and group sizes, with the
#'     multiverse plots and a downloadable HTML report. Built on
#'     [recalc_independent_t()]. Online at
#'     \url{https://ianhussey.github.io/recalc/app/t-test/}.}
#'   \item{`"whole-vs-subgroups"`}{Whether a whole sample's N, mean and SD
#'     are consistent with its subgroups, and what a missing subgroup must
#'     look like. Built on [recalc_total_from_subgroups()] and
#'     [recalc_missing_subgroup()]. Online at
#'     \url{https://ianhussey.github.io/recalc/app/whole-vs-subgroups/}.}
#' }
#'
#' The apps need packages that recalc only suggests ('shiny', plus
#' 'rmarkdown', 'ggplot2' and 'scales' for the *t*-test app, and 'DT' and
#' 'openxlsx' for the subgroups app). `run_app()` stops with the install command if any
#' are missing.
#'
#' @param app Name of the app to run, one of `list_apps()`.
#' @param ... Passed to [shiny::runApp()], e.g. `launch.browser` or `port`.
#'
#' @return `run_app()` is called for its side effect of starting the app and
#'   returns what [shiny::runApp()] returns once the app is closed.
#'   `list_apps()` returns a character vector of app names.
#'
#' @examples
#' list_apps()
#' if (interactive()) {
#'   run_app("t-test")
#' }
#' @export
run_app <- function(app = c("t-test", "whole-vs-subgroups"), ...) {
  app <- match.arg(app)
  needed <- c("shiny", switch(app,
    "t-test" = c("rmarkdown", "ggplot2", "scales"),
    "whole-vs-subgroups" = c("DT", "openxlsx")
  ))
  missing <- needed[!vapply(needed, requireNamespace, logical(1),
                            quietly = TRUE)]
  if (length(missing) > 0) {
    stop("The ", app, " app needs ", paste0("'", missing, "'", collapse = ", "),
         ". Install with install.packages(c(",
         paste0('"', missing, '"', collapse = ", "), ")).", call. = FALSE)
  }
  shiny::runApp(system.file("apps", app, package = "recalc"),
                display.mode = "normal", ...)
}

#' @rdname run_app
#' @export
list_apps <- function() {
  list.files(system.file("apps", package = "recalc"))
}
