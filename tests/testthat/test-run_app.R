test_that("the apps ship with the package", {
  expect_identical(list_apps(), c("t-test", "whole-vs-subgroups"))
  for (app in list_apps()) {
    dir <- system.file("apps", app, package = "recalc")
    expect_true(file.exists(file.path(dir, "app.R")), label = app)
  }
  expect_true(file.exists(
    system.file("apps", "t-test", "report.Rmd", package = "recalc")
  ))
})

test_that("run_app() rejects unknown apps", {
  expect_error(run_app("nope"), "should be one of")
})

test_that("the apps build", {
  skip_on_cran()
  skip_if_not_installed("shiny")
  for (pkg in c("rmarkdown", "ggplot2", "DT", "openxlsx")) {
    skip_if_not_installed(pkg)
  }
  for (app in list_apps()) {
    file <- system.file("apps", app, "app.R", package = "recalc")
    obj <- source(file, local = new.env(), chdir = TRUE)$value
    expect_s3_class(obj, "shiny.appobj")
  }
})

test_that("the apps name the suggested packages that they use through recalc", {
  # shinyapps.io and the website have only packages that the files of an app name
  source_of <- function(app) {
    readLines(system.file("apps", app, "app.R", package = "recalc"))
  }
  expect_true(any(grepl("library(ggplot2)", source_of("t-test"), fixed = TRUE)))
  expect_true(any(grepl("library(scales)", source_of("t-test"), fixed = TRUE)))
  expect_true(any(grepl("requireNamespace(\"litedown\"", source_of("t-test"),
                        fixed = TRUE)))
  expect_true(any(grepl("requireNamespace(\"strait\"",
                        source_of("whole-vs-subgroups"), fixed = TRUE)))
})
