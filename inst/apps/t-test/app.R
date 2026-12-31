# app.R
# Shiny app for recalc::recalc_independent_t()
# - Shows the result table, plot_multiverse_p(res), plot_multiverse_d(res)
# - Provides a downloadable HTML report via report.Rmd
#
# Run with recalc::run_app("t-test").
# Online: https://ianhussey.github.io/recalc/app/t-test/
# Also on shinyapps.io. Redeploy there with
#   rsconnect::deployApp("inst/apps/t-test",
#                        appName = "recalc_independent_t_test")

suppressPackageStartupMessages({
  library(shiny)
  library(recalc)
  library(rmarkdown)
  # Used by recalc's plots. recalc only suggests them, so shinyapps.io installs
  # them only if the app names them.
  library(ggplot2)
  library(scales)
})

# As in shiny, but also works if the app runs in the browser. There, Chrome cancels
# downloads of links with the attribute `download`, because it does not ask the service
# worker that has the file. Browsers save the file without it too.
downloadButton <- function(...) {
  button <- shiny::downloadButton(...)
  button$attribs$download <- NULL
  button
}

ui <- fluidPage(
  titlePanel(
    "recalc: Bounds of an independent t-test's p-value and Cohen's d from M/SD/N"
  ),

  sidebarLayout(
    sidebarPanel(
      h4("Summary statistics (required)"),
      numericInput("m1", "Mean group 1", value = NA, step = 0.01),
      numericInput("m2", "Mean group 2", value = NA, step = 0.01),
      numericInput("sd1", "SD group 1", value = NA, step = 0.01),
      numericInput("sd2", "SD group 2", value = NA, step = 0.01),
      numericInput("n1", "N group 1", value = NA, min = 2, step = 1),
      numericInput("n2", "N group 2", value = NA, min = 2, step = 1),
      numericInput(
        "m_digits",
        "Number of digits means reported to",
        value = NA,
        min = 0,
        step = 1
      ),
      numericInput(
        "sd_digits",
        "Number of digits SDs reported to",
        value = NA,
        min = 0,
        step = 1
      ),

      hr(),
      h4("Reported p-value (optional)"),
      selectInput(
        "p_op",
        "How p is reported",
        choices = c(
          "p = (equals)" = "eq",
          "p < (less than)" = "lt",
          "p > (greater than)" = "gt",
          "p <= (less than or equal to)" = "le",
          "p >= (greater than or equal to)" = "ge"
        ),
        selected = "eq"
      ),
      numericInput(
        "p",
        "Reported p",
        value = NA,
        min = 0,
        max = 1,
        step = 0.01
      ),
      numericInput(
        "p_digits",
        "Digits used for p (p_digits)",
        value = NA,
        min = 1,
        step = 1
      ),
      selectInput(
        "p_methods",
        "P-value method",
        choices = c(
          "Both Student's t and Welch's t" = "NULL",
          "Student's t" = "student_t",
          "Welch's t" = "welch_t"
        ),
        selected = "NULL"
      ),
      selectInput(
        "alternative",
        "Alternative hypothesis",
        choices = c(
          "Two-sided" = "two.sided",
          "One-sided (less)" = "less",
          "One-sided (greater)" = "greater"
        ),
        selected = "two.sided"
      ),
      numericInput(
        "conf_level",
        "Confidence level of the reported CI (conf_level)",
        value = 0.95,
        min = 0,
        max = 1,
        step = 0.01
      ),

      hr(),
      h4("Reported Cohen's d and 95% Confidence Intervals (optional)"),
      numericInput(
        "d",
        "Reported SMD (Cohen's d or Hedges' g)",
        value = NA,
        step = 0.01
      ),
      numericInput(
        "d_ci_lower",
        "Reported d CI lower",
        value = NA,
        step = 0.01
      ),
      numericInput(
        "d_ci_upper",
        "Reported d CI upper",
        value = NA,
        step = 0.01
      ),

      selectInput(
        "direction",
        "Direction of effect",
        choices = c(
          "M1 - M2, or the opposite sign if that fits (default)" = "NULL",
          "Only M1 - M2" = "m1_minus_m2",
          "Only M2 - M1" = "m2_minus_m1",
          "Both, shown in the multiverse" = "both"
        ),
        selected = "NULL"
      ),

      hr(),
      h4("Rounding and method options"),

      selectInput(
        "rounding",
        "Rounding mode for reported values",
        choices = c(
          "Rounded, or truncated if only that fits (default)" = "NULL",
          "Half up or half down" = "up_or_down",
          "Round half up" = "up",
          "Round half to even" = "even",
          "Truncated" = "trunc"
        ),
        selected = "NULL"
      ),

      numericInput(
        "d_digits",
        "Number of digits Cohens' d reported to",
        value = NA,
        min = 0,
        step = 1
      ),

      selectInput(
        "hedges_correction",
        "Apply Hedges' correction",
        choices = c(
          "With and without" = "NULL",
          "Apply" = "TRUE",
          "Do not apply" = "FALSE"
        ),
        selected = "NULL"
      ),

      selectInput(
        "ci_methods",
        "CI method",
        choices = c(
          "All methods" = "NULL",
          "Wald (pooled-df t)" = "wald_t",
          "Wald (z)" = "wald_z",
          "Welch (t)" = "welch_t",
          "Non-central t" = "nct"
        ),
        selected = "NULL"
      ),

      checkboxInput(
        "include_se_sd_confusion",
        "Show the SDs read as SEs in the multiverse (always tried when a value is inconsistent)",
        value = FALSE
      ),

      hr(),
      actionButton("run", "Run analysis"),
      hr(),

      textInput(
        "report_title",
        "html report name",
        value = "e.g., Recalculation of Jones et al. (2015) outcome 1"
      ),

      hr(),
      downloadButton("downloadReport", "Download HTML report")
    ),

    mainPanel(
      tableOutput("tbl_reproduced"),
      br(),
      plotOutput("plot_p", height = "400px"),
      br(),
      plotOutput("plot_d", height = "400px")
    )
  ),

  tags$hr(),
  tags$div(
    "Developed by Ian Hussey – ",
    tags$a(
      href = "https://github.com/ianhussey/recalc",
      "{recalc} GitHub repository",
      target = "_blank"
    ),
    paste0(" – using recalc ", packageVersion("recalc")),
    style = "text-align: center; 
             padding: 10px 0 5px 0; 
             font-size: 0.9em; 
             color: #555;"
  )
)

server <- function(input, output, session) {
  # Helper: map selectInput strings for optional arguments to real values
  get_p_methods <- reactive({
    if (identical(input$p_methods, "NULL")) NULL else input$p_methods
  })

  get_hedges_correction <- reactive({
    switch(
      input$hedges_correction,
      "NULL" = NULL,
      "TRUE" = TRUE,
      "FALSE" = FALSE
    )
  })

  get_ci_methods <- reactive({
    if (identical(input$ci_methods, "NULL")) NULL else input$ci_methods
  })

  # An empty number box is NA
  given <- function(value) if (!is.na(value)) value

  # Digits must be given for every reported value, and only for those
  digits_or_stop <- function(values, digits, what) {
    if (all(is.na(values))) {
      return(NULL)
    }
    validate(need(
      !is.na(digits),
      paste0("Enter the number of digits that ", what, " was reported to.")
    ))
    digits
  }

  # Only runs when the button is clicked
  recalc_res <- eventReactive(
    input$run,
    {
      # Validate that all necessary numeric inputs are filled in
      req(
        !is.na(input$m1),
        !is.na(input$m2),
        !is.na(input$sd1),
        !is.na(input$sd2),
        !is.na(input$n1),
        !is.na(input$n2)
      )

      recalc::recalc_independent_t(
        m1 = input$m1,
        m2 = input$m2,
        sd1 = input$sd1,
        sd2 = input$sd2,
        n1 = input$n1,
        n2 = input$n2,
        m_digits = input$m_digits,
        sd_digits = input$sd_digits,

        p_op = input$p_op,
        p = given(input$p),
        p_digits = digits_or_stop(input$p, input$p_digits, "p"),
        p_methods = get_p_methods(),
        alternative = input$alternative,
        conf_level = input$conf_level,

        d = given(input$d),
        d_ci_lower = given(input$d_ci_lower),
        d_ci_upper = given(input$d_ci_upper),
        direction = if (identical(input$direction, "NULL")) NULL else input$direction,

        rounding = if (!identical(input$rounding, "NULL")) input$rounding,
        d_digits = digits_or_stop(
          c(input$d, input$d_ci_lower, input$d_ci_upper), input$d_digits, "d"
        ),
        hedges_correction = get_hedges_correction(),
        ci_methods = get_ci_methods(),
        include_se_sd_confusion = if (isTRUE(input$include_se_sd_confusion)) TRUE
      )
    },
    ignoreNULL = TRUE # before first click, recalc_res() returns NULL
  )

  # Outputs depend ONLY on recalc_res()
  output$tbl_reproduced <- renderTable(
    {
      res <- recalc_res()
      req(res) # ensures the button has been clicked successfully
      # One row per reported value, with the range the multiverse can
      # produce and whether the reported value is consistent with it
      res
    },
    digits = function(df) {
      max(
        input$m_digits,
        input$sd_digits,
        input$p_digits,
        input$d_digits,
        2,
        na.rm = TRUE
      )
    }
  )

  output$plot_p <- renderPlot({
    res <- recalc_res()
    req(res)
    plot_multiverse_p(res)
  })

  output$plot_d <- renderPlot({
    res <- recalc_res()
    req(res)
    plot_multiverse_d(res)
  })

  output$downloadReport <- downloadHandler(
    # filename = function() {
    #   paste0("recalc_report_", Sys.Date(), ".html")
    # },
    filename = function() {
      report_name <- input$report_title
      if (is.null(report_name) || report_name == "") {
        report_name <- "report"
      }
      # sanitize: replace non-alphanumeric characters with "_"
      report_name <- gsub("[^A-Za-z0-9_-]+", "_", report_name)
      timestamp <- format(Sys.time(), "%Y-%m-%d_%H-%M-%S")
      paste0("recalc_report_", report_name, "_", timestamp, ".html")
    },
    content = function(file) {
      # Ensure report.Rmd is in the working directory used by render()
      src <- normalizePath("report.Rmd")
      owd <- setwd(tempdir())
      on.exit(setwd(owd), add = TRUE)
      file.copy(src, "report.Rmd", overwrite = TRUE)

      params <- list(
        report_title = input$report_title,
        m1 = input$m1,
        m2 = input$m2,
        sd1 = input$sd1,
        sd2 = input$sd2,
        n1 = input$n1,
        n2 = input$n2,
        m_digits = input$m_digits,
        sd_digits = input$sd_digits,

        p_op = input$p_op,
        p = input$p,
        p_digits = input$p_digits,
        p_methods = input$p_methods,
        alternative = input$alternative,
        conf_level = input$conf_level,

        d = input$d,
        d_ci_lower = input$d_ci_lower,
        d_ci_upper = input$d_ci_upper,
        direction = input$direction,

        rounding = input$rounding,
        d_digits = input$d_digits,
        hedges_correction = get_hedges_correction(),
        ci_methods = get_ci_methods(),
        include_se_sd_confusion = if (isTRUE(input$include_se_sd_confusion)) TRUE
      )

      envir <- new.env(parent = globalenv())
      if (rmarkdown::pandoc_available()) {
        out <- rmarkdown::render("report.Rmd", params = params, envir = envir)
      } else {
        # There is no pandoc in the browser. knitr makes a plainer page without it,
        # with the 'litedown' package.
        requireNamespace("litedown")
        envir$params <- params
        out <- knitr::knit2html("report.Rmd", envir = envir, quiet = TRUE,
                                force_v1 = TRUE)
      }

      file.copy(out, file, overwrite = TRUE)
    }
  )
}

shinyApp(ui = ui, server = server)
