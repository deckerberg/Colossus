code_ui <- function(id) {
  shiny::actionButton(shiny::NS(id, "show"), "Equation & R code", class = "btn-sm btn-light")
}

code_server <- function(id, state, page, data, problems) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    copy <- function(target) shiny::tags$button(type = "button", class = "btn btn-outline-primary btn-sm", `data-copy` = target, "Copy")
    shiny::observeEvent(input$show, {
      fit <- if (identical(page(), "results") && !is.null(state$shown)) state$fits[[state$shown]]
      ready <- !is.null(fit) || (!is.null(state$active) && !any(problems()$level == "block"))
      if (!ready) {
        shiny::showNotification("Finish the model first. The Model page lists what is missing.", type = "warning")
        return()
      }
      if (is.null(fit)) {
        title <- "Current model"
        equation <- build_equation(state$spec, data())
        script <- build_script(state$spec, data(), state$sources[[state$active]])
      } else {
        title <- fit_name(fit)
        equation <- fit$equation
        script <- fit_script(fit, state$datasets)
      }
      shiny::showModal(shiny::modalDialog(
        title = title, size = "l", easyClose = TRUE, footer = shiny::modalButton("Close"),
        bslib::navset_tab(
          bslib::nav_panel("Equation", shiny::div(id = ns("eq"), class = "equation", shiny::HTML(equation)), copy(ns("eq"))),
          bslib::nav_panel("R code", shiny::tags$pre(id = ns("r"), class = "code", script), copy(ns("r")))
        )
      ))
    })
  })
}
