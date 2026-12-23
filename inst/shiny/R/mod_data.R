data_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      width = 330,
      shiny::h2("Open a file"),
      shiny::textInput(ns("path"), "Folder", value = path.expand("~")),
      shiny::uiOutput(ns("files")),
      shiny::p(class = "text-muted small", "CSV, RDS or SAS (.sas7bdat). Files stay on this computer."),
      shiny::actionButton(ns("example"), "Use example data", class = "btn-outline-primary btn-sm")
    ),
    shiny::uiOutput(ns("view"))
  )
}

data_server <- function(id, state) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    folder <- shiny::reactiveVal(path.expand("~"))

    shiny::observeEvent(input$path, {
      path <- path.expand(trimws(input$path))
      if (dir.exists(path)) folder(normalizePath(path, winslash = "/"))
    })
    output$files <- shiny::renderUI({
      files <- list_dir(folder())
      item <- function(label, path, class) {
        shiny::tags$li(shiny::tags$button(
          type = "button", class = paste("file-item", class), `data-pick` = path, `data-target` = ns("pick"), label
        ))
      }
      up <- dirname(folder())
      shiny::tags$ul(
        class = "file-list",
        if (up != folder()) item("Up one folder", up, "is-up"),
        lapply(seq_len(nrow(files)), function(i) {
          item(files$name[i], file.path(folder(), files$name[i]), if (files$is_dir[i]) "is-dir" else "is-file")
        }),
        if (nrow(files) == 0) shiny::tags$li(class = "text-muted small", "No data files here.")
      )
    })
    shiny::observeEvent(input$pick, {
      if (dir.exists(input$pick)) {
        folder(input$pick)
        shiny::updateTextInput(session, "path", value = input$pick)
        return()
      }
      load_file(input$pick)
    })
    load_file <- function(path) {
      tryCatch(
        add_dataset(state, read_dataset(path), basename(path), path),
        error = function(e) shiny::showNotification(conditionMessage(e), type = "error", duration = 10)
      )
    }
    shiny::observeEvent(input$example, {
      load_file(example_file())
    })
    shiny::observeEvent(input$active, state$active <- input$active)

    output$view <- shiny::renderUI({
      if (is.null(state$active)) {
        return(shiny::div(class = "empty", shiny::h2("No data yet"), shiny::p("Open a file, or use the example data to try things out.")))
      }
      data <- state$datasets[[state$active]]
      cols <- summarise_columns(data)
      names(cols) <- c("Column", "Type", "Missing", "Minimum", "Maximum", "Distinct values")
      head <- as.data.frame(utils::head(data, 8))
      head[] <- lapply(head, format)
      shiny::tagList(
        shiny::selectInput(ns("active"), "Dataset", names(state$datasets), selected = state$active, width = "420px"),
        if (identical(state$sources[[state$active]], example_file())) {
          shiny::p(class = "text-muted", "Simulated data, for practice only.")
        },
        shiny::p(shiny::strong(format(nrow(data), big.mark = ",")), " rows, ", shiny::strong(ncol(data)), " columns"),
        shiny::h2("Columns"),
        html_table(cols, right = c(FALSE, FALSE, TRUE, TRUE, TRUE, TRUE)),
        shiny::h2("First rows"),
        html_table(head, right = vapply(data, is.numeric, NA))
      )
    })
  })
}
