gui_ui <- function() {
  theme <- bslib::bs_theme(version = 5, primary = "#1f5f7a", "border-radius" = "4px", "font-size-base" = "0.95rem")
  bslib::page_navbar(
    title = "Colossus", id = "page", theme = theme, fillable = FALSE, window_title = "Colossus",
    header = shiny::tags$head(
      shiny::tags$link(rel = "stylesheet", href = "app.css"),
      shiny::tags$script(src = "app.js")
    ),
    bslib::nav_panel("Data", value = "data", data_ui("data")),
    bslib::nav_panel("Person-years", value = "pyears", pyears_ui("pyears")),
    bslib::nav_panel("Model", value = "model", model_ui("model")),
    bslib::nav_panel("Results", value = "results", results_ui("results")),
    bslib::nav_spacer(),
    bslib::nav_item(code_ui("code")),
    bslib::nav_menu(
      "Session", align = "right",
      bslib::nav_item(shiny::downloadLink("save", "Save session")),
      bslib::nav_item(shiny::actionLink("open", "Open session")),
      bslib::nav_item(shiny::actionLink("quit", "Quit"))
    )
  )
}

gui_server <- function(input, output, session) {
  state <- shiny::reactiveValues(
    datasets = list(), sources = list(), active = NULL, spec = new_spec("cox"),
    fits = list(), job = NULL, note = NULL, shown = NULL, count = 0
  )
  given <- shiny::getShinyOption("colossus_gui_data")
  if (!is.null(given)) {
    name <- shiny::getShinyOption("colossus_gui_name", "data")
    shiny::isolate(add_dataset(state, as_dataset(given), name, name))
  }

  data <- shiny::reactive({
    shiny::req(state$active)
    state$datasets[[state$active]]
  })
  problems <- shiny::reactive(check_spec(state$spec, data()))
  can_fit <- shiny::reactive(!is.null(state$active) && !any(problems()$level %in% c("block", "ask")))

  data_server("data", state)
  pyears_server("pyears", state, data)
  model_server("model", state, data, problems, can_fit)
  results_server("results", state)
  code_server("code", state, shiny::reactive(input$page), data, problems)

  shiny::observeEvent(state$spec, priority = 100, {
    spec <- arrange_rows(state$spec)
    if (!identical(spec, state$spec)) state$spec <- spec
  })

  # Collect finished background jobs
  shiny::observe({
    job <- state$job
    if (is.null(job)) return()
    status <- job_status(job)
    if (status == "running") return(shiny::invalidateLater(300, session))
    state$job <- NULL
    if (status == "cancelled") return()
    out <- job_result(job)
    if (status == "failed") {
      state$note <- out
      return()
    }
    shiny::isolate({
      if (job$kind == "fit") {
        state$count <- state$count + 1
        out <- c(out, job$extra, list(number = state$count, bounds = list()))
        state$fits <- c(state$fits, stats::setNames(list(out), state$count))
        state$shown <- as.character(state$count)
        shiny::updateNavbarPage(session, "page", selected = "results")
      } else {
        fits <- state$fits
        fits[[job$extra$fit]]$bounds <- utils::modifyList(fits[[job$extra$fit]]$bounds, out)
        state$fits <- fits
      }
    })
  })

  output$save <- shiny::downloadHandler(
    filename = function() paste0("colossus-session-", Sys.Date(), ".json"),
    content = function(file) {
      specs <- c(lapply(unname(state$fits), function(f) f$spec), list(state$spec))
      save_session(file, specs, state$sources, state$active)
    }
  )
  shiny::observeEvent(input$open, {
    shiny::showModal(shiny::modalDialog(
      title = "Open session", easyClose = TRUE, footer = shiny::modalButton("Close"),
      shiny::fileInput("session_file", "Session file (.json)", accept = ".json"),
      shiny::p(class = "text-muted", "Restores your last model and reloads its data files. Fits need to be run again.")
    ))
  })
  shiny::observeEvent(input$session_file, {
    tryCatch(
      {
        saved <- load_session(input$session_file$datapath)
        opened <- character()
        loaded <- function(source) {
          at <- which(vapply(state$sources, identical, NA, source))
          if (length(at)) state$datasets[[names(state$sources)[at[1]]]]
        }
        for (name in names(saved$sources)) {
          here <- names(state$sources)[vapply(state$sources, identical, NA, saved$sources[[name]])]
          if (length(here)) {
            opened[name] <- here[1]
          } else {
            tryCatch(
              opened[name] <- add_dataset(state, open_source(saved$sources[[name]], loaded), name, saved$sources[[name]]),
              error = function(e) {
                shiny::showNotification(paste0(name, " could not be opened. ", conditionMessage(e)), type = "warning", duration = NULL)
              }
            )
          }
        }
        if (!is.null(saved$active)) {
          if (saved$active %in% names(opened)) {
            state$active <- opened[[saved$active]]
          } else if (!is.null(state$active)) {
            shiny::showNotification(
              paste0("This model was saved with ", saved$active, ", but is now using ", state$active, "."), type = "warning", duration = NULL
            )
          }
        }
        state$spec <- saved$specs[[length(saved$specs)]]
        shiny::removeModal()
        shiny::updateNavbarPage(session, "page", selected = "model")
      },
      error = function(e) shiny::showNotification(conditionMessage(e), type = "error")
    )
  })
  shiny::observeEvent(input$quit, {
    session$sendCustomMessage("closed", list())
    shiny::stopApp()
  })
  session$onSessionEnded(function() {
    job <- shiny::isolate(state$job)
    if (!is.null(job)) cancel_job(job)
  })
}

add_dataset <- function(state, data, name, source) {
  name <- utils::tail(make.unique(c(names(state$datasets), name), sep = " "), 1)
  state$datasets[[name]] <- data
  state$sources[[name]] <- source
  state$active <- name
  if (!identical(state$spec$missing, "ask")) state$spec$missing <- "ask"
  if (!is.null(attr(data, "notes")) && !is.null(shiny::getDefaultReactiveDomain())) {
    shiny::showNotification(paste0(name, ": ", paste(attr(data, "notes"), collapse = " ")), type = "warning", duration = NULL)
  }
  name
}

show_number <- function(x, digits = 4) {
  ifelse(is.na(x), "", formatC(x, digits = digits, format = "fg", flag = "#", big.mark = "") |> sub(pattern = "[.]$", replacement = ""))
}

show_p <- function(p) {
  ifelse(is.na(p), "", ifelse(p < 0.001, "< 0.001", formatC(p, digits = 3, format = "f")))
}

html_table <- function(x, right = rep(FALSE, ncol(x)), class = "") {
  cell <- function(tag, content, i) tag(class = if (right[i]) "num", content)
  shiny::div(class = "table-wrap", shiny::tags$table(
    class = paste("table table-sm", class),
    shiny::tags$thead(shiny::tags$tr(lapply(seq_along(x), function(i) cell(shiny::tags$th, names(x)[i], i)))),
    shiny::tags$tbody(lapply(seq_len(nrow(x)), function(r) {
      shiny::tags$tr(lapply(seq_along(x), function(i) cell(shiny::tags$td, x[[i]][[r]], i)))
    }))
  ))
}
