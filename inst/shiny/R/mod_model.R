CONTROL_LABELS <- c(
  maxiter = "Most iterations", step_max = "Largest step", lr = "Learning rate", halfmax = "Half-steps per iteration",
  epsilon = "Smallest parameter change", ll_epsilon = "Smallest log-likelihood change", deriv_epsilon = "Largest first derivative"
)

model_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::uiOutput(ns("page"))
}

model_page <- function(ns) {
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      width = 330,
      shiny::h2("Outcome"),
      shiny::uiOutput(ns("outcome")),
      shiny::h2("Starting model"),
      shiny::uiOutput(ns("starter"))
    ),
    shiny::div(
      class = "model-head", shiny::uiOutput(ns("title")),
      bslib::input_switch(ns("advanced"), "Advanced", FALSE)
    ),
    shiny::uiOutput(ns("table")),
    shiny::div(
      class = "model-actions",
      shiny::actionButton(ns("add"), "Add covariate", class = "btn-outline-primary btn-sm"),
      shiny::uiOutput(ns("combine"), inline = TRUE)
    ),
    shiny::uiOutput(ns("start_note")),
    shiny::uiOutput(ns("equation")),
    shiny::uiOutput(ns("constraints")),
    shiny::tags$details(
      class = "options",
      shiny::tags$summary("Fit options ", shiny::uiOutput(ns("changed"), inline = TRUE)),
      shiny::uiOutput(ns("options"))
    ),
    shiny::uiOutput(ns("problems")),
    shiny::uiOutput(ns("missing_ui")),
    shiny::uiOutput(ns("run"))
  )
}

model_server <- function(id, state, data, problems, can_fit) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    output$page <- shiny::renderUI({
      if (length(state$datasets) == 0) {
        return(shiny::div(class = "empty", shiny::h2("Load data first"), shiny::p("Open a file on the Data page, then build a model here.")))
      }
      model_page(ns)
    })
    shiny::outputOptions(output, "page", suspendWhenHidden = FALSE)

    params <- shiny::reactive({
      covs <- setdiff(covariates(state$spec), "CONST")
      if (!all(needed_columns(state$spec) %in% names(data())) || !all(covs %in% names(data())) || any(too_many_levels(state$spec, data()))) return(NULL)
      param_table(state$spec, data())
    })

    # Outcome columns
    output$outcome <- shiny::renderUI({
      spec <- state$spec
      cols <- names(data())
      lost <- setdiff(spec$cols$strata, cols)
      pick <- function(name, label, value, blank = "Choose a column") {
        gone <- setdiff(value, cols)
        choices <- stats::setNames(c("", gone, cols), c(blank, sprintf("%s (not in data)", gone), cols))
        shiny::selectInput(ns(name), label, choices, selected = if (length(value)) value else "", selectize = FALSE)
      }
      shiny::tagList(
        shiny::radioButtons(ns("family"), NULL, c("Cox" = "cox", "Poisson" = "poisson"), selected = spec$family, inline = TRUE),
        if (spec$family == "cox") {
          shiny::tagList(
            pick("entry", "Entry time (optional)", spec$cols$entry, "None"),
            pick("exit", "Exit time", spec$cols$exit)
          )
        } else {
          pick("pyr", "Person-years", spec$cols$pyr)
        },
        pick("event", if (spec$family == "cox") "Event (0 or 1)" else "Cases", spec$cols$event),
        shiny::selectInput(ns("strata"), "Strata (optional)", stats::setNames(c(lost, cols), c(sprintf("%s (not in data)", lost), cols)), selected = spec$cols$strata, multiple = TRUE)
      )
    })
    set_col <- function(name, value) {
      value <- if (length(value) && all(nzchar(value))) value
      if (identical(state$spec$cols[[name]], value)) return()
      state$spec$cols[name] <- list(value)
    }
    shiny::observeEvent(input$family, {
      if (input$family == state$spec$family) return()
      spec <- state$spec
      spec$family <- input$family
      state$spec <- sync_intercept(spec)
    })
    for (x in c("entry", "exit", "event", "pyr")) {
      local({
        name <- x
        shiny::observeEvent(input[[name]], set_col(name, input[[name]]))
      })
    }
    shiny::observeEvent(input$strata, ignoreNULL = FALSE, ignoreInit = TRUE, {
      value <- if (is.null(input$strata)) character() else input$strata
      if (identical(value, state$spec$cols$strata)) return()
      spec <- state$spec
      spec$cols$strata <- value
      state$spec <- sync_intercept(spec)
    })

    # Starting models
    output$starter <- shiny::renderUI({
      cols <- names(data())
      shiny::tagList(
        shiny::selectInput(ns("template"), "Model", stats::setNames(names(TEMPLATES), TEMPLATES), selected = "linear_err", selectize = FALSE),
        shiny::selectInput(ns("dose"), "Dose", stats::setNames(c("", cols), c("Choose a column", cols)), selectize = FALSE),
        shiny::selectInput(ns("confounders"), "Baseline covariates", cols, multiple = TRUE),
        shiny::conditionalPanel(
          sprintf("input['%s'] == 'err_modifier'", ns("template")),
          shiny::selectInput(ns("modifiers"), "Effect modifiers", cols, multiple = TRUE)
        ),
        shiny::actionButton(ns("build"), "Build model", class = "btn-primary btn-sm"),
        shiny::p(class = "text-muted small", "This replaces the rows on the right. You can edit them afterwards.")
      )
    })
    shiny::observeEvent(input$build, {
      if (!isTRUE(nzchar(input$dose))) {
        shiny::showNotification("Choose a dose column first.", type = "warning")
        return()
      }
      confounders <- setdiff(input$confounders, input$dose)
      modifiers <- if (input$template == "err_modifier") setdiff(input$modifiers, input$dose) else character()
      spec <- apply_template(state$spec, input$template, input$dose, confounders, modifiers)
      spec$rows <- lapply(spec$rows, function(r) {
        r$categorical <- r$categorical || is_group(r$covariate)
        r
      })
      state$spec <- spec
    })
    is_group <- function(col) {
      x <- data()[[col]]
      !is.null(x) && !is.numeric(x)
    }

    # Model table. Edits arrive as one event naming the row and field.
    output$title <- shiny::renderUI({
      label <- if (length(state$spec$rows) == 0) "New model" else if (state$spec$template == "custom") "Custom model" else TEMPLATES[[state$spec$template]]
      shiny::h1(label)
    })
    output$table <- shiny::renderUI({
      spec <- state$spec
      if (length(spec$rows) == 0) {
        return(shiny::div(class = "empty small", "Choose a starting model, or add covariates one at a time."))
      }
      redraw()
      model_table(spec, params(), data(), problems(), isTRUE(input$advanced), ns("edit"))
    })
    redraw <- shiny::reactiveVal(0)
    shiny::observeEvent(input$edit, {
      spec <- state$spec
      if (input$edit$field == "start" && is.na(suppressWarnings(as.numeric(input$edit$value)))) {
        shiny::showNotification("Starting values must be numbers, with a point for decimals, such as 0.5. The old value was kept.", type = "warning")
        redraw(redraw() + 1)
        return()
      }
      i <- which(vapply(spec$rows, function(r) r$id == input$edit$row, NA))
      if (length(i) != 1) return()
      spec <- edit_row(spec, i, input$edit$field, as.integer(input$edit$k), input$edit$value, params(), is_group)
      if (identical(spec, state$spec)) return()
      spec$template <- "custom"
      state$spec <- spec
    })
    shiny::observeEvent(input$add, {
      spec <- state$spec
      used <- needed_columns(spec)
      usable <- Filter(function(x) !is_group(x) || data.table::uniqueN(data()[[x]]) <= MAX_LEVELS, names(data()))
      new <- c(setdiff(usable, used), usable, names(data()))[1]
      row <- new_row(0, "loglinear", new, categorical = is_group(new))
      first <- length(spec$rows) == 0
      spec$rows <- c(spec$rows, list(row))
      if (first) spec <- sync_intercept(spec)
      spec$template <- "custom"
      state$spec <- spec
    })

    output$combine <- shiny::renderUI({
      spec <- state$spec
      terms <- unique(vapply(spec$rows, function(r) r$term, 1L))
      if (length(terms) < 2) return()
      codes <- if (isTRUE(input$advanced)) names(COMBINE) else unique(c("ME", spec$combine))
      shiny::div(
        class = "combine",
        shiny::selectInput(ns("combine_type"), "Combine terms by", stats::setNames(codes, COMBINE[codes]), selected = spec$combine, selectize = FALSE),
        if (spec$combine == "GMIX") {
          types <- gmix_types(spec, length(terms))
          shiny::tagList(
            shiny::numericInput(ns("theta"), "Mixture (0 to 1)", spec$gmix$theta, 0, 1, 0.1, width = "130px"),
            lapply(seq_along(types), function(i) {
              shiny::selectInput(ns(paste0("gmix", i)), paste("Term", i), c("Excess" = "e", "Relative" = "r"), selected = types[i], width = "120px", selectize = FALSE)
            })
          )
        }
      )
    })
    change <- function(expr) {
      spec <- expr(state$spec)
      if (!identical(spec, state$spec)) state$spec <- spec
    }
    shiny::observeEvent(input$combine_type, change(function(spec) {
      if (spec$combine != input$combine_type) {
        spec$combine <- input$combine_type
        spec$template <- "custom"
      }
      spec
    }))
    shiny::observeEvent(input$theta, change(function(spec) {
      if (isTRUE(input$theta >= 0 && input$theta <= 1)) spec$gmix$theta <- input$theta
      spec
    }))
    shiny::observe({
      types <- unlist(lapply(1:20, function(i) input[[paste0("gmix", i)]]))
      shiny::isolate(if (length(types) && state$spec$combine == "GMIX") {
        change(function(spec) {
          n <- length(unique(vapply(spec$rows, function(r) r$term, 1L))) - 1
          if (length(types) >= n) spec$gmix$types <- types[seq_len(n)]
          spec
        })
      })
    })

    output$equation <- shiny::renderUI({
      if (is.null(params()) || nrow(params()) == 0) return()
      shiny::div(class = "equation", shiny::HTML(build_equation(state$spec, data())))
    })

    output$start_note <- shiny::renderUI({
      if (!is.null(params()) && uses_multi_start(state$spec, params())) {
        shiny::p(class = "text-muted small", "Slopes you haven't changed are also tried at 0.2 and 5 times the value shown. Values you type are used as they are.")
      }
    })

    # Constraints
    output$constraints <- shiny::renderUI({
      spec <- state$spec
      if (!isTRUE(input$advanced) && length(spec$constraints) == 0) return()
      pars <- params()
      if (is.null(pars) || nrow(pars) == 0) return()
      choices <- stats::setNames(pars$key, paste0("\u03b2", seq_len(nrow(pars)), " ", pars$label))
      show <- function(x) {
        at <- match(names(x$coef), pars$key)
        paste(paste0(x$coef, "\u00b7", ifelse(is.na(at), "(removed)", paste0("\u03b2", at)), collapse = " + "), "=", x$value)
      }
      shiny::div(
        class = "constraints",
        shiny::h2("Constraints"),
        lapply(seq_along(spec$constraints), function(i) {
          shiny::div(class = "constraint", show(spec$constraints[[i]]), shiny::tags$button(
            type = "button", class = "btn btn-link btn-sm", `data-pick` = i, `data-target` = ns("con_remove"), "Remove"
          ))
        }),
        shiny::div(
          class = "con-form",
          shiny::numericInput(ns("con_ca"), "Weight", 1, width = "90px"),
          shiny::selectInput(ns("con_a"), "Parameter", choices, width = "190px", selectize = FALSE),
          shiny::numericInput(ns("con_cb"), "Weight", -1, width = "90px"),
          shiny::selectInput(ns("con_b"), "Parameter", choices, selected = utils::tail(pars$key, 1), width = "190px", selectize = FALSE),
          shiny::numericInput(ns("con_v"), "Equals", 0, width = "90px"),
          shiny::actionButton(ns("con_add"), "Add", class = "btn-outline-primary btn-sm")
        )
      )
    })
    shiny::observeEvent(input$con_add, {
      coef <- c(input$con_ca, input$con_cb)
      if (anyNA(coef) || is.na(input$con_v) || input$con_a == input$con_b) {
        shiny::showNotification("Choose two different parameters and fill in every number.", type = "warning")
        return()
      }
      names(coef) <- c(input$con_a, input$con_b)
      coef <- coef[coef != 0]
      if (length(coef) == 0) return()
      state$spec$constraints <- c(state$spec$constraints, list(list(coef = coef, value = input$con_v)))
    })
    shiny::observeEvent(input$con_remove, {
      state$spec$constraints <- state$spec$constraints[-as.integer(input$con_remove)]
    })

    # Fit options
    output$options <- shiny::renderUI({
      now <- shiny::isolate(utils::modifyList(default_control(), state$spec$control))
      shiny::tagList(
        shiny::div(
          class = "option-grid",
          lapply(names(CONTROL_LABELS), function(x) shiny::numericInput(ns(paste0("ctl_", x)), CONTROL_LABELS[[x]], now[[x]], min = 0)),
          if (state$spec$family == "cox") {
            shiny::selectInput(ns("ctl_ties"), "Tied event times", c("Breslow" = "breslow", "Efron" = "efron"), selected = now$ties, selectize = FALSE)
          }
        ),
        shiny::p(class = "text-muted small", "Fits use one core. Colossus 1.6.4 can give wrong Cox results on several.")
      )
    })
    shiny::outputOptions(output, "options", suspendWhenHidden = FALSE)
    for (x in c(names(CONTROL_LABELS), "ties")) {
      local({
        name <- x
        shiny::observeEvent(input[[paste0("ctl_", name)]], change(function(spec) {
          value <- input[[paste0("ctl_", name)]]
          if (name != "ties" && !isTRUE(value > 0)) return(spec)
          spec$control[[name]] <- if (!isTRUE(all.equal(value, default_control()[[name]], tolerance = 1e-12))) value
          spec
        }))
      })
    }
    output$changed <- shiny::renderUI({
      n <- length(state$spec$control)
      if (n) shiny::span(class = "badge text-bg-warning", paste(n, "changed"))
    })

    # Problems, missing values, fitting
    output$problems <- shiny::renderUI({
      found <- problems()
      found <- found[found$level != "ask", ]
      if (nrow(found) == 0) return()
      shiny::tags$ul(class = "problems", lapply(seq_len(nrow(found)), function(i) {
        shiny::tags$li(
          class = if (found$code[i] %in% c("no_outcome", "no_rows")) "todo" else found$level[i], found$message[i],
          if (found$code[i] == "fixed_param_err") shiny::actionButton(ns("two_term"), "Use two-term form", class = "btn-primary btn-sm")
        )
      }))
    })
    shiny::observeEvent(input$two_term, state$spec <- rewrite_two_term(state$spec))
    output$missing_ui <- shiny::renderUI({
      if (!all(needed_columns(state$spec) %in% names(data()))) return()
      count <- missing_counts(state$spec, data())
      if (length(count) == 0) return()
      chosen <- if ("missing_values" %in% problems()$code) "ask" else state$spec$missing
      shiny::div(
        class = "missing", shiny::strong(missing_text(count)),
        shiny::radioButtons(
          ns("missing"), NULL,
          c("Drop those rows" = "drop", "Treat missing covariates as 0 (rows without an outcome are still dropped)" = "zero"),
          selected = if (chosen == "ask") character() else chosen
        )
      )
    })
    shiny::observeEvent(input$missing, change(function(spec) {
      choose_missing(spec, data(), input$missing)
    }))
    output$run <- shiny::renderUI({
      job <- state$job
      if (!is.null(job)) {
        return(shiny::div(
          class = "run", shiny::div(class = "spinner-border spinner-border-sm", role = "status"),
          if (job$kind == "fit") "Fitting" else "Finding likelihood bounds", shiny::textOutput(ns("elapsed"), inline = TRUE),
          shiny::actionButton(ns("cancel"), "Cancel", class = "btn-outline-secondary btn-sm")
        ))
      }
      button <- shiny::actionButton(ns("fit"), "Fit model", class = "btn-primary")
      if (!can_fit()) button <- shiny::tagAppendAttributes(button, disabled = NA)
      shiny::div(
        class = "run", button,
        if (!is.null(state$note)) {
          shiny::div(class = "failed", shiny::strong(state$note$error), shiny::tags$details(shiny::tags$summary("Message from Colossus"), state$note$detail))
        }
      )
    })
    output$elapsed <- shiny::renderText({
      shiny::req(state$job)
      shiny::invalidateLater(1000, session)
      paste0(round(as.numeric(difftime(Sys.time(), state$job$started, units = "secs"))), " s")
    })
    shiny::observeEvent(input$fit, {
      if (!is.null(state$job) || !can_fit()) return()
      state$note <- NULL
      job <- start_fit(state$spec, data())
      job$extra <- list(dataset = state$active, source = state$sources[[state$active]])
      state$job <- job
    })
    shiny::observeEvent(input$cancel, {
      if (is.null(state$job)) return()
      cancel_job(state$job)
      state$job <- NULL
    })
  })
}

edit_row <- function(spec, i, field, k, value, pars, is_group) {
  row <- spec$rows[[i]]
  clear <- function(row) {
    row["start"] <- list(NULL)
    row["fixed"] <- list(NULL)
    row
  }
  if (field == "remove") {
    spec$rows <- spec$rows[-i]
    return(spec)
  }
  if (field == "term") {
    term <- suppressWarnings(as.integer(value))
    if (!is.na(term) && term >= 0) row$term <- term
  } else if (field == "subterm" && value %in% names(SUBTERMS)) {
    row <- clear(row)
    row$subterm <- value
    if (length(SUBTERMS[[value]]$params) > 1) row$categorical <- FALSE
  } else if (field == "covariate") {
    row <- clear(row)
    row$covariate <- value
    row["ref"] <- list(NULL)
    row$categorical <- is_group(value)
  } else if (field == "categorical") {
    row <- clear(row)
    row$categorical <- isTRUE(value)
  } else if (field == "ref") {
    row <- clear(row)
    row$ref <- value
  } else if (field %in% c("start", "fixed") && !is.null(pars)) {
    now <- pars[[field]][pars$row == i]
    value <- if (field == "start") suppressWarnings(as.numeric(value)) else isTRUE(value)
    if (is.na(value) || !k %in% seq_along(now)) return(spec)
    now[k] <- value
    row[[field]] <- now
  }
  spec$rows[[i]] <- row
  spec
}

model_table <- function(spec, pars, data, problems, advanced, target) {
  field <- function(row, name, k = 1) list(`data-row` = row$id, `data-field` = name, `data-k` = k, `data-target` = target)
  pick <- function(row, name, choices, selected, label) {
    options <- lapply(seq_along(choices), function(j) {
      shiny::tags$option(value = choices[[j]], selected = if (choices[[j]] == selected) NA, names(choices)[j])
    })
    do.call(shiny::tags$select, c(list(class = "form-select form-select-sm", `aria-label` = label, options), field(row, name)))
  }
  box <- function(row, name, value, label, k = 1) {
    do.call(shiny::tags$input, c(list(type = "checkbox", class = "form-check-input", `aria-label` = label, checked = if (isTRUE(value)) NA), field(row, name, k)))
  }
  cols <- c(names(data), "CONST")
  names(cols) <- c(names(data), "Intercept")
  body <- lapply(seq_along(spec$rows), function(i) {
    row <- spec$rows[[i]]
    show <- vapply(SUBTERMS, function(s) advanced || !s$advanced, NA) | names(SUBTERMS) == row$subterm
    subs <- stats::setNames(names(SUBTERMS)[show], vapply(SUBTERMS[show], function(s) s$label, ""))
    covs <- if (row$covariate %in% cols) cols else c(stats::setNames(row$covariate, paste(row$covariate, "(not in data)")), cols)
    mine <- if (is.null(pars)) NULL else which(pars$row == i)
    level <- problems$level[problems$row %in% i]
    const <- row$covariate == "CONST"
    group <- isTRUE(row$categorical)
    many <- length(mine) > 12
    shiny::tags$tr(
      class = if ("block" %in% level) "has-block" else if ("warn" %in% level) "has-warn",
      shiny::tags$td(do.call(shiny::tags$input, c(list(type = "number", min = 0, step = 1, class = "form-control form-control-sm term", value = row$term, `aria-label` = "Term"), field(row, "term")))),
      shiny::tags$td(pick(row, "subterm", subs, row$subterm, "Subterm")),
      shiny::tags$td(pick(row, "covariate", covs, row$covariate, "Covariate")),
      shiny::tags$td(
        if (!const && length(SUBTERMS[[row$subterm]]$params) == 1) box(row, "categorical", group, "Categorical"),
        if (group && row$covariate %in% names(data) && !too_many_levels(list(rows = list(row)), data)) {
          lev <- row_levels(row, data, kept_rows(spec, data))
          if (length(lev) > 1 && length(lev) <= 200) {
            all <- sort(lev)
            shiny::tags$label(class = "ref", "Reference", pick(row, "ref", stats::setNames(all, all), lev[1], "Reference level"))
          }
        }
      ),
      shiny::tags$td(class = "params", if (many) paste(length(mine), "categories") else lapply(seq_along(mine), function(k) {
        p <- pars[mine[k], ]
        shiny::div(
          class = "param", shiny::span(class = "beta", shiny::HTML(paste0("\u03b2<sub>", mine[k], "</sub>"))),
          if (length(mine) > 1) shiny::span(class = "param-name", if (group) sub("^.* = ", "", p$label) else SUBTERMS[[row$subterm]]$params[k]),
          do.call(shiny::tags$input, c(list(type = "text", inputmode = "decimal", class = "form-control form-control-sm start", value = format(p$start, digits = 6), `aria-label` = paste("Start value for", p$label)), field(row, "start", k))),
          shiny::tags$label(class = "fix", box(row, "fixed", p$fixed, paste("Fix", p$label), k), "Fixed")
        )
      })),
      shiny::tags$td(do.call(shiny::tags$button, c(list(type = "button", class = "btn btn-link btn-sm", `aria-label` = paste("Remove", row$covariate), "Remove"), field(row, "remove"))))
    )
  })
  shiny::div(class = "table-wrap", shiny::tags$table(
    class = "table model-table",
    shiny::tags$thead(shiny::tags$tr(lapply(c("Term", "Subterm", "Covariate", "Categorical", "Starting value", ""), shiny::tags$th))),
    shiny::tags$tbody(body)
  ))
}
