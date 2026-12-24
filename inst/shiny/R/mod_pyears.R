LIVE_ROWS <- 2e5
SPLIT_SLOTS <- 6
FEW_CASES <- 5

pyears_ui <- function(id) shiny::uiOutput(shiny::NS(id, "page"))

pyears_page <- function(ns) {
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      width = 330,
      shiny::h2("Cases and time"), shiny::uiOutput(ns("outcome")),
      shiny::h2("Split by"), shiny::uiOutput(ns("splits")),
      shiny::uiOutput(ns("add_ui")),
      shiny::uiOutput(ns("mode_ui"))
    ),
    shiny::div(class = "model-head", shiny::h1("Person-years table"), shiny::uiOutput(ns("view_ui"))),
    shiny::div(
      class = "stack", shiny::uiOutput(ns("problems")), shiny::uiOutput(ns("refresh")), shiny::uiOutput(ns("account")),
      shiny::uiOutput(ns("use")), shiny::uiOutput(ns("levels")), shiny::uiOutput(ns("grid"))
    )
  )
}

# First guess at the columns, from the current model and then from common names
guess_pyears <- function(spec, data) {
  pick <- function(now, pattern) {
    if (length(now) && now %in% names(data)) return(now)
    hit <- grep(pattern, names(data), ignore.case = TRUE, value = TRUE)
    hit <- Filter(function(x) is.numeric(data[[x]]), hit)
    if (length(hit) == 1) hit
  }
  py <- new_pyears(
    event = pick(spec$cols$event, "^(case|cases|event|events|status)$"),
    entry = pick(spec$cols$entry, "^(entry|start)"), exit = pick(spec$cols$exit, "^(exit|stop|end)")
  )
  # A status column may hold causes rather than cases
  if (identical(tolower(py$event), "status") && any(data[[py$event]] > 1, na.rm = TRUE)) py["event"] <- list(NULL)
  if (length(py$entry) == 0 || length(py$exit) == 0) {
    pyr <- pick(spec$cols$pyr, "^(pyr|py|person_?years)$")
    if (length(pyr)) {
      py["entry"] <- py["exit"] <- list(NULL)
      py$pyr <- pyr
    }
  }
  dose <- pick(NULL, "dose")
  if (length(dose) && !dose %in% pyears_columns(py)) py$splits <- list(suggest_split(dose, data, py$event))
  suggest_ages(py, data)
}
suggest_ages <- function(py, data) {
  ready <- length(py$pyr) == 0 && length(py$entry) && length(py$exit) && is.numeric(data[[py$entry]]) && is.numeric(data[[py$exit]])
  py$time <- list(cuts = if (ready) suggest_time(data[[py$entry]], data[[py$exit]]))
  py$mode <- if (ready) default_mode(py, data) else "whole"
  py
}
cuts_text <- function(cuts) paste(vapply(cuts, function(x) format(x, digits = 15, trim = TRUE, scientific = FALSE), ""), collapse = ", ")

pyears_server <- function(id, state) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    py <- shiny::reactiveVal(new_pyears())
    slots <- shiny::reactiveVal(integer())
    bad <- shiny::reactiveVal(character())
    redraw <- shiny::reactiveVal(0)
    shown <- shiny::reactiveVal(NULL)

    # The table is always made from the original file, also when a dataset made here is in use
    made <- shiny::reactive(if (length(state$active)) Filter(is_made, state$sources[state$active])[1][[1]])
    base <- shiny::reactive({
      from <- made()$from
      here <- if (!is.null(from)) names(state$sources)[vapply(state$sources, identical, NA, from)]
      if (length(here)) here[1] else state$active
    })
    data <- shiny::reactive({
      shiny::req(base())
      state$datasets[[base()]]
    })

    # Replace the settings and draw the controls again
    reset <- function(new) {
      py(new)
      slots(seq_along(new$splits))
      bad(character())
      redraw(redraw() + 1)
    }
    shiny::observeEvent(state$active, {
      now <- py()
      if (!identical(base(), state$active)) {
        used <- plain_pyears(made()$pyears)
        if (!identical(used, plain_pyears(now))) reset(used)
        return()
      }
      if (length(now$event) && all(pyears_columns(now) %in% names(data()))) return()
      shown(NULL)
      reset(guess_pyears(state$spec, data()))
    })

    output$page <- shiny::renderUI({
      if (length(state$datasets) == 0) {
        return(shiny::div(class = "empty", shiny::h2("Load data first"), shiny::p("Open a file on the Data page, then build a table here.")))
      }
      pyears_page(ns)
    })
    shiny::outputOptions(output, "page", suspendWhenHidden = FALSE)

    # Cases and time
    output$outcome <- shiny::renderUI({
      redraw()
      now <- shiny::isolate(py())
      cols <- names(data())
      pick <- function(name, label, value) {
        shiny::selectInput(ns(name), label, stats::setNames(c("", cols), c("Choose a column", cols)), selected = if (length(value)) value else "", selectize = FALSE)
      }
      by_column <- length(now$pyr) > 0 || identical(now$basis, "pyr")
      shiny::tagList(
        pick("event", "Cases or event", now$event),
        shiny::radioButtons(ns("basis"), "Time from", c("Start and end" = "ages", "Person-years column" = "pyr"), selected = if (by_column) "pyr" else "ages", inline = TRUE),
        if (by_column) {
          pick("pyr", "Person-years", now$pyr)
        } else {
          shiny::tagList(pick("entry", "Start, such as age at entry", now$entry), pick("exit", "End, such as age at exit", now$exit))
        }
      )
    })
    shiny::observeEvent(input$basis, {
      now <- py()
      if ((length(now$pyr) > 0 || identical(now$basis, "pyr")) == (input$basis == "pyr")) return()
      now["entry"] <- now["exit"] <- now["pyr"] <- list(NULL)
      now$basis <- input$basis
      now$time <- list(cuts = NULL)
      now$mode <- "whole"
      reset(now)
    })
    for (x in c("event", "entry", "exit", "pyr")) {
      local({
        name <- x
        shiny::observeEvent(input[[name]], {
          value <- if (nzchar(input[[name]])) input[[name]]
          now <- py()
          if (identical(now[[name]], value)) return()
          now[name] <- list(value)
          if (name %in% c("entry", "exit")) {
            now <- suggest_ages(now, data())
            return(reset(now))
          }
          py(now)
        })
      })
    }

    # Splits. Each one keeps its slot, so its inputs keep their names.
    split_card <- function(title, slot, text, extra = NULL, remove = TRUE) {
      link <- function(target, label) {
        shiny::tags$button(type = "button", class = "btn btn-link btn-sm", `data-pick` = slot, `data-target` = ns(target), label)
      }
      shiny::div(
        class = "split-card",
        shiny::div(class = "split-head", shiny::strong(title), if (remove) link("remove", "Remove")),
        if (!is.null(text)) {
          shiny::tagList(
            shiny::textAreaInput(ns(paste0("cuts", slot)), "Cut points", text, placeholder = "such as 40, 50, 60", rows = if (nchar(text) > 28) 2 else 1, resize = "vertical"),
            shiny::uiOutput(ns(paste0("note", slot))),
            link("suggest", "Suggest")
          )
        },
        extra
      )
    }
    output$splits <- shiny::renderUI({
      redraw()
      now <- shiny::isolate(py())
      at <- shiny::isolate(slots())
      shiny::tagList(
        if (length(now$pyr) == 0 && length(now$entry)) {
          split_card(if (time_word(now) == "age") "Age" else "Time", 0, cuts_text(now$time$cuts), remove = FALSE)
        },
        lapply(seq_along(now$splits), function(i) {
          s <- now$splits[[i]]
          x <- data()[[s$col]]
          split_card(s$col, at[i], if (!s$values) cuts_text(s$cuts), extra = shiny::tagList(
            if (!s$values && any(x == 0, na.rm = TRUE)) shiny::checkboxInput(ns(paste0("zero", at[i])), "Keep 0 as its own group", s$zero),
            if (is.numeric(x)) shiny::checkboxInput(ns(paste0("bands", at[i])), "Use cut points", !s$values),
            if (s$values) shiny::p(class = "text-muted small", paste(data.table::uniqueN(x, na.rm = TRUE), "groups"))
          ))
        })
      )
    })
    set_split <- function(slot, change, again = FALSE) {
      now <- py()
      i <- match(slot, slots())
      if (is.na(i)) return()
      s <- change(now$splits[[i]])
      if (identical(s, now$splits[[i]])) return()
      now$splits[[i]] <- s
      py(now)
      if (again) {
        bad(setdiff(bad(), as.character(slot)))
        redraw(redraw() + 1)
      }
    }
    for (x in 0:SPLIT_SLOTS) {
      local({
        slot <- x
        cuts <- shiny::debounce(shiny::reactive(input[[paste0("cuts", slot)]]), 500)
        shiny::observeEvent(cuts(), {
          if (if (slot > 0) !slot %in% slots() else length(py()$entry) == 0) return()
          text <- trimws(cuts())
          value <- if (nzchar(text)) parse_cuts(text)
          wrong <- is.null(value) && (nzchar(text) || slot > 0)
          bad(if (wrong) union(bad(), as.character(slot)) else setdiff(bad(), as.character(slot)))
          if (wrong) return()
          if (slot > 0) return(set_split(slot, function(s) {
            if (!s$values) s$cuts <- value
            s
          }))
          now <- py()
          if (identical(now$time$cuts, value)) return()
          now$time <- list(cuts = value)
          py(now)
        })
        output[[paste0("note", slot)]] <- shiny::renderUI({
          if (as.character(slot) %in% bad()) shiny::p(class = "failed small", "Use increasing numbers with commas between, such as 0.1, 0.5, 1.")
        })
        if (slot > 0) {
          shiny::observeEvent(input[[paste0("zero", slot)]], set_split(slot, function(s) {
            s$zero <- isTRUE(input[[paste0("zero", slot)]])
            s
          }))
          shiny::observeEvent(input[[paste0("bands", slot)]], set_split(slot, again = TRUE, function(s) {
            use <- isTRUE(input[[paste0("bands", slot)]])
            if (use != s$values) return(s)
            if (!use) return(value_split(s$col))
            new <- suggest_split(s$col, data(), py()$event)
            if (new$values) band_split(s$col, utils::tail(sort(unique(data()[[s$col]])), -1)) else new
          }))
        }
      })
    }
    shiny::observeEvent(input$suggest, {
      slot <- as.integer(input$suggest)
      if (slot == 0) {
        mode <- py()$mode
        now <- suggest_ages(py(), data())
        now$mode <- mode
        py(now)
      } else {
        i <- match(slot, slots())
        now <- py()
        now$splits[[i]] <- suggest_split(now$splits[[i]]$col, data(), now$event)
        py(now)
      }
      bad(setdiff(bad(), as.character(slot)))
      redraw(redraw() + 1)
    })
    shiny::observeEvent(input$remove, {
      i <- match(as.integer(input$remove), slots())
      if (is.na(i)) return()
      now <- py()
      now$splits <- now$splits[-i]
      py(now)
      bad(setdiff(bad(), input$remove))
      slots(slots()[-i])
      redraw(redraw() + 1)
    })
    output$add_ui <- shiny::renderUI({
      now <- py()
      if (length(now$splits) >= SPLIT_SLOTS) return()
      cols <- setdiff(names(data()), pyears_columns(now))
      shiny::selectInput(ns("add"), NULL, stats::setNames(c("", cols), c("Add a split", cols)), selectize = FALSE)
    })
    shiny::observeEvent(input$add, {
      if (!nzchar(input$add)) return()
      now <- py()
      if (input$add %in% pyears_columns(now)) return()
      now$splits <- c(now$splits, list(suggest_split(input$add, data(), now$event)))
      slots(c(slots(), setdiff(seq_len(SPLIT_SLOTS), slots())[1]))
      py(now)
      redraw(redraw() + 1)
    })

    output$mode_ui <- shiny::renderUI({
      now <- py()
      if (!has_time(now)) return()
      word <- time_word(now)
      shiny::radioButtons(
        ns("mode"), "Each record", selected = now$mode,
        stats::setNames(c("whole", "split"), c(paste("Stays whole, by", word, "at its start"), paste("Is split where it crosses", if (word == "age") "an age" else "a time", "cut point")))
      )
    })
    shiny::observeEvent(input$mode, {
      now <- py()
      if (identical(now$mode, input$mode) || !has_time(now)) return()
      now$mode <- input$mode
      py(now)
    })

    # The table
    problems <- shiny::reactive({
      shiny::req(base())
      check_pyears(py(), data())
    })
    ready <- shiny::reactive(length(bad()) == 0 && !any(problems()$level == "block"))
    live <- shiny::reactive(nrow(data()) <= LIVE_ROWS)
    current <- shiny::reactive(list(py = py(), dataset = base()))
    build <- function() {
      now <- current()
      out <- tryCatch(person_years(now$py, data()), error = function(e) {
        shiny::showNotification(paste("The table could not be made.", conditionMessage(e)), type = "error", duration = 10)
        NULL
      })
      if (!is.null(out)) shown(c(out, now))
    }
    shiny::observe({
      if (is.null(state$active) || !ready() || !live()) return()
      current()
      shiny::isolate(build())
    })
    shiny::observeEvent(input$update, if (ready()) build())
    fresh <- shiny::reactive(!is.null(shown()) && identical(shown()[c("py", "dataset")], current()))
    usable <- shiny::reactive(ready() && fresh())

    output$problems <- shiny::renderUI({
      found <- problems()
      if (nrow(found) == 0) return()
      shiny::tags$ul(class = "problems", lapply(seq_len(nrow(found)), function(i) {
        shiny::tags$li(class = if (found$code[i] %in% c("no_outcome", "no_splits", "no_cuts")) "todo" else found$level[i], found$message[i])
      }))
    })
    output$refresh <- shiny::renderUI({
      if (live() || !ready() || fresh()) return()
      shiny::div(
        class = "run", shiny::actionButton(ns("update"), if (is.null(shown())) "Make table" else "Update table", class = "btn-primary"),
        shiny::span(class = "text-muted", "Large file, so this can take a few seconds.")
      )
    })
    output$view_ui <- shiny::renderUI({
      if (is.null(shown())) return()
      shiny::radioButtons(ns("view"), NULL, c("Cases" = "cases", "Rate" = "rate"), inline = TRUE)
    })
    layout <- shiny::reactive({
      shiny::req(shown())
      grid_layout(shown()$names, shown()$py)
    })
    output$levels <- shiny::renderUI({
      extra <- layout()$extra
      if (length(extra) == 0) return()
      shiny::div(class = "level-row", lapply(seq_along(extra), function(i) {
        values <- as.character(sort(unique(shown()$cells[[extra[i]]])))
        shiny::selectInput(ns(paste0("level", i)), layout()$label[[extra[i]]], stats::setNames(c("", values), c("All", values)), selectize = FALSE, width = "180px")
      }))
    })
    output$grid <- shiny::renderUI({
      if (is.null(shown())) return()
      cells <- shown()$cells
      extra <- layout()$extra
      banded <- Filter(function(s) !s$values, shown()$py$splits)
      means <- stats::setNames(shown()$names$mean, vapply(banded, function(s) s$col, ""))
      for (i in seq_along(extra)) {
        level <- input[[paste0("level", i)]]
        if (length(level) && nzchar(level) && level %in% as.character(cells[[extra[i]]])) cells <- cells[as.character(cells[[extra[i]]]) == level]
      }
      shiny::div(class = if (!fresh()) "is-old", pyears_grid(cells, layout(), shown()$cells, if (is.null(input$view)) "cases" else input$view, means))
    })
    output$account <- shiny::renderUI({
      if (is.null(shown())) return()
      shiny::p(class = "account", account_text(shown()))
    })

    kept_records <- shiny::reactive({
      now <- shown()$py
      time <- if (length(now$pyr)) data()[[now$pyr]] else data()[[now$exit]] - data()[[now$entry]]
      sum(is.na(time) | time > 0)
    })

    # Hand the data to the Model page
    output$use <- shiny::renderUI({
      if (is.null(shown())) return()
      off <- function(button, when) if (when) shiny::tagAppendAttributes(button, disabled = NA) else button
      split <- py()$mode == "split" && has_time(py())
      shiny::div(
        class = "use-row",
        shiny::div(
          off(shiny::actionButton(ns("grouped"), "Use this table in a model", class = "btn-primary"), !usable()),
          shiny::p(class = "text-muted small", paste(format(nrow(shown()$cells), big.mark = ","), "rows, one for each group"))
        ),
        shiny::div(
          off(shiny::actionButton(ns("bands"), "Add groups to my records", class = "btn-outline-primary"), !usable() || split),
          shiny::p(class = "text-muted small", if (split) "Only when records stay whole" else paste("Keeps", format(kept_records(), big.mark = ","), "of", format(nrow(data()), big.mark = ","), "rows"))
        )
      )
    })
    send <- function(result) {
      if (!usable()) return()
      settings <- finish_pyears(py(), data())
      settings$basis <- NULL
      source <- list(from = state$sources[[base()]], pyears = settings, result = result)
      made <- tryCatch(run_lines(pyears_lines(settings, result), data(), result), error = function(e) {
        shiny::showNotification(paste("The data could not be made.", conditionMessage(e)), type = "error", duration = 10)
        NULL
      })
      if (is.null(made)) return()
      names <- pyears_names(settings, result)
      add_dataset(state, made, paste0(base(), if (result == "bands") " with groups" else " grouped"), source)
      spec <- state$spec
      spec$family <- "poisson"
      spec$cols <- list(entry = NULL, exit = NULL, event = names$event, pyr = names$pyr, strata = if (length(names$time)) names$time else character())
      state$spec <- sync_intercept(spec)
      shiny::updateNavbarPage(session$rootScope(), "page", selected = "model")
    }
    shiny::observeEvent(input$grouped, send("grouped"))
    shiny::observeEvent(input$bands, send("bands"))
  })
}

# Time runs down and the first split across. Without a time split the first two splits are used.
grid_layout <- function(names, py) {
  dims <- c(names$time, names$split)
  label <- stats::setNames(c(if (length(names$time)) time_word(py), vapply(py$splits, function(s) s$col, "")), dims)
  list(row = if (length(dims) > 1) dims[1], col = if (length(dims) > 1) dims[2] else dims[1], extra = dims[-(1:2)], label = label)
}

rate_unit <- function(rate) {
  if (!is.finite(rate) || rate <= 0) return(1000)
  10^min(6, max(2, ceiling(-log10(rate)) + 1))
}

pyears_grid <- function(cells, layout, all_cells, view = "cases", means = NULL) {
  level_of <- function(col) if (is.null(col)) rep("All", nrow(cells)) else as.character(cells[[col]])
  levels_of <- function(col) if (is.null(col)) "All" else as.character(sort(unique(all_cells[[col]])))
  rows <- levels_of(layout$row)
  cols <- levels_of(layout$col)
  total <- function(x) {
    out <- tapply(x, list(factor(level_of(layout$row), rows), factor(level_of(layout$col), cols)), sum)
    out[is.na(out)] <- 0
    out
  }
  cases <- total(cells$cases)
  years <- total(cells$person_years)
  unit <- rate_unit(sum(all_cells$cases) / sum(all_cells$person_years))
  rate <- cases / years * unit
  steady <- rate[cases >= FEW_CASES & years > 0]
  top <- if (length(steady)) max(steady) else NA
  whole <- function(x) formatC(round(x), format = "d", big.mark = ",")
  short_rate <- function(x) ifelse(is.finite(x), formatC(x, digits = 1, format = "f", big.mark = ","), "")
  unit_text <- paste("per", format(unit, big.mark = ",", scientific = FALSE), "person-years")
  mean_tip <- function(use) {
    if (!any(use)) return("")
    each <- vapply(means, function(x) stats::weighted.mean(cells[[x]][use], cells$person_years[use]), 1)
    paste0(sprintf(", mean %s %s", names(means), vapply(each, function(x) format(signif(x, 3)), "")), collapse = "")
  }
  cell <- function(n, py, extra = "", shade = NULL, few = FALSE, where = NULL, note = "") {
    if (py <= 0) return(shiny::tags$td(class = paste("cell none", extra), "\u2013"))
    r <- n / py * unit
    main <- if (view == "rate") short_rate(r) else whole(n)
    under <- if (view == "rate") paste(whole(n), if (n == 1) "case" else "cases") else whole(py)
    tip <- paste0(where, whole(n), if (n == 1) " case, " else " cases, ", whole(py), " person-years, ", short_rate(r), " ", unit_text, note, if (few) ". Few cases, so the rate is unstable.")
    shiny::tags$td(
      class = paste("cell", if (few) "few", extra), title = tip,
      style = if (!is.null(shade)) sprintf("--heat:%.0f%%", shade),
      shiny::strong(main), shiny::span(under)
    )
  }
  body <- lapply(seq_along(rows), function(i) {
    shiny::tags$tr(
      shiny::tags$th(scope = "row", rows[i]),
      lapply(seq_along(cols), function(j) {
        few <- cases[i, j] < FEW_CASES
        shade <- if (!few && years[i, j] > 0 && is.finite(top) && top > 0) 8 + 52 * min(1, rate[i, j] / top)
        cell(cases[i, j], years[i, j], shade = shade, few = few, where = paste0(rows[i], ", ", cols[j], ": "),
          note = if (length(means)) mean_tip(level_of(layout$row) == rows[i] & level_of(layout$col) == cols[j]) else "")
      }),
      if (length(cols) > 1) cell(sum(cases[i, ]), sum(years[i, ]), "total")
    )
  })
  shiny::tagList(
    shiny::div(class = "table-wrap", shiny::tags$table(
      class = "pyears-grid",
      shiny::tags$thead(
        shiny::tags$tr(shiny::tags$th(), shiny::tags$th(class = "across", colspan = length(cols), layout$label[[layout$col]]), if (length(cols) > 1) shiny::tags$th()),
        shiny::tags$tr(shiny::tags$th(if (!is.null(layout$row)) layout$label[[layout$row]]), lapply(cols, shiny::tags$th, scope = "col"), if (length(cols) > 1) shiny::tags$th(scope = "col", "Total"))
      ),
      shiny::tags$tbody(body),
      if (length(rows) > 1) {
        shiny::tags$tfoot(shiny::tags$tr(
          shiny::tags$th(scope = "row", "Total"),
          lapply(seq_along(cols), function(j) cell(sum(cases[, j]), sum(years[, j]), "total")),
          if (length(cols) > 1) cell(sum(cases), sum(years), "total")
        ))
      }
    )),
    shiny::div(
      class = "legend",
      shiny::span(if (view == "rate") "Large: rate. Small: cases." else "Large: cases. Small: person-years."),
      shiny::span(class = "legend-item", shiny::span(class = "ramp"), if (is.na(top)) paste("Higher rate", unit_text) else paste0("Higher rate, up to ", short_rate(top), " ", unit_text)),
      if (any(cases < FEW_CASES & years > 0)) shiny::span(class = "legend-item", shiny::span(class = "swatch few"), paste("Fewer than", FEW_CASES, "cases"))
    )
  )
}

account_text <- function(out) {
  number <- function(x) formatC(round(x), format = "d", big.mark = ",")
  left <- out$left_out
  if (left$rows == 0 && left$cases == 0) {
    return(paste0("All ", number(out$totals$cases), " cases and ", number(out$totals$person_years), " person-years in ", out$dataset, " are in the table."))
  }
  paste0(
    "Left out: ", number(left$cases), " of ", number(out$totals$cases), " cases and ", number(max(0, left$person_years)), " of ",
    number(out$totals$person_years), " person-years in ", out$dataset, if (length(left$why)) paste0(" (", paste(left$why, collapse = "; "), ")"), "."
  )
}
