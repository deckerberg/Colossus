results_ui <- function(id) shiny::uiOutput(shiny::NS(id, "page"))

fit_name <- function(fit) {
  model <- if (fit$spec$template == "custom") "Custom" else TEMPLATES[[fit$spec$template]]
  paste0("Fit ", fit$number, ": ", model, " (", if (fit$spec$family == "cox") "Cox" else "Poisson", ")")
}

fixed3 <- function(x) formatC(x, digits = 3, format = "f", big.mark = ",")

results_server <- function(id, state) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    fit <- shiny::reactive({
      shiny::req(state$shown)
      state$fits[[state$shown]]
    })
    shiny::observeEvent(input$which, {
      if (input$which %in% names(state$fits)) state$shown <- input$which
    })

    output$page <- shiny::renderUI({
      if (length(state$fits) == 0) {
        return(shiny::div(class = "empty", shiny::h2("No fits yet"), shiny::p("Build a model on the Model page and fit it.")))
      }
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(width = 330, shiny::h2("Fits"), shiny::uiOutput(ns("list")), shiny::uiOutput(ns("compare"))),
        shiny::uiOutput(ns("fit"))
      )
    })
    output$list <- shiny::renderUI({
      shiny::tags$ul(class = "fit-list", lapply(rev(state$fits), function(f) {
        on <- identical(as.character(f$number), state$shown)
        shiny::tags$li(shiny::tags$button(
          type = "button", class = paste("fit-item", if (on) "is-on"), `data-pick` = f$number, `data-target` = ns("which"),
          `aria-pressed` = if (on) "true" else "false",
          shiny::strong(fit_name(f)),
          shiny::span(paste0("\u22122 log-likelihood ", fixed3(-2 * f$result$LogLik), if (!has_converged(f)) ", did not converge"))
        ))
      }))
    })

    output$fit <- shiny::renderUI({
      f <- fit()
      s <- fit_summary(f)
      est <- estimate_table(f)
      busy <- !is.null(state$job)
      refuse <- bug_constrained_bounds(f$spec)
      limits <- function(low, high) ifelse(is.na(low) & is.na(high), "", paste0(ifelse(is.na(low), "?", show_number(low)), " to ", ifelse(is.na(high), "?", show_number(high))))
      lik <- lapply(seq_len(nrow(est)), function(i) {
        text <- limits(est$lik_low[i], est$lik_high[i])
        if (nzchar(est$lik_note[i])) return(shiny::span(text, shiny::span(class = "not-found", est$lik_note[i])))
        if (nzchar(text)) return(text)
        if (est$fixed[i] || refuse) return("")
        shiny::tags$button(type = "button", class = "btn btn-link btn-sm", disabled = if (busy) NA, `data-pick` = i, `data-target` = ns("bound"), "Find")
      })
      table <- list(
        `#` = paste0("\u03b2", seq_len(nrow(est))), Parameter = est$parameter, Term = est$term, Subterm = est$subterm,
        Estimate = show_number(est$estimate), `Std. error` = ifelse(est$fixed, "fixed", show_number(est$se)),
        `95% CI (Wald)` = limits(est$wald_low, est$wald_high), `95% CI (likelihood)` = lik, `P value` = show_p(est$p)
      )
      table <- structure(table, class = "data.frame", row.names = seq_len(nrow(est)))
      fact <- function(label, value) shiny::div(class = "fact", shiny::span(label), shiny::strong(value))
      shiny::tagList(
        shiny::h1(fit_name(f)),
        shiny::p(class = "text-muted", f$dataset),
        if (!s$converged) shiny::div(class = "problems", shiny::div(class = "block", "This fit did not converge, so the estimates below are not reliable. Try other starting values or more iterations.")),
        shiny::div(
          class = "facts",
          fact("\u22122 log-likelihood", fixed3(s$m2ll)), fact(if (f$spec$family == "cox") "AIC" else "AIC (deviance + 2k)", fixed3(s$aic)),
          if (!is.null(s$deviance)) fact("Deviance", fixed3(s$deviance)),
          fact(if (f$spec$family == "cox") "Events" else "Cases", format(s$events, big.mark = ",")),
          fact("Rows used", format(s$rows_used, big.mark = ",")), fact("Rows dropped", format(s$rows_dropped, big.mark = ","))
        ),
        html_table(table, right = c(FALSE, FALSE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE)),
        shiny::div(
          class = "model-actions",
          if (refuse) {
            shiny::span(class = "text-muted", "Likelihood intervals aren't available for models with constraints because of a Colossus bug.")
          } else if (busy) {
            shiny::span(shiny::span(class = "spinner-border spinner-border-sm"), " Working. You can cancel on the Model page.")
          } else if (!all(seq_len(nrow(est))[!est$fixed] %in% names(f$bounds))) {
            shiny::actionButton(ns("bound_all"), "Find all likelihood intervals", class = "btn-outline-primary btn-sm")
          },
          shiny::downloadButton(ns("csv"), "Results (CSV)", class = "btn-outline-secondary btn-sm"),
          shiny::downloadButton(ns("script"), "R script", class = "btn-outline-secondary btn-sm"),
          shiny::actionButton(ns("reuse"), "Edit this model", class = "btn-outline-secondary btn-sm")
        ),
        if (!is.null(state$note)) shiny::div(class = "failed", state$note$error),
        shiny::div(class = "equation", shiny::HTML(f$equation)),
        if (length(f$warnings)) shiny::tags$details(class = "options", shiny::tags$summary("Messages from Colossus"), lapply(f$warnings, shiny::p))
      )
    })

    find <- function(which) {
      f <- fit()
      if (!is.null(state$job) || bug_constrained_bounds(f$spec)) return()
      which <- setdiff(which[!f$params$fixed[which]], as.integer(names(f$bounds)))
      if (length(which) == 0) return()
      state$note <- NULL
      job <- start_bound(f, state$datasets[[f$dataset]], which)
      job$extra <- list(fit = as.character(f$number))
      state$job <- job
    }
    shiny::observeEvent(input$bound, find(as.integer(input$bound)))
    shiny::observeEvent(input$bound_all, find(seq_len(nrow(fit()$params))))
    shiny::observeEvent(input$reuse, {
      f <- fit()
      state$active <- f$dataset
      state$spec <- f$spec
      shiny::updateNavbarPage(session$rootScope(), "page", selected = "model")
    })

    output$csv <- shiny::downloadHandler(
      filename = function() paste0("colossus-fit-", fit()$number, ".csv"),
      content = function(file) utils::write.csv(estimate_table(fit()), file, row.names = FALSE, na = "")
    )
    output$script <- shiny::downloadHandler(
      filename = function() paste0("colossus-fit-", fit()$number, ".R"),
      content = function(file) writeLines(fit_script(fit(), state$datasets), file)
    )

    output$compare <- shiny::renderUI({
      if (length(state$fits) < 2) return()
      names <- stats::setNames(names(state$fits), vapply(state$fits, fit_name, ""))
      shiny::tagList(
        shiny::h2("Compare nested models"),
        shiny::selectInput(ns("small"), "Smaller model", names, selected = names[length(names) - 1], selectize = FALSE),
        shiny::selectInput(ns("large"), "Larger model", names, selected = names[length(names)], selectize = FALSE),
        shiny::checkboxInput(ns("nested"), "The smaller model is a special case of the larger one"),
        shiny::uiOutput(ns("test"))
      )
    })
    output$test <- shiny::renderUI({
      shiny::req(input$nested, input$small, input$large)
      out <- compare_fits(state$fits[[input$large]], state$fits[[input$small]])
      if (is.character(out)) return(shiny::p(class = "text-muted", out))
      shiny::p(paste0("Likelihood ratio test: \u03c7\u00b2 = ", show_number(out$difference), ", df = ", out$df, ", p "), if (out$p < 0.001) "< 0.001" else paste("=", show_p(out$p)))
    })
  })
}

fit_script <- function(fit, datasets) {
  build_script(fit$spec, datasets[[fit$dataset]], fit$source, bounds = as.integer(names(fit$bounds)))
}
