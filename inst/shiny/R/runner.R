# Runs in a separate R process. `fit` is passed in when only bounds are wanted.
run_script <- function(df, prep, fit_lines, bound_lines, fit) {
  library(Colossus)
  library(data.table)
  env <- new.env(parent = globalenv())
  env$df <- data.table::setDT(df)
  warnings <- character()
  run <- function(lines) {
    withCallingHandlers(
      eval(parse(text = lines), env),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
  }
  tryCatch(
    {
      run(prep)
      if (is.null(fit)) {
        run(fit_lines)
        return(list(result = env$fit, warnings = unique(warnings)))
      }
      env$fit <- fit$result
      run(fit$control_line)
      bounds <- lapply(bound_lines, function(line) {
        tryCatch(
          {
            out <- run(sub("^bound_[0-9]+ <- ", "", line))
            list(limits = out$Parameter_Limits, converged = out$Limit_Converged)
          },
          error = function(e) list(limits = c(NA_real_, NA_real_), converged = c(FALSE, FALSE), error = conditionMessage(e))
        )
      })
      list(bounds = bounds, warnings = unique(warnings))
    },
    error = function(e) list(error = conditionMessage(e), warnings = unique(warnings))
  )
}

start_job <- function(kind, spec, data, args, info = list()) {
  df <- data.table::as.data.table(data)[, needed_columns(spec), with = FALSE]
  job <- new.env(parent = emptyenv())
  job$kind <- kind
  job$info <- info
  job$cancelled <- FALSE
  job$started <- Sys.time()
  job$process <- callr::r_bg(run_script, args = c(list(df = df), args), supervise = TRUE)
  job
}

start_fit <- function(spec, data) {
  keep <- kept_rows(spec, data)
  outcome <- c(spec$cols$entry, spec$cols$exit, spec$cols$pyr, spec$cols$event, spec$cols$strata)
  info <- list(
    spec = spec, params = param_table(spec, data), formula = build_formula(spec, data),
    equation = build_equation(spec, data),
    rows_used = sum(keep), rows_dropped = sum(!keep),
    events = sum(data[[spec$cols$event]][keep]),
    row_hash = rlang::hash(list(spec$family, lapply(outcome, function(x) data[[x]][keep])))
  )
  start_job("fit", spec, data, list(
    prep = script_prep(spec, data), fit_lines = script_fit(spec, data), bound_lines = NULL, fit = NULL
  ), info)
}

start_bound <- function(fit, data, params) {
  lines <- stats::setNames(vapply(params, script_bound, ""), params)
  control <- grep("^control <- ", script_fit(fit$spec, data), value = TRUE)
  start_job("bound", fit$spec, data, list(
    prep = script_prep(fit$spec, data), fit_lines = NULL, bound_lines = as.list(lines),
    fit = list(result = fit$result, control_line = control)
  ))
}

job_status <- function(job) {
  if (job$cancelled) return("cancelled")
  if (job$process$is_alive()) return("running")
  if (is.null(job$output)) {
    job$output <- tryCatch(job$process$get_result(), error = function(e) {
      list(error = "The R process stopped before it finished.")
    })
  }
  if (is.null(job$output$error)) "done" else "failed"
}

job_result <- function(job) {
  if (job_status(job) == "failed") {
    return(list(error = plain_error(job$output$error), detail = job$output$error))
  }
  if (job$kind == "bound") return(job$output$bounds)
  c(job$info, job$output)
}

cancel_job <- function(job) {
  job$cancelled <- TRUE
  job$process$kill_tree()
  job$process$wait(5000)
  invisible(job)
}

plain_error <- function(message) {
  known <- c(
    NEGATIVE_RISK = "The model gave a negative risk. Try a different starting value, usually closer to 0, for the linear terms.",
    "no events" = "There are no events in the rows used.",
    "process stopped" = "The fit stopped unexpectedly. The computer may have run out of memory.",
    "must be free" = "Every parameter is fixed or constant, so there is nothing to fit."
  )
  hit <- vapply(names(known), grepl, NA, x = message, ignore.case = TRUE)
  if (any(hit)) return(unname(known[hit][1]))
  "Colossus could not fit this model."
}
