gui_env <- function() {
  path <- system.file("shiny", "R", package = "Colossus")
  env <- new.env(parent = globalenv())
  for (file in list.files(path, pattern = "[.]R$", full.names = TRUE)) {
    if (startsWith(basename(file), "mod_") && !requireNamespace("shiny", quietly = TRUE)) next
    sys.source(file, envir = env)
  }
  env
}

sim_cohort <- function(n = 5000, seed = 4) {
  withr::with_seed(seed, {
    df <- data.table::data.table(
      id = seq_len(n), t0 = 0, t1 = runif(n, 1, 20), dose = rexp(n),
      sex = rbinom(n, 1, 0.5), m = rnorm(n)
    )
    df$cat <- as.integer(cut(df$dose, c(-1, 0.3, 1, 99)))
    risk <- exp(0.3 * df$sex) * (1 + (0.5 * df$dose + 0.2 * df$dose^2) * exp(0.3 * df$m))
    df$ev <- rbinom(n, 1, pmin(0.9, 0.03 * risk))
    df
  })
}

cox_spec <- function(g, template = NULL, ...) {
  spec <- g$new_spec("cox")
  spec$cols$entry <- "t0"
  spec$cols$exit <- "t1"
  spec$cols$event <- "ev"
  if (!is.null(template)) spec <- g$apply_template(spec, template, ...)
  spec
}

pois_spec <- function(g, template = NULL, ...) {
  spec <- g$new_spec("poisson")
  spec$cols$pyr <- "t1"
  spec$cols$event <- "ev"
  if (!is.null(template)) spec <- g$apply_template(spec, template, ...)
  spec
}

prepped <- function(g, spec, data) {
  env <- new.env(parent = globalenv())
  env$df <- data.table::copy(data)
  eval(parse(text = c("library(data.table)", g$script_prep(spec, data))), env)
  env$df
}

colossus_names <- function(g, spec, data) {
  form <- stats::as.formula(g$build_formula(spec, data))
  Colossus::get_form(form, prepped(g, spec, data), nthreads = 1)$model$names
}

# Hand-coded Breslow partial likelihood and Poisson likelihood
cox_ll <- function(data, risk) {
  if (any(risk <= 0)) return(-1e10)
  ord <- order(-data$t1)
  ev <- data$ev[ord] == 1
  risk <- risk[ord]
  sum(log(risk[ev]) - log(cumsum(risk)[ev]))
}
pois_ll <- function(data, rate) {
  if (any(rate <= 0)) return(-1e10)
  # Colossus uses Ramanujan's approximation for log(ev!)
  log_factorial <- log(8 * data$ev^3 + 4 * data$ev^2 + data$ev + 0.967546 / 30) / 6 + log(pi) / 2 +
    ifelse(data$ev > 0, data$ev * (log(data$ev) - 1), 0)
  sum(data$ev * log(rate * data$t1) - rate * data$t1 - log_factorial)
}

run_job <- function(job, limit = 2400) {
  g <- get("g", envir = parent.frame())
  tries <- 0
  while (g$job_status(job) == "running" && (tries <- tries + 1) < limit) Sys.sleep(0.05)
  g$job_result(job)
}
