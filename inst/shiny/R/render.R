outcome_call <- function(spec) {
  safe <- safe_names(c(needed_columns(spec), "CONST"))
  col <- function(x) unname(safe[x])
  strata <- spec$cols$strata
  if (spec$family == "poisson") {
    args <- col(c(spec$cols$pyr, spec$cols$event, strata))
    fun <- if (length(strata)) "Poisson_Strata" else "Poisson"
  } else {
    args <- col(c(spec$cols$entry, spec$cols$exit, spec$cols$event))
    fun <- "Cox"
    if (length(strata)) {
      fun <- "Cox_Strata"
      args <- paste(c(if (length(spec$cols$entry)) "tstart", "tend", "event"), "=", args)
      args <- c(args, paste("strata =", if (length(strata) == 1) col(strata) else "strata_group"))
    }
  }
  paste0(fun, "(", paste(args, collapse = ", "), ")")
}

build_formula <- function(spec, data) {
  cols <- design_columns(spec, data)
  calls <- vapply(seq_along(spec$rows), function(i) {
    row <- spec$rows[[i]]
    col <- if (isTRUE(row$categorical)) paste0("factor(", cols[i], ")") else cols[i]
    paste0(row$subterm, "(", col, ", ", row$term, ")")
  }, "")
  terms <- length(unique(vapply(spec$rows, function(r) r$term, 1L)))
  combine <- paste0(spec$combine, "()")
  if (spec$combine == "GMIX") {
    combine <- paste0("gmix(", paste(c(spec$gmix$theta, "e", gmix_types(spec, terms)), collapse = ", "), ")")
  }
  paste(outcome_call(spec), "~", paste(c(calls, combine), collapse = " + "))
}

# One type per term after term 0. Colossus counts from term 0, whose type has no effect.
gmix_types <- function(spec, terms) {
  n <- max(terms - 1, 0)
  types <- spec$gmix$types
  if (length(types) == n) types else rep("e", n)
}

r_value <- function(x) paste(deparse(x, width.cutoff = 500L), collapse = "")

# Lines that turn the loaded data into the columns the formula uses
script_prep <- function(spec, data) {
  cols <- needed_columns(spec)
  safe <- safe_names(c(cols, "CONST"))[cols]
  covs <- setdiff(covariates(spec), "CONST")
  outcome <- outcome_columns(spec)
  out <- paste0("df <- df[, ", r_value(cols), ", with = FALSE]")
  changed <- safe != cols
  if (any(changed)) {
    out <- c(out, paste0("setnames(df, ", r_value(cols[changed]), ", ", r_value(unname(safe[changed])), ")"))
  }
  for (x in cols) {
    if ((is.character(data[[x]]) || is.factor(data[[x]])) && anyNA(data[[x]])) {
      out <- c(out, paste0("df[", safe[[x]], " == \"\", ", safe[[x]], " := NA]"))
    }
  }
  must <- unname(safe[if (identical(spec$missing, "zero")) outcome else cols])
  if (anyNA(as.data.frame(data)[names(safe)[safe %in% must]])) {
    out <- c(out, paste0("df <- df[complete.cases(df[, ", r_value(must), ", with = FALSE])]"))
  }
  if (identical(spec$missing, "zero")) {
    for (x in Filter(function(x) anyNA(data[[x]]), setdiff(covs, outcome))) {
      out <- c(out, paste0("df[is.na(", safe[[x]], "), ", safe[[x]], " := 0]"))
    }
  }
  if (spec$family == "cox" && length(spec$cols$strata) > 1) {
    pieces <- paste0("df$", safe[spec$cols$strata], collapse = ", ")
    out <- c(out, paste0("df$strata_group <- interaction(", pieces, ", drop = TRUE)"))
  }
  design <- design_columns(spec, data)
  keep <- kept_rows(spec, data)
  groups <- which(vapply(spec$rows, function(r) isTRUE(r$categorical), NA))
  for (i in groups) {
    row <- spec$rows[[i]]
    lev <- r_value(row_levels(row, data, keep))
    out <- c(out, paste0("df$", design[i], " <- factor(df$", safe[[row$covariate]], ", levels = ", lev, ")"))
  }
  out
}

html_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}

build_equation <- function(spec, data) {
  pars <- param_table(spec, data)
  b <- paste0("<i>\u03b2</i><sub>", seq_len(nrow(pars)), "</sub>")
  times <- "\u00b7"
  row_text <- function(i) {
    row <- spec$rows[[i]]
    bi <- b[pars$row == i]
    x <- paste0("<b>", html_escape(row$covariate), "</b>")
    if (isTRUE(row$categorical)) {
      x <- paste0("[<b>", html_escape(pars$label[pars$row == i]), "</b>]")
    }
    if (row$covariate == "CONST") return(bi)
    switch(row$subterm,
      quadratic_dose = paste0(bi, times, x, "<sup>2</sup>"),
      loglinear_dose = paste0(bi[1], times, "exp(", bi[2], times, x, ")"),
      linear_dose = paste0(bi[1], times, "max(0, ", x, " \u2212 ", bi[2], ")"),
      step_dose = paste0(bi[1], times, "[", x, " \u2265 ", bi[2], "]"),
      linear_quadratic_dose = paste0("LQ(", x, "; ", paste(bi, collapse = ", "), ")"),
      linear_exponential_dose = paste0("LE(", x, "; ", paste(bi, collapse = ", "), ")"),
      {
        parts <- paste0(bi, times, x)
        if (length(parts) > 12) parts <- c(parts[1:3], "\u2026", parts[length(parts)])
        paste(parts, collapse = " + ")
      }
    )
  }
  term_text <- function(term, alone) {
    idx <- which(vapply(spec$rows, function(r) r$term == term, NA))
    sub <- vapply(spec$rows[idx], function(r) r$subterm, "")
    text <- vapply(idx, row_text, "")
    join <- function(x) paste(x, collapse = " + ")
    lin <- join(text[sub == "linear"])
    other <- join(text[!sub %in% c("linear", "plinear", "loglinear")])
    parts <- c(
      if (any(sub == "loglinear")) paste0("exp(", join(text[sub == "loglinear"]), ")"),
      if (any(sub == "plinear")) paste0("(1 + ", join(text[sub == "plinear"]), ")"),
      lin[nzchar(lin)], other[nzchar(other)]
    )
    sums <- parts %in% c(lin, other) & grepl(" + ", parts, fixed = TRUE)
    if (length(parts) > 1 || !alone) parts[sums] <- paste0("(", parts[sums], ")")
    paste(parts, collapse = times)
  }
  terms <- sort(unique(vapply(spec$rows, function(r) r$term, 1L)))
  if (length(terms) == 0) return("")
  first <- term_text(terms[1], FALSE)
  rest <- vapply(terms[-1], term_text, "", alone = TRUE)
  x <- " \u00d7 "
  risk <- first
  if (length(rest)) {
    risk <- switch(spec$combine,
      ME = paste0(first, x, paste0("(1 + ", rest, ")", collapse = x)),
      M = paste0(first, x, paste0("(", rest, ")", collapse = x)),
      A = paste(c(first, rest), collapse = " + "),
      PA = paste0(first, x, "(", paste(rest, collapse = " + "), ")"),
      PAE = paste0(first, x, "(1 + ", paste(rest, collapse = " + "), ")"),
      GMIX = {
        ex <- gmix_types(spec, length(terms)) == "e"
        full <- ifelse(ex, paste0("(1 + ", rest, ")"), paste0("(", rest, ")"))
        less <- ifelse(ex, paste0("(", rest, ")"), paste0("(", rest, " \u2212 1)"))
        theta <- spec$gmix$theta
        paste0(
          first, x, "[", paste(full, collapse = x), "]<sup>", theta, "</sup>", x,
          "[1 + ", paste(less, collapse = " + "), "]<sup>", 1 - theta, "</sup>"
        )
      }
    )
  }
  strata <- length(spec$cols$strata) > 0
  lead <- if (spec$family == "cox") {
    paste0("Hazard = <i>h</i><sub>0", if (strata) ",stratum", "</sub>(<i>t</i>)")
  } else {
    paste0("Expected cases = person-years", if (strata) " \u00d7 stratum rate")
  }
  paste0(lead, x, risk, equation_notes(spec))
}

equation_notes <- function(spec) {
  sub <- vapply(spec$rows, function(r) r$subterm, "")
  notes <- c(
    linear_quadratic_dose = "LQ(x; b, c): b\u00b7x below c, then b\u00b7x<sup>2</sup>/(2c) + b\u00b7c/2",
    linear_exponential_dose = "LE(x; b, c, m): b\u00b7x below c, then b\u00b7c + (b/m)\u00b7(exp(m\u00b7(x \u2212 c)) \u2212 1)"
  )
  notes <- notes[names(notes) %in% sub]
  if (length(notes) == 0) return("")
  paste0("<div class=\"eq-note\">", notes, "</div>", collapse = "")
}

default_control <- function() {
  list(
    ncores = 1, maxiter = 100, halfmax = 5, lr = 0.75, step_max = 1,
    epsilon = 1e-6, ll_epsilon = 1e-7, deriv_epsilon = 1e-6, ties = "breslow"
  )
}

# Colossus 1.6.4: Cox log-likelihoods are sometimes multiplied when several cores are used
safe_cores <- function() 1

# Colossus 1.6.4 refuses constraints when given several sets of starting values
uses_multi_start <- function(spec, pars) any(pars$auto) && length(spec$constraints) == 0

script_fit <- function(spec, data) {
  pars <- param_table(spec, data)
  control <- utils::modifyList(default_control(), spec$control)
  control$ncores <- safe_cores()
  if (spec$family == "poisson") control$ties <- NULL
  args <- c("model", "df", "a_n = a_n")
  start <- r_value(pars$start)
  if (uses_multi_start(spec, pars)) {
    # Slopes nobody has set are tried at three scales
    tries <- vapply(c(0.2, 1, 5), function(k) r_value(signif(ifelse(pars$auto, k, 1) * pars$start, 6)), "")
    start <- paste0("list(", paste(tries, collapse = ", "), ")")
    control$maxiters <- c(10, 10, 10, control$maxiter)
    control$maxiter <- NULL
  }
  out <- c(paste0("model <- ", build_formula(spec, data)), paste0("a_n <- ", start))
  if (any(pars$fixed)) {
    out <- c(out, paste0("keep_constant <- ", r_value(as.integer(pars$fixed))))
    args <- c(args, "keep_constant = keep_constant")
  }
  if (length(spec$constraints)) {
    mat <- t(vapply(spec$constraints, function(x) {
      value <- unname(x$coef[pars$key])
      ifelse(is.na(value), 0, value)
    }, numeric(nrow(pars))))
    vec <- vapply(spec$constraints, function(x) x$value, 1)
    out <- c(
      out,
      paste0("cons_mat <- matrix(", r_value(as.numeric(t(mat))), ", ncol = ", nrow(pars), ", byrow = TRUE)"),
      paste0("cons_vec <- ", r_value(as.numeric(vec)))
    )
    args <- c(args, "cons_mat = cons_mat", "cons_vec = cons_vec")
  }
  fun <- if (spec$family == "cox") "CoxRun" else "PoisRun"
  c(
    out, paste0("control <- ", r_value(control)),
    paste0("fit <- ", fun, "(", paste(c(args, "control = control"), collapse = ", "), ")")
  )
}

script_bound <- function(i) {
  paste0("bound_", i, " <- LikelihoodBound(fit, df, list(para_number = ", i, ", alpha = 0.05, manual = TRUE, maxstep = 100), control = control)")
}

example_file <- function() system.file("shiny", "example", "cohort.csv", package = "Colossus")

script_load <- function(source) {
  if (is_made(source)) return(c(script_load(source$from), "", pyears_lines(source$pyears, source$result)))
  type <- tolower(tools::file_ext(source))
  path <- r_value(source)
  if (identical(source, example_file())) {
    path <- "system.file(\"shiny\", \"example\", \"cohort.csv\", package = \"Colossus\")"
  }
  switch(type,
    csv = paste0("df <- fread(", path, ", integer64 = \"double\")"),
    rds = paste0("df <- as.data.table(readRDS(", path, "))"),
    sas7bdat = paste0("df <- as.data.table(haven::zap_labels(haven::read_sas(", path, ")))"),
    paste0("df <- as.data.table(", source, ")")
  )
}

build_script <- function(spec, data, source, bounds = NULL) {
  part <- function(x) if (length(x)) c("", x)
  out <- c(
    "library(Colossus)", "library(data.table)",
    part(script_load(source)), part(script_prep(spec, data)),
    part(script_fit(spec, data)), "print(fit)"
  )
  for (i in bounds) out <- c(out, part(c(script_bound(i), paste0("print(bound_", i, ")"))))
  paste(out, collapse = "\n")
}
