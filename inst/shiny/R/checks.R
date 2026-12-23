MAX_LEVELS <- 30
TOO_MANY_LEVELS <- 200

# Problems with a model: "block" stops the fit, "ask" needs a choice, "warn" does not
check_spec <- function(spec, data) {
  found <- list()
  add <- function(level, code, message, row = NA_integer_) {
    found[[length(found) + 1]] <<- data.frame(level = level, code = code, row = as.integer(row), message = message)
  }
  done <- function() {
    if (length(found)) return(do.call(rbind, found))
    data.frame(level = character(), code = character(), row = integer(), message = character())
  }

  cols <- spec$cols
  time <- if (spec$family == "cox") cols$exit else cols$pyr
  if (length(time) == 0 || length(cols$event) == 0) {
    need <- if (spec$family == "cox") "exit time and event" else "person-years and cases"
    add("block", "no_outcome", paste0("Choose the ", need, " columns."))
  }
  if (length(spec$rows) == 0) add("block", "no_rows", "Add at least one covariate.")

  covs <- vapply(spec$rows, function(r) r$covariate, "")
  for (i in which(!covs %in% c(names(data), "CONST"))) {
    add("block", "no_file_column", paste0(covs[i], " is not in this dataset."), i)
  }
  outcome <- c(if (spec$family == "cox") c(cols$entry, cols$exit) else cols$pyr, cols$event)
  for (x in setdiff(c(outcome, cols$strata), names(data))) {
    add("block", "no_file_column", paste0(x, " is not in this dataset."))
  }
  if (length(found)) return(done())

  for (x in outcome) {
    if (!is.numeric(data[[x]])) add("block", "not_numeric", paste0(x, " must be a number, but it is stored as ", class(data[[x]])[1], "."))
  }
  grouped <- vapply(spec$rows, function(r) isTRUE(r$categorical), NA)
  for (i in which(!grouped & covs != "CONST")) {
    x <- data[[covs[i]]]
    if (!is.numeric(x)) {
      add("block", "not_numeric", paste0(covs[i], " is not a number. Mark it as categorical to use it."), i)
    }
  }
  for (i in which(too_many_levels(spec, data))) {
    n <- format(data.table::uniqueN(data[[covs[i]]]), big.mark = ",")
    add("block", "too_many_levels", paste0(covs[i], " has ", n, " categories, which is too many to fit. Choose another column."), i)
  }
  if (length(found)) return(done())

  check_missing(spec, data, outcome, covs, grouped, add)
  keep <- kept_rows(spec, data)
  check_outcome(spec, data, keep, add)
  if (!any(keep)) return(done())
  check_structure(spec, data, keep, covs, grouped, add)
  done()
}

too_many_levels <- function(spec, data) {
  vapply(spec$rows, function(r) {
    isTRUE(r$categorical) && r$covariate %in% names(data) && data.table::uniqueN(data[[r$covariate]]) > TOO_MANY_LEVELS
  }, NA)
}

missing_counts <- function(spec, data) {
  count <- vapply(needed_columns(spec), function(x) as.numeric(sum(is.na(data[[x]]))), 1)
  count[count > 0]
}

missing_text <- function(count) {
  paste0("Missing values: ", paste0(names(count), " (", format(count, big.mark = ",", trim = TRUE), ")", collapse = ", "), ".")
}

# The choice holds only for the gaps that were on screen when it was made
choose_missing <- function(spec, data, choice) {
  spec$missing <- choice
  spec$missing_for <- missing_counts(spec, data)
  spec
}

check_missing <- function(spec, data, outcome, covs, grouped, add) {
  count <- missing_counts(spec, data)
  seen <- unname(spec$missing_for[names(count)])
  if (length(count) && (identical(spec$missing, "ask") || !identical(seen, unname(count)))) {
    add("ask", "missing_values", missing_text(count))
  }
  if (identical(spec$missing, "zero")) {
    for (i in which(grouped & covs %in% names(count))) {
      add("block", "categorical_missing_zero", paste0("Missing ", covs[i], " can't be treated as 0 because it is categorical. Drop those rows instead."), i)
    }
  }
}

check_outcome <- function(spec, data, keep, add) {
  cols <- spec$cols
  event <- data[[cols$event]][keep]
  if (!any(event > 0)) add("block", "no_events", "There are no events in the rows used.")
  if (spec$family == "cox") {
    if (!all(event %in% c(0, 1))) {
      add("block", "event_codes", paste0(cols$event, " must be 0 (no event) or 1 (event)."))
    }
    if (length(cols$entry)) {
      bad <- sum(data[[cols$exit]][keep] <= data[[cols$entry]][keep])
      if (bad) add("block", "time_order", paste0(bad, " rows have an exit time that is not after the entry time."))
    }
  } else {
    if (any(event < 0)) add("block", "event_negative", paste0(cols$event, " has negative values."))
    bad <- sum(data[[cols$pyr]][keep] <= 0)
    if (bad) add("block", "pyr_not_positive", paste0(bad, " rows have person-years of 0 or less."))
  }
}

check_structure <- function(spec, data, keep, covs, grouped, add) {
  terms <- vapply(spec$rows, function(r) r$term, 1L)
  subs <- vapply(spec$rows, function(r) r$subterm, "")
  pars <- param_table(spec, data)
  if (!0L %in% terms) {
    add("block", "empty_term0", "Term 0 is empty. Put the baseline covariates there.")
  } else if (!all(seq(0, max(terms)) %in% terms)) {
    add("block", "term_gap", "Term numbers must run 0, 1, 2 without gaps.")
  }
  if (nrow(pars) == 0 || all(pars$fixed)) add("block", "no_free_params", "Every parameter is fixed, so there is nothing to fit.")
  if ((spec$family == "cox" || length(spec$cols$strata)) && !all(pars$fixed[covs[pars$row] == "CONST"])) {
    add("block", "free_intercept", "An intercept can't be estimated in this model. Remove it or fix it.", which(covs == "CONST")[1])
  }
  if (spec$family == "poisson" && length(spec$cols$strata) == 0 && !any(covs == "CONST" & terms == 0)) {
    add("warn", "no_intercept", "This model has no intercept, so the baseline rate is fixed at 1 per person-year. Add the intercept to term 0.")
  }
  keys <- unlist(lapply(spec$constraints, function(x) names(x$coef)))
  if (!all(keys %in% pars$key)) {
    add("block", "constraint_stale", "A constraint uses a parameter that is no longer in the model. Remove it.")
  }
  if (bug_fixed_param_err(spec, data)) {
    add("block", "fixed_param_err", "Colossus can't fit this one-term model correctly with a fixed parameter. The two-term form is equivalent.")
  }
  for (i in which(covs != "CONST")) {
    x <- data[[covs[i]]][keep]
    if (length(unique(x)) == 1) {
      add("block", "constant_covariate", paste0(covs[i], " has the same value in every row used, so it can't be estimated. Remove it."), i)
    } else if (grouped[i] && length(unique(x)) > MAX_LEVELS) {
      add("warn", "many_levels", paste0(covs[i], " has ", length(unique(x)), " categories. Is it really categorical?"), i)
    }
  }
  for (i in which(covs != "CONST" & !grouped & subs != "loglinear")) {
    size <- max(abs(data[[covs[i]]][keep]), na.rm = TRUE)
    if (size > 0 && size < 0.1) {
      add("warn", "small_scale", paste0(covs[i], " has very small values, which can stop the fit converging. Try smaller units, such as mGy instead of Gy."), i)
    }
  }
  dose <- !subs %in% c("loglinear", "linear", "plinear")
  for (term in intersect(terms[subs == "linear"], terms[dose])) {
    i <- which(dose & terms == term)[1]
    add("warn", "linear_quadratic_same_term", paste0(
      "In term ", term, " the linear part is multiplied by the ", tolower(SUBTERMS[[subs[i]]]$label),
      " part. To add them, use separate terms with product additive excess."
    ), i)
  }
}

# Colossus 1.6.4: unstratified one-term linear ERR Cox fits go wrong when a parameter is fixed
bug_fixed_param_err <- function(spec, data) {
  if (spec$family != "cox" || length(spec$cols$strata) > 0) return(FALSE)
  pars <- param_table(spec, data)
  length(unique(pars$term)) == 1 && sum(pars$tform == "plin") == 1 &&
    any(pars$tform == "loglin") && all(pars$tform %in% c("plin", "loglin")) && any(pars$fixed)
}

rewrite_two_term <- function(spec) {
  spec$rows <- lapply(spec$rows, function(row) {
    if (row$subterm == "plinear") {
      row$subterm <- "linear"
      row$term <- 1L
    }
    row
  })
  spec$combine <- "ME"
  spec$template <- "custom"
  spec
}

# Colossus 1.6.4: LikelihoodBound() fails with linear constraints
bug_constrained_bounds <- function(spec) length(spec$constraints) > 0
