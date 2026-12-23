estimate_table <- function(fit) {
  pars <- fit$params
  est <- fit$result$beta_0
  se <- ifelse(pars$fixed, NA, fit$result$Standard_Error)
  half <- stats::qnorm(0.975) * se
  out <- data.frame(
    parameter = pars$label, term = pars$term,
    subterm = vapply(fit$spec$rows[pars$row], function(r) SUBTERMS[[r$subterm]]$label, ""),
    estimate = est, se = se, wald_low = est - half, wald_high = est + half,
    p = 2 * stats::pnorm(-abs(est / se)), fixed = pars$fixed,
    lik_low = NA_real_, lik_high = NA_real_, lik_note = ""
  )
  for (i in names(fit$bounds)) {
    bound <- fit$bounds[[i]]
    ok <- bound$converged %in% TRUE & is.finite(bound$limits)
    k <- as.integer(i)
    out$lik_low[k] <- if (ok[1]) bound$limits[1] else NA
    out$lik_high[k] <- if (ok[2]) bound$limits[2] else NA
    if (!all(ok)) {
      out$lik_note[k] <- paste(paste(c("lower", "upper")[!ok], collapse = " and "), "did not converge")
    }
  }
  out
}

# Colossus can report convergence for a parameter that is stuck or was silently held fixed.
# score * se is how many standard errors away the best estimate still seems to be.
has_converged <- function(fit) {
  res <- fit$result
  if (!isTRUE(res$Converged)) {
    # With millions of rows the fixed score limit can be out of reach
    if (length(fit$spec$constraints)) return(FALSE)
    free <- !fit$params$fixed
    se <- res$Standard_Error[free]
    return(isTRUE(all(se > 0 & abs(res$First_Der[free] * se) < 0.001)))
  }
  held <- res$model$keep_constant
  if (length(held) == nrow(fit$params) && any(held != as.integer(fit$params$fixed))) return(FALSE)
  if (length(fit$spec$constraints)) return(TRUE)
  check <- !fit$params$fixed & !grepl("_int$", fit$params$tform)
  left <- abs(res$First_Der * res$Standard_Error)[check]
  !any(left > 0.05, na.rm = TRUE)
}

fit_summary <- function(fit) {
  res <- fit$result
  list(
    converged = has_converged(fit), m2ll = -2 * res$LogLik, aic = res$AIC, deviance = res$Deviance,
    events = fit$events, rows_used = fit$rows_used, rows_dropped = fit$rows_dropped
  )
}

compare_fits <- function(alt, null) {
  if (!identical(alt$row_hash, null$row_hash)) {
    return("These fits don't use the same rows, outcome and strata, so they can't be compared.")
  }
  if (!has_converged(alt) || !has_converged(null)) {
    return("Both fits must converge before they can be compared.")
  }
  ties <- function(fit) utils::modifyList(default_control(), fit$spec$control)$ties
  if (alt$spec$family == "cox" && ties(alt) != ties(null)) {
    return("These fits handle tied event times differently, so they can't be compared.")
  }
  free <- function(fit) sum(!fit$params$fixed) - length(fit$spec$constraints)
  df <- as.integer(free(alt) - free(null))
  if (df <= 0) return("The larger model must have more free parameters than the smaller one.")
  difference <- 2 * (alt$result$LogLik - null$result$LogLik)
  if (difference < -0.001) {
    return("The larger model fits worse than the smaller one, so at least one fit missed its best estimates. Try other starting values.")
  }
  difference <- max(difference, 0)
  list(difference = difference, df = df, p = stats::pchisq(difference, df, lower.tail = FALSE))
}

save_session <- function(path, specs, sources, active = NULL) {
  specs <- lapply(specs, function(spec) {
    spec$constraints <- lapply(spec$constraints, function(x) list(coef = as.list(x$coef), value = x$value))
    spec$cols$strata <- as.list(spec$cols$strata)
    spec$missing_for <- as.list(spec$missing_for)
    spec
  })
  out <- list(colossus_session = 1, specs = specs, sources = as.list(sources), active = active)
  writeLines(jsonlite::toJSON(out, auto_unbox = TRUE, digits = NA, null = "null", pretty = TRUE), path)
}

load_session <- function(path) {
  bad <- function(...) stop(basename(path), " is not a Colossus session file.", call. = FALSE)
  tryCatch(
    {
      raw <- jsonlite::fromJSON(paste(readLines(path, warn = FALSE), collapse = "\n"), simplifyVector = FALSE)
      stopifnot(identical(as.numeric(raw$colossus_session), 1))
      list(specs = lapply(raw$specs, restore_spec), sources = lapply(raw$sources, restore_source), active = if (!is.null(raw$active)) text1(raw$active))
    },
    error = bad
  )
}

text1 <- function(x) {
  stopifnot(is.character(x), length(x) == 1)
  x
}

numbers <- function(x) {
  if (is.null(x)) return(NULL)
  x <- unlist(x)
  stopifnot(is.numeric(x))
  as.numeric(x)
}

restore_source <- function(raw) {
  if (is.character(raw)) return(text1(raw))
  flag <- function(x) isTRUE(x)
  named <- function(x) if (!is.null(x)) text1(x)
  py <- raw$pyears
  splits <- lapply(py$splits, function(s) {
    list(col = text1(s$col), values = flag(s$values), cuts = numbers(s$cuts), zero = flag(s$zero), text = flag(s$text))
  })
  stopifnot(text1(raw$result) %in% c("bands", "grouped"), text1(py$mode) %in% c("whole", "split"))
  out <- new_pyears(named(py$event), named(py$entry), named(py$exit), named(py$pyr), py$mode, numbers(py$time$cuts), splits)
  out$pyr_ready <- flag(py$pyr_ready)
  out$existing <- vapply(py$existing, text1, "")
  if (length(out$existing) == 0) out$existing <- character()
  list(from = restore_source(raw$from), pyears = out, result = raw$result)
}

# Session text ends up in R code, so every field is checked on the way in
restore_spec <- function(raw) {
  one_of <- function(x, choices) {
    stopifnot(text1(x) %in% choices)
    x
  }
  spec <- new_spec(one_of(raw$family, c("cox", "poisson")))
  for (x in c("entry", "exit", "event", "pyr")) {
    if (!is.null(raw$cols[[x]])) spec$cols[[x]] <- text1(raw$cols[[x]])
  }
  spec$cols$strata <- vapply(raw$cols$strata, text1, "")
  if (length(spec$cols$strata) == 0) spec$cols$strata <- character()
  spec$rows <- lapply(raw$rows, function(r) {
    row <- new_row(
      numbers(r$term), one_of(r$subterm, names(SUBTERMS)), text1(r$covariate), isTRUE(r$categorical),
      ref = if (!is.null(r$ref)) text1(r$ref), start = numbers(r$start), fixed = unlist(r$fixed)
    )
    stopifnot(is.null(row$fixed) || is.logical(row$fixed), length(row$term) == 1)
    row$id <- text1(r$id)
    row
  })
  spec$combine <- one_of(raw$combine, names(COMBINE))
  spec$gmix$theta <- numbers(raw$gmix$theta)
  types <- unlist(raw$gmix$types)
  stopifnot(length(spec$gmix$theta) == 1, all(types %in% c("e", "r")))
  spec$gmix$types <- if (length(types)) types else character()
  spec$constraints <- lapply(raw$constraints, function(x) {
    list(coef = stats::setNames(numbers(x$coef), names(x$coef)), value = numbers(x$value))
  })
  known <- setdiff(names(default_control()), "ncores")
  for (x in names(raw$control)) {
    one_of(x, known)
    spec$control[[x]] <- if (x == "ties") one_of(raw$control$ties, c("breslow", "efron")) else numbers(raw$control[[x]])
  }
  spec$missing <- one_of(raw$missing, c("ask", "drop", "zero"))
  if (length(raw$missing_for)) spec$missing_for <- stats::setNames(numbers(raw$missing_for), names(raw$missing_for))
  spec$template <- one_of(raw$template, c(names(TEMPLATES), "custom"))
  spec
}
