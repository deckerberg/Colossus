SUBTERMS <- list(
  loglinear = list(label = "Log-linear", advanced = FALSE, tform = "loglin", params = ""),
  linear = list(label = "Linear", advanced = FALSE, tform = "lin", params = ""),
  plinear = list(label = "Product linear (1 + bx)", advanced = FALSE, tform = "plin", params = ""),
  quadratic_dose = list(label = "Quadratic", advanced = TRUE, tform = "quad_slope", params = ""),
  loglinear_dose = list(
    label = "Exponential dose", advanced = TRUE,
    tform = c("loglin_slope", "loglin_top"), params = c("multiplier", "exponent")
  ),
  linear_dose = list(
    label = "Linear threshold", advanced = TRUE,
    tform = c("lin_slope", "lin_int"), params = c("slope", "threshold")
  ),
  step_dose = list(
    label = "Step", advanced = TRUE,
    tform = c("step_slope", "step_int"), params = c("height", "threshold")
  ),
  linear_quadratic_dose = list(
    label = "Linear then quadratic", advanced = TRUE,
    tform = c("lin_quad_slope", "lin_quad_int"), params = c("slope", "change point")
  ),
  linear_exponential_dose = list(
    label = "Linear then exponential", advanced = TRUE,
    tform = c("lin_exp_slope", "lin_exp_int", "lin_exp_exp_slope"),
    params = c("slope", "change point", "exponential slope")
  )
)

COMBINE <- c(
  ME = "Multiplicative excess", M = "Multiplicative", A = "Additive",
  PA = "Product additive", PAE = "Product additive excess", GMIX = "Geometric mixture"
)

TEMPLATES <- c(
  loglinear = "Log-linear", linear_err = "Linear ERR", lq_err = "Linear-quadratic ERR",
  err_modifier = "Linear ERR with effect modification", categorical = "Dose categories"
)

new_spec <- function(family = c("cox", "poisson")) {
  list(
    family = match.arg(family),
    cols = list(entry = NULL, exit = NULL, event = NULL, pyr = NULL, strata = character()),
    rows = list(),
    combine = "ME",
    gmix = list(theta = 0.5, types = character()),
    constraints = list(),
    control = list(),
    missing = "ask",
    missing_for = numeric(),
    template = "custom"
  )
}

new_row <- function(term, subterm, covariate, categorical = FALSE, ref = NULL, start = NULL, fixed = NULL) {
  list(
    id = basename(tempfile("r")), term = as.integer(term), subterm = subterm,
    covariate = covariate, categorical = categorical, ref = ref, start = start, fixed = fixed
  )
}

apply_template <- function(spec, name, dose, confounders = character(), modifiers = character()) {
  logl <- function(term, cols) lapply(cols, function(x) new_row(term, "loglinear", x))
  base <- logl(0, confounders)
  if (spec$family == "poisson" && length(spec$cols$strata) == 0) {
    base <- c(logl(0, "CONST"), base)
  }
  if (length(base) == 0 && !name %in% c("loglinear", "categorical")) {
    base <- list(new_row(0, "loglinear", "CONST", start = 0, fixed = TRUE))
  }
  spec$combine <- "ME"
  extra <- switch(name,
    loglinear = logl(0, dose),
    linear_err = list(new_row(1, "linear", dose)),
    lq_err = {
      spec$combine <- "PAE"
      list(new_row(1, "linear", dose), new_row(2, "quadratic_dose", dose))
    },
    err_modifier = c(logl(1, modifiers), list(new_row(1, "linear", dose))),
    categorical = list(new_row(0, "loglinear", dose, categorical = TRUE))
  )
  spec$rows <- c(base, extra)
  spec$constraints <- list()
  spec$template <- name
  spec
}

# Free intercept for unstratified Poisson, none otherwise. Term 0 is never left empty.
sync_intercept <- function(spec) {
  if (length(spec$rows) == 0) return(spec)
  const <- vapply(spec$rows, function(r) r$covariate == "CONST", NA)
  term0 <- vapply(spec$rows, function(r) r$term == 0, NA)
  wanted <- spec$family == "poisson" && length(spec$cols$strata) == 0
  if (wanted) {
    if (!any(const & term0)) {
      spec$rows <- c(list(new_row(0, "loglinear", "CONST")), spec$rows)
    } else if (all(spec$rows[[which(const & term0)[1]]]$fixed %in% TRUE)) {
      i <- which(const & term0)[1]
      spec$rows[[i]]["start"] <- list(NULL)
      spec$rows[[i]]["fixed"] <- list(NULL)
    }
  } else if (any(const)) {
    if (any(term0 & !const)) {
      spec$rows <- spec$rows[!const]
    } else {
      i <- which(const)[1]
      spec$rows[[i]]$start <- 0
      spec$rows[[i]]$fixed <- TRUE
    }
  }
  spec
}

# Colossus 1.6.4 can stop short when a log-linear part follows a dose part in its term
arrange_rows <- function(spec) {
  term <- vapply(spec$rows, function(r) as.integer(r$term), 1L)
  dose <- vapply(spec$rows, function(r) r$subterm != "loglinear", NA)
  spec$rows <- spec$rows[order(term, dose)]
  spec
}

safe_names <- function(x) {
  x <- unique(x)
  ok <- grepl("^[A-Za-z][A-Za-z0-9._]*$", x) & make.names(x) == x & !x %in% c("df", "strata_group")
  out <- x
  clean <- gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", x[!ok]))
  clean <- ifelse(grepl("^[A-Za-z]", clean), clean, paste0("x", clean))
  clean <- ifelse(clean %in% c("df", "strata_group"), paste0(clean, "_col"), clean)
  out[!ok] <- make.names(clean)
  # names that were already fine keep their spelling
  out[order(!ok)] <- make.unique(out[order(!ok)], sep = "_")
  stats::setNames(out, x)
}

outcome_columns <- function(spec) {
  unique(c(
    if (spec$family == "cox") c(spec$cols$entry, spec$cols$exit) else spec$cols$pyr,
    spec$cols$event, spec$cols$strata
  ))
}

needed_columns <- function(spec) {
  unique(c(outcome_columns(spec), setdiff(covariates(spec), "CONST")))
}

covariates <- function(spec) {
  unique(vapply(spec$rows, function(r) r$covariate, ""))
}

# Rows kept for the fit: outcome columns must be present, covariates too when dropping
kept_rows <- function(spec, data) {
  cols <- if (identical(spec$missing, "zero")) outcome_columns(spec) else needed_columns(spec)
  cols <- intersect(cols, names(data))
  if (length(cols) == 0) return(rep(TRUE, nrow(data)))
  stats::complete.cases(as.data.frame(data)[cols])
}

row_levels <- function(row, data, keep = rep(TRUE, nrow(data))) {
  x <- data[[row$covariate]][keep]
  lev <- if (is.factor(x)) levels(droplevels(x)) else as.character(sort(unique(x)))
  ref <- if (length(row$ref) == 1 && row$ref %in% lev) row$ref else lev[1]
  c(ref, setdiff(lev, ref))
}

# Column each row uses. A column used two ways gets a copy for the categorical use.
design_columns <- function(spec, data) {
  safe <- safe_names(c(needed_columns(spec), "CONST"))
  uses <- vapply(spec$rows, function(r) {
    if (isTRUE(r$categorical)) paste("cat", r$id) else "number"
  }, "")
  covs <- vapply(spec$rows, function(r) r$covariate, "")
  outcome <- outcome_columns(spec)
  vapply(seq_along(spec$rows), function(i) {
    name <- safe[[covs[i]]]
    shared <- covs == covs[i] & uses != uses[i]
    if (uses[i] != "number" && (any(shared) || covs[i] %in% outcome)) {
      name <- paste0(name, "_group", i)
    }
    name
  }, "")
}

SLOPES <- c("lin", "plin", "quad_slope", "loglin_slope", "lin_slope", "step_slope", "lin_quad_slope", "lin_exp_slope")

# Starting values on the scale of the data; the same number for every dataset often fails to converge
default_start <- function(row, spec, data, keep, n) {
  if (length(row$start) == 1) return(rep(row$start, n))
  if (row$covariate == "CONST") {
    if (spec$family != "poisson") return(0)
    rate <- sum(data[[spec$cols$event]][keep]) / sum(data[[spec$cols$pyr]][keep])
    return(if (is.finite(rate) && rate > 0) signif(log(rate), 3) else -5)
  }
  if (row$subterm == "loglinear") return(rep(0, n))
  x <- data[[row$covariate]][keep]
  if (isTRUE(row$categorical) || !is.numeric(x)) return(rep(0.1, n))
  x <- abs(x[!is.na(x) & x != 0])
  if (length(x) == 0) return(rep(0.1, n))
  slope <- signif(0.1 / mean(x), 2)
  middle <- signif(stats::median(x), 2)
  switch(row$subterm,
    quadratic_dose = signif(0.1 / mean(x^2), 2),
    loglinear_dose = c(0.1, signif(0.1 / mean(x), 2)),
    linear_dose = c(slope, middle),
    step_dose = c(0.1, middle),
    linear_quadratic_dose = c(slope, middle),
    linear_exponential_dose = c(slope, middle, -signif(0.1 / mean(x), 2)),
    rep(slope, n)
  )
}

param_table <- function(spec, data) {
  keep <- kept_rows(spec, data)
  cols <- design_columns(spec, data)
  out <- lapply(seq_along(spec$rows), function(i) {
    row <- spec$rows[[i]]
    sub <- SUBTERMS[[row$subterm]]
    if (isTRUE(row$categorical)) {
      lev <- row_levels(row, data, keep)[-1]
      part <- lev
      name <- paste(rep(cols[i], length(lev)), lev, sep = "_")
      label <- paste(rep(row$covariate, length(lev)), lev, sep = " = ")
      tform <- rep(sub$tform[1], length(lev))
    } else {
      part <- as.character(seq_along(sub$params))
      name <- rep(cols[i], length(part))
      if (length(part) > 1) name[2] <- paste0(name[2], if (row$subterm == "loglinear_dose") "" else ":intercept")
      label <- ifelse(sub$params == "", row$covariate, paste0(row$covariate, " (", sub$params, ")"))
      if (row$covariate == "CONST") label <- "Intercept"
      tform <- sub$tform
    }
    n <- length(part)
    fixed <- if (length(row$fixed) == n) as.logical(row$fixed) else rep(isTRUE(row$fixed), n)
    data.frame(
      name = name, label = label, row = rep(i, n), key = paste(rep(row$id, n), part, sep = "."),
      term = rep(row$term, n), tform = tform,
      start = as.numeric(if (length(row$start) == n) row$start else default_start(row, spec, data, keep, n)),
      fixed = fixed, auto = tform %in% SLOPES & !fixed & length(row$start) == 0
    )
  })
  if (length(out) == 0) {
    return(data.frame(
      name = character(), label = character(), row = integer(), key = character(), term = integer(),
      tform = character(), start = numeric(), fixed = logical(), auto = logical()
    ))
  }
  do.call(rbind, out)
}
