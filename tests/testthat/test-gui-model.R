g <- gui_env()
d <- sim_cohort(500)

test_that("starting models give the documented formulas", {
  form <- function(...) g$build_formula(cox_spec(g, ...), d)
  expect_identical(form("loglinear", "dose", "sex"), "Cox(t0, t1, ev) ~ loglinear(sex, 0) + loglinear(dose, 0) + ME()")
  expect_identical(form("linear_err", "dose", "sex"), "Cox(t0, t1, ev) ~ loglinear(sex, 0) + linear(dose, 1) + ME()")
  expect_identical(form("lq_err", "dose", "sex"), "Cox(t0, t1, ev) ~ loglinear(sex, 0) + linear(dose, 1) + quadratic_dose(dose, 2) + PAE()")
  expect_identical(form("err_modifier", "dose", "sex", "m"), "Cox(t0, t1, ev) ~ loglinear(sex, 0) + loglinear(m, 1) + linear(dose, 1) + ME()")
  expect_identical(form("categorical", "cat", "sex"), "Cox(t0, t1, ev) ~ loglinear(sex, 0) + loglinear(factor(cat), 0) + ME()")
  expect_identical(
    g$build_formula(pois_spec(g, "linear_err", "dose", "sex"), d),
    "Poisson(t1, ev) ~ loglinear(CONST, 0) + loglinear(sex, 0) + linear(dose, 1) + ME()"
  )
})

test_that("a model without confounders keeps term 0 with a fixed constant", {
  pars <- g$param_table(cox_spec(g, "linear_err", "dose"), d)
  expect_identical(pars$name, c("CONST", "dose"))
  expect_identical(pars$fixed, c(TRUE, FALSE))
  expect_identical(pars$start[1], 0)
})

test_that("stratified models have no free intercept", {
  spec <- g$new_spec("poisson")
  spec$cols <- list(pyr = "t1", event = "ev", strata = "sex")
  pars <- g$param_table(g$apply_template(spec, "loglinear", "dose"), d)
  expect_identical(pars$name, "dose")
})

test_that("parameter order matches Colossus for every starting model and subterm", {
  specs <- list(
    cox_spec(g, "loglinear", "dose", c("sex", "m")), cox_spec(g, "linear_err", "dose", "sex"),
    cox_spec(g, "lq_err", "dose", "sex"), cox_spec(g, "err_modifier", "dose", "sex", "m"),
    cox_spec(g, "categorical", "cat", "sex"), pois_spec(g, "linear_err", "dose", "sex")
  )
  for (sub in names(g$SUBTERMS)) {
    spec <- cox_spec(g)
    spec$rows <- list(g$new_row(0, "loglinear", "sex"), g$new_row(1, sub, "dose"), g$new_row(1, "loglinear", "m"))
    specs <- c(specs, list(spec))
    expect_identical(nrow(g$param_table(spec, d)), length(g$SUBTERMS[[sub]]$params) + 2L)
  }
  for (spec in specs) expect_identical(g$param_table(spec, d)$name, colossus_names(g, spec, d))
})

test_that("the reference level is the chosen one", {
  spec <- cox_spec(g)
  spec$rows <- list(g$new_row(0, "loglinear", "cat", categorical = TRUE, ref = "2"))
  expect_identical(g$param_table(spec, d)$name, c("cat_1", "cat_3"))
  expect_identical(colossus_names(g, spec, d), c("cat_1", "cat_3"))
})

test_that("levels with spaces and commas work", {
  d2 <- data.table::copy(d)
  d2$job <- c("miner, uranium", "office", "x ray")[1 + d2$id %% 3]
  spec <- cox_spec(g)
  spec$rows <- list(g$new_row(0, "loglinear", "job", categorical = TRUE))
  expect_identical(g$param_table(spec, d2)$name, c("job_office", "job_x ray"))
  expect_identical(colossus_names(g, spec, d2), c("job_office", "job_x ray"))
})

test_that("one column can be used as a number and as categories", {
  spec <- cox_spec(g)
  spec$rows <- list(
    g$new_row(0, "loglinear", "cat", categorical = TRUE), g$new_row(1, "linear", "cat"),
    g$new_row(1, "loglinear", "cat", categorical = TRUE, ref = "3")
  )
  pars <- g$param_table(spec, d)
  expect_identical(anyDuplicated(pars$name), 0L)
  expect_identical(pars$name, colossus_names(g, spec, d))
})

test_that("awkward column names are made safe and unique, and labels keep the original", {
  x <- c("Cum Dose (Gy)", "Cum_Dose_Gy", "2nd_job", "dose")
  safe <- g$safe_names(x)
  expect_named(safe, x)
  expect_identical(anyDuplicated(unname(safe)), 0L)
  expect_identical(unname(make.names(safe)), unname(safe))
  expect_identical(safe[["dose"]], "dose")
  d2 <- data.table::copy(d)
  data.table::setnames(d2, c("dose", "sex"), c("Cum Dose (Gy)", "2nd_job"))
  spec <- cox_spec(g, "linear_err", "Cum Dose (Gy)", "2nd_job")
  expect_identical(g$param_table(spec, d2)$label, c("2nd_job", "Cum Dose (Gy)"))
  expect_identical(g$param_table(spec, d2)$name, colossus_names(g, spec, d2))
})

test_that("start values and fixed flags follow parameter order", {
  spec <- cox_spec(g)
  spec$rows <- list(
    g$new_row(0, "loglinear", "sex", start = 0.2),
    g$new_row(1, "linear_exponential_dose", "dose", start = c(0.5, 1, -0.3), fixed = c(FALSE, TRUE, FALSE))
  )
  pars <- g$param_table(spec, d)
  expect_identical(pars$start, c(0.2, 0.5, 1, -0.3))
  expect_identical(pars$fixed, c(FALSE, FALSE, TRUE, FALSE))
})

test_that("equations follow the way terms are combined", {
  eq <- g$build_equation(cox_spec(g, "linear_err", "dose", "sex"), d)
  for (part in c("exp(", "(1 + ", "sex", "dose")) expect_true(grepl(part, eq, fixed = TRUE), info = part)
  spec <- cox_spec(g, "lq_err", "dose", "sex")
  out <- vapply(c("ME", "PAE", "PA", "A", "M", "GMIX"), function(m) {
    spec$combine <- m
    g$build_equation(spec, d)
  }, "")
  expect_identical(anyDuplicated(out), 0L)
  text <- gsub("<[^>]+>", "", out)
  expect_match(text[["PAE"]], "exp(\u03b21\u00b7sex) \u00d7 (1 + \u03b22\u00b7dose + \u03b23\u00b7dose2)", fixed = TRUE)
  expect_match(text[["ME"]], "(1 + \u03b22\u00b7dose) \u00d7 (1 + \u03b23\u00b7dose2)", fixed = TRUE)
  expect_match(text[["PA"]], "\u00d7 (\u03b22\u00b7dose + \u03b23\u00b7dose2)", fixed = TRUE)
  expect_match(text[["A"]], "exp(\u03b21\u00b7sex) + \u03b22\u00b7dose + \u03b23\u00b7dose2", fixed = TRUE)
})

test_that("column names can't inject markup into the equation", {
  d2 <- data.table::copy(d)
  data.table::setnames(d2, "dose", "<script>dose")
  expect_false(grepl("<script>", g$build_equation(cox_spec(g, "linear_err", "<script>dose"), d2), fixed = TRUE))
})

test_that("default starting values follow the data", {
  start <- function(spec, data) g$param_table(spec, data)$start
  d2 <- data.table::copy(d)
  d2$dose <- c(0, 2)[1 + d2$id %% 2]
  expect_equal(start(cox_spec(g, "linear_err", "dose", "sex"), d2), c(0, 0.05))
  expect_equal(start(cox_spec(g, "lq_err", "dose", "sex"), d2), c(0, 0.05, 0.025))
  pois <- start(pois_spec(g, "linear_err", "dose", "sex"), d)
  expect_equal(pois[1], log(sum(d$ev) / sum(d$t1)), tolerance = 0.01)
})

test_that("the intercept follows the model type and strata", {
  names_of <- function(spec) g$param_table(spec, d)[, c("name", "fixed")]
  spec <- cox_spec(g, "linear_err", "dose", "sex")
  spec$cols$pyr <- "t1"
  spec$family <- "poisson"
  spec <- g$sync_intercept(spec)
  expect_identical(names_of(spec)$name, c("CONST", "sex", "dose"))
  spec$cols$strata <- "cat"
  expect_identical(names_of(g$sync_intercept(spec))$name, c("sex", "dose"))
  alone <- pois_spec(g, "linear_err", "dose")
  alone$cols$strata <- "cat"
  expect_identical(names_of(g$sync_intercept(alone))$fixed, c(TRUE, FALSE))
  back <- g$sync_intercept(alone)
  back$cols$strata <- character()
  expect_identical(names_of(g$sync_intercept(back))$fixed, c(FALSE, FALSE))
})

test_that("rows are arranged by term with log-linear parts first", {
  spec <- cox_spec(g)
  spec$rows <- list(g$new_row(1, "linear", "dose"), g$new_row(0, "loglinear", "sex"), g$new_row(1, "loglinear", "m"))
  out <- g$arrange_rows(spec)
  expect_identical(vapply(out$rows, function(r) r$covariate, ""), c("sex", "m", "dose"))
  expect_identical(g$arrange_rows(out), out)
  expect_identical(g$arrange_rows(cox_spec(g)), cox_spec(g))
})

test_that("the step equation includes the threshold itself, as Colossus does", {
  spec <- cox_spec(g)
  spec$rows <- list(g$new_row(0, "loglinear", "sex"), g$new_row(1, "step_dose", "dose"))
  expect_match(g$build_equation(spec, d), "\u2265", fixed = TRUE)
})

test_that("equations with many categories are shortened", {
  d2 <- data.table::copy(d)
  d2$site <- d2$id %% 100
  spec <- cox_spec(g)
  spec$rows <- list(g$new_row(0, "loglinear", "site", categorical = TRUE))
  eq <- g$build_equation(spec, d2)
  expect_match(eq, "\u2026", fixed = TRUE)
  expect_match(eq, "site = 99", fixed = TRUE)
  expect_false(grepl("site = 50", eq, fixed = TRUE))
})

test_that("columns can share names the script uses itself", {
  expect_false(any(g$safe_names(c("df", "CONST", "strata_group")) %in% c("df", "strata_group")))
})
