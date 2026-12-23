g <- gui_env()
d <- sim_cohort(500)

flag <- function(spec, data, code) {
  out <- g$check_spec(spec, data)
  out$level[out$code == code]
}
err <- function(...) cox_spec(g, "linear_err", "dose", "sex", ...)
change <- function(...) {
  d2 <- data.table::copy(d)
  new <- list(...)
  for (nm in names(new)) data.table::set(d2, j = nm, value = new[[nm]])
  d2
}
one_term <- function(fixed = c(FALSE, TRUE)) {
  spec <- cox_spec(g)
  spec$rows <- list(g$new_row(0, "plinear", "dose", start = 0.4, fixed = fixed[1]), g$new_row(0, "loglinear", "sex", fixed = fixed[2]), g$new_row(0, "loglinear", "m"))
  spec
}

test_that("a sound model raises nothing", {
  expect_identical(nrow(g$check_spec(err(), d)), 0L)
  expect_identical(nrow(g$check_spec(pois_spec(g, "linear_err", "dose", "sex"), d)), 0L)
})

test_that("missing pieces of the model are named", {
  spec <- g$new_spec("cox")
  expect_identical(flag(spec, d, "no_outcome"), "block")
  expect_identical(flag(cox_spec(g), d, "no_rows"), "block")
})

test_that("covariates absent from the data are flagged on their row", {
  spec <- err()
  out <- g$check_spec(spec, d[, setdiff(names(d), "dose"), with = FALSE])
  expect_identical(out$level[out$code == "no_file_column"], "block")
  expect_identical(out$row[out$code == "no_file_column"], 2L)
})

test_that("outcome problems block the fit", {
  expect_identical(flag(err(), change(ev = as.character(d$ev)), "not_numeric"), "block")
  expect_identical(flag(err(), change(dose = as.character(d$dose)), "not_numeric"), "block")
  expect_identical(flag(err(), change(ev = d$ev + 1L), "event_codes"), "block")
  expect_identical(flag(err(), change(t0 = d$t1), "time_order"), "block")
  expect_identical(flag(err(), change(ev = 0L), "no_events"), "block")
  pois <- pois_spec(g, "linear_err", "dose", "sex")
  expect_identical(flag(pois, change(ev = -1L), "event_negative"), "block")
  expect_identical(flag(pois, change(t1 = 0), "pyr_not_positive"), "block")
})

test_that("model structure problems block the fit", {
  spec <- err()
  spec$rows <- lapply(spec$rows, function(r) {
    r$fixed <- TRUE
    r
  })
  expect_identical(flag(spec, d, "no_free_params"), "block")
  spec <- cox_spec(g)
  spec$rows <- list(g$new_row(1, "linear", "dose"))
  expect_identical(flag(spec, d, "empty_term0"), "block")
  spec$rows <- list(g$new_row(0, "loglinear", "sex"), g$new_row(2, "linear", "dose"))
  expect_identical(flag(spec, d, "term_gap"), "block")
})

test_that("missing values need a decision", {
  d2 <- change(dose = replace(d$dose, 1:50, NA))
  out <- g$check_spec(err(), d2)
  expect_identical(out$level[out$code == "missing_values"], "ask")
  expect_match(out$message[out$code == "missing_values"], "dose (50)", fixed = TRUE)
  for (choice in c("drop", "zero")) {
    spec <- g$choose_missing(err(), d2, choice)
    expect_length(flag(spec, d2, "missing_values"), 0)
  }
  spec <- cox_spec(g, "categorical", "cat")
  spec$missing <- "zero"
  expect_identical(flag(spec, change(cat = replace(d$cat, 1:5, NA)), "categorical_missing_zero"), "block")
})

test_that("missing outcomes ask once and are then dropped", {
  d2 <- change(ev = replace(d$ev, 1:7, NA))
  expect_identical(flag(err(), d2, "missing_values"), "ask")
  spec <- g$choose_missing(err(), d2, "zero")
  expect_identical(sum(g$kept_rows(spec, d2)), 493L)
  expect_identical(nrow(g$check_spec(spec, d2)), 0L)
})

test_that("suspicious models warn", {
  spec <- cox_spec(g)
  spec$rows <- list(g$new_row(0, "loglinear", "sex"), g$new_row(1, "linear", "dose"), g$new_row(1, "quadratic_dose", "dose"))
  expect_identical(flag(spec, d, "linear_quadratic_same_term"), "warn")
  spec$rows <- list(g$new_row(0, "loglinear", "id", categorical = TRUE))
  expect_identical(flag(spec, change(id = d$id %% 40), "many_levels"), "warn")
  expect_length(flag(cox_spec(g, "lq_err", "dose", "sex"), d, "linear_quadratic_same_term"), 0)
})

test_that("a constraint on a removed parameter blocks the fit", {
  spec <- err()
  spec$constraints <- list(list(coef = c(gone.1 = 1), value = 0))
  expect_identical(flag(spec, d, "constraint_stale"), "block")
})

test_that("the fixed-parameter bug is recognised only where it occurs", {
  expect_true(g$bug_fixed_param_err(one_term(), d))
  expect_identical(flag(one_term(), d, "fixed_param_err"), "block")
  expect_false(g$bug_fixed_param_err(one_term(c(FALSE, FALSE)), d))
  expect_false(g$bug_fixed_param_err(err(), d))
  spec <- one_term()
  spec$cols$strata <- "cat"
  expect_false(g$bug_fixed_param_err(spec, d))
  spec <- one_term()
  spec$family <- "poisson"
  spec$cols$pyr <- "t1"
  expect_false(g$bug_fixed_param_err(spec, d))
})

test_that("the two-term rewrite gives the right fit", {
  big <- sim_cohort(20000)
  spec <- g$rewrite_two_term(one_term())
  expect_false(g$bug_fixed_param_err(spec, big))
  pars <- g$param_table(spec, big)
  expect_identical(pars$start[pars$name == "dose"], 0.4)
  fit <- Colossus::CoxRun(stats::as.formula(g$build_formula(spec, big)), data.table::copy(big),
    a_n = pars$start, keep_constant = as.integer(pars$fixed), control = list(ncores = 1, verbose = 0, maxiter = 100, epsilon = 1e-7, ll_epsilon = 1e-9, deriv_epsilon = 1e-7)
  )
  hand <- optim(c(0.1, 0), function(b) -cox_ll(big, (1 + b[1] * big$dose) * exp(b[2] * big$m)), method = "BFGS", control = list(reltol = 1e-14))
  expect_equal(fit$LogLik, -hand$value, tolerance = 1e-7)
  expect_equal(fit$beta_0[match(c("dose", "m"), pars$name)], hand$par, tolerance = 1e-3)
})

test_that("bounds are refused for constrained models", {
  spec <- err()
  expect_false(g$bug_constrained_bounds(spec))
  spec$constraints <- list(list(coef = c(a.1 = 1), value = 0))
  expect_true(g$bug_constrained_bounds(spec))
})

test_that("very small dose units warn", {
  expect_identical(flag(err(), change(dose = d$dose / 1000), "small_scale"), "warn")
  expect_length(flag(err(), d, "small_scale"), 0)
})

test_that("a free intercept is blocked where it can't be estimated", {
  spec <- pois_spec(g, "linear_err", "dose", "sex")
  expect_length(flag(spec, d, "free_intercept"), 0)
  spec$cols$strata <- "cat"
  expect_identical(flag(spec, d, "free_intercept"), "block")
})

test_that("a covariate that never varies blocks the fit, because Colossus silently fixes it", {
  expect_identical(flag(err(), change(sex = 1), "constant_covariate"), "block")
  spec <- g$choose_missing(err(), change(dose = replace(d$dose, d$sex == 1, NA)), "drop")
  expect_identical(flag(spec, change(dose = replace(d$dose, d$sex == 1, NA)), "constant_covariate"), "block")
})

test_that("a missing-value choice covers only the gaps it was made for", {
  d2 <- change(sex = replace(d$sex, 1:5, NA))
  spec <- g$choose_missing(cox_spec(g, "loglinear", "sex"), d2, "zero")
  expect_length(flag(spec, d2, "missing_values"), 0)
  d2$dose[1:200] <- NA
  spec$rows <- c(spec$rows, list(g$new_row(1, "linear", "dose")))
  expect_identical(flag(spec, d2, "missing_values"), "ask")
  spec$rows <- spec$rows[1]
  expect_length(flag(spec, d2, "missing_values"), 0)
  d2$sex[6:9] <- NA
  expect_identical(flag(spec, d2, "missing_values"), "ask")
})

test_that("a column used as outcome and covariate is never filled with 0", {
  d2 <- change(t0 = replace(d$t0 + 0.1, 1:20, NA))
  spec <- g$choose_missing(cox_spec(g, "linear_err", "dose", "t0"), d2, "zero")
  expect_identical(sum(g$kept_rows(spec, d2)), 480L)
  expect_s3_class(g$check_spec(spec, d2), "data.frame")
  expect_identical(nrow(prepped(g, spec, d2)), 480L)
})

test_that("a Poisson model without an intercept warns", {
  spec <- pois_spec(g)
  spec$rows <- list(g$new_row(0, "loglinear", "sex"), g$new_row(1, "linear", "dose"))
  expect_identical(flag(spec, d, "no_intercept"), "warn")
  expect_length(flag(pois_spec(g, "linear_err", "dose"), d, "no_intercept"), 0)
  spec$cols$strata <- "cat"
  expect_length(flag(spec, d, "no_intercept"), 0)
})

test_that("an ID marked categorical is blocked before its parameters are built", {
  d2 <- data.table::data.table(id = as.character(1:2e5), t0 = 0, t1 = 1, ev = rep(0:1, 1e5))
  spec <- cox_spec(g)
  spec$rows <- list(g$new_row(0, "loglinear", "id", categorical = TRUE))
  expect_identical(flag(spec, d2, "too_many_levels"), "block")
  expect_lt(system.time(g$check_spec(spec, d2))[["elapsed"]], 1)
})

test_that("TRUE/FALSE covariates must be categorical", {
  expect_identical(flag(err(), change(sex = d$sex == 1), "not_numeric"), "block")
})
