skip_on_cran()
skip_if_not_installed("shiny")
skip_if_not_installed("bslib")
g <- gui_env()

finish <- function(session, state) {
  tries <- 0
  while (!is.null(shiny::isolate(state$job)) && (tries <- tries + 1) < 1200) {
    Sys.sleep(0.1)
    session$elapse(400)
  }
}
example_err <- function(session) {
  session$setInputs(`data-example` = 1)
  session$setInputs(
    `model-family` = "cox", `model-entry` = "entry_age", `model-exit` = "exit_age", `model-event` = "case", `model-strata` = NULL
  )
  session$setInputs(`model-template` = "linear_err", `model-dose` = "dose", `model-confounders` = "sex", `model-build` = 1)
}

test_that("example data to a linear ERR fit", {
  shiny::testServer(g$gui_server, {
    example_err(session)
    expect_length(state$spec$rows, 2)
    expect_identical(nrow(problems()), 0L)
    session$setInputs(`model-fit` = 1)
    finish(session, state)
    expect_length(state$fits, 1)
    expect_true(state$fits[[1]]$result$Converged)
    expect_identical(state$fits[[1]]$dataset, state$active)
  })
})

test_that("editing makes a model custom and leaves earlier fits alone", {
  shiny::testServer(g$gui_server, {
    example_err(session)
    session$setInputs(`model-fit` = 1)
    finish(session, state)
    before <- state$fits[[1]]$spec
    id <- state$spec$rows[[2]]$id
    session$setInputs(`model-edit` = list(row = id, field = "start", k = 1, value = "0.7"))
    expect_identical(state$spec$rows[[2]]$start, 0.7)
    expect_identical(state$spec$template, "custom")
    expect_identical(state$fits[[1]]$spec, before)
  })
})

test_that("table edits change the model", {
  shiny::testServer(g$gui_server, {
    example_err(session)
    edit <- function(i, field, value, k = 1) {
      session$setInputs(`model-edit` = list(row = state$spec$rows[[i]]$id, field = field, k = k, value = value, n = runif(1)))
    }
    edit(2, "fixed", TRUE)
    expect_true(state$spec$rows[[2]]$fixed)
    edit(2, "subterm", "linear_dose")
    expect_null(state$spec$rows[[2]]$start)
    expect_identical(sum(g$param_table(state$spec, state$datasets[[state$active]])$row == 2), 2L)
    edit(2, "start", "3", k = 2)
    expect_identical(state$spec$rows[[2]]$start[2], 3)
    edit(2, "start", "abc", k = 2)
    expect_identical(state$spec$rows[[2]]$start[2], 3)
    edit(1, "covariate", "birth_cohort")
    expect_true(state$spec$rows[[1]]$categorical)
    edit(1, "ref", "1930s")
    expect_identical(state$spec$rows[[1]]$ref, "1930s")
    edit(1, "remove", TRUE)
    expect_length(state$spec$rows, 1)
    session$setInputs(`model-add` = 1)
    expect_length(state$spec$rows, 2)
  })
})

test_that("switching to a dataset without the dose keeps the row and flags it", {
  shiny::testServer(g$gui_server, {
    example_err(session)
    other <- data.table::copy(state$datasets[[state$active]])[, dose := NULL]
    state$datasets$other <- other
    state$active <- "other"
    session$flushReact()
    expect_length(state$spec$rows, 2)
    expect_true("no_file_column" %in% problems()$code)
    session$setInputs(`model-fit` = 1)
    expect_null(state$job)
  })
})

test_that("missing values stop the fit until a choice is made", {
  shiny::testServer(g$gui_server, {
    example_err(session)
    d <- data.table::copy(state$datasets[[state$active]])
    d$dose[1:100] <- NA
    state$datasets$gaps <- d
    state$active <- "gaps"
    session$flushReact()
    expect_false(can_fit())
    session$setInputs(`model-fit` = 1)
    expect_null(state$job)
    session$setInputs(`model-missing` = "drop")
    expect_true(can_fit())
  })
})

test_that("the fixed-parameter problem offers the two-term form", {
  shiny::testServer(g$gui_server, {
    example_err(session)
    spec <- state$spec
    spec$rows <- list(g$new_row(0, "plinear", "dose", fixed = TRUE, start = 0.5), g$new_row(0, "loglinear", "sex"))
    state$spec <- spec
    session$flushReact()
    expect_false(can_fit())
    session$setInputs(`model-two_term` = 1)
    expect_true(can_fit())
  })
})

test_that("bounds attach to their fit and cancelling clears the job", {
  shiny::testServer(g$gui_server, {
    example_err(session)
    session$setInputs(`model-fit` = 1)
    finish(session, state)
    session$setInputs(`results-which` = "1", `results-bound_all` = 1)
    finish(session, state)
    expect_named(state$fits[[1]]$bounds, c("1", "2"))
    session$setInputs(`model-fit` = 2)
    session$setInputs(`model-cancel` = 1)
    expect_null(state$job)
    expect_length(state$fits, 1)
  })
})

test_that("a constraint is added, and bounds are refused for that fit", {
  shiny::testServer(g$gui_server, {
    example_err(session)
    keys <- g$param_table(state$spec, state$datasets[[state$active]])$key
    session$setInputs(`model-con_a` = keys[1], `model-con_ca` = 1, `model-con_b` = keys[2], `model-con_cb` = -1, `model-con_v` = 0, `model-con_add` = 1)
    expect_length(state$spec$constraints, 1)
    session$setInputs(`model-fit` = 1)
    finish(session, state)
    session$setInputs(`results-which` = "1", `results-bound_all` = 1)
    expect_null(state$job)
  })
})

test_that("file loading reports errors and gives unique names", {
  shiny::testServer(g$gui_server, {
    dir <- withr::local_tempdir()
    data.table::fwrite(sim_cohort(20), file.path(dir, "a.csv"))
    session$setInputs(`data-pick` = file.path(dir, "a.csv"))
    session$setInputs(`data-pick` = file.path(dir, "missing.csv"))
    session$setInputs(`data-pick` = file.path(dir, "a.csv"))
    expect_length(state$datasets, 2)
    expect_identical(anyDuplicated(names(state$datasets)), 0L)
    expect_identical(unname(state$sources[[1]]), file.path(dir, "a.csv"))
  })
})

test_that("the launcher names missing packages and checks its input", {
  local_mocked_bindings(gui_packages_missing = function() c("shiny", "bslib"), .package = "Colossus")
  expect_error(Colossus::colossus_gui(), 'install.packages(c("shiny", "bslib"))', fixed = TRUE)
  local_mocked_bindings(gui_packages_missing = function() character(), .package = "Colossus")
  expect_error(Colossus::colossus_gui(1:3), "data frame")
})

test_that("opening a session restores the model and its data", {
  file <- withr::local_tempfile(fileext = ".json")
  spec <- cox_spec(g, "linear_err", "dose", "sex")
  spec$cols <- list(entry = "entry_age", exit = "exit_age", event = "case", pyr = NULL, strata = "birth_cohort")
  g$save_session(file, list(spec), c(cohort.csv = g$example_file(), gone.csv = "/nope/gone.csv"))
  shiny::testServer(g$gui_server, {
    session$setInputs(session_file = list(datapath = file))
    expect_named(state$datasets, "cohort.csv")
    expect_equal(state$spec$rows, spec$rows)
    expect_identical(state$spec$cols$strata, "birth_cohort")
    expect_true(can_fit())
  })
})

test_that("outcome columns missing from a new dataset stay visible and block the fit", {
  shiny::testServer(g$gui_server, {
    example_err(session)
    session$setInputs(`model-strata` = "birth_cohort")
    state$datasets$other <- data.table::copy(state$datasets[[1]])[, c("entry_age", "birth_cohort") := NULL]
    state$active <- "other"
    session$flushReact()
    html <- output$`model-outcome`$html
    expect_match(html, "entry_age (not in data)", fixed = TRUE)
    expect_match(html, "birth_cohort (not in data)", fixed = TRUE)
    expect_false(can_fit())
  })
})

test_that("a session reopens on the dataset it was saved with, once", {
  dir <- withr::local_tempdir()
  for (x in c("a.csv", "b.csv")) data.table::fwrite(sim_cohort(50), file.path(dir, x))
  file <- file.path(dir, "s.json")
  sources <- c(a.csv = file.path(dir, "a.csv"), b.csv = file.path(dir, "b.csv"))
  g$save_session(file, list(cox_spec(g, "linear_err", "dose", "sex")), sources, active = "a.csv")
  shiny::testServer(g$gui_server, {
    session$setInputs(session_file = list(datapath = file, n = 1))
    expect_identical(state$active, "a.csv")
    session$setInputs(session_file = list(datapath = file, n = 2))
    expect_named(state$datasets, c("a.csv", "b.csv"))
    expect_identical(state$active, "a.csv")
  })
})

test_that("a Poisson model built row by row gets an intercept, and IDs are not offered first", {
  shiny::testServer(g$gui_server, {
    session$setInputs(`data-example` = 1)
    state$datasets$ids <- cbind(data.table::data.table(name = paste0("p", 1:5000)), state$datasets[[1]])
    state$active <- "ids"
    session$setInputs(`model-family` = "poisson", `model-pyr` = "person_years", `model-event` = "case", `model-add` = 1)
    expect_identical(state$spec$rows[[1]]$covariate, "CONST")
    expect_false("name" %in% g$covariates(state$spec))
  })
})

test_that("rows added in any order are arranged", {
  shiny::testServer(g$gui_server, {
    example_err(session)
    spec <- state$spec
    spec$rows <- c(spec$rows, list(g$new_row(1, "loglinear", "sex")))
    state$spec <- spec
    session$flushReact()
    expect_identical(vapply(state$spec$rows, function(r) r$subterm, ""), c("loglinear", "loglinear", "linear"))
  })
})

pyears_ready <- function(session) {
  session$setInputs(`data-example` = 1)
  session$elapse(600)
}

test_that("the example data gives a table straight away", {
  shiny::testServer(g$gui_server, {
    pyears_ready(session)
    html <- output$`pyears-grid`$html
    expect_match(html, ">dose</th>", fixed = TRUE)
    expect_match(html, "Total", fixed = TRUE)
    expect_match(output$`pyears-account`$html, "All 462 cases", fixed = TRUE)
  })
})

test_that("a table goes to a finished Poisson fit", {
  for (button in c("pyears-grouped", "pyears-bands")) {
    shiny::testServer(g$gui_server, {
      pyears_ready(session)
      session$setInputs(`pyears-mode` = "whole")
      do.call(session$setInputs, stats::setNames(list(1), button))
      expect_length(state$datasets, 2)
      expect_identical(state$spec$family, "poisson")
      expect_identical(state$spec$cols$strata, "age_band")
      expect_identical(state$spec$cols$event, if (button == "pyears-grouped") "cases" else "case")
      session$setInputs(`model-template` = "linear_err", `model-dose` = "dose", `model-build` = 1)
      expect_true(can_fit())
      session$setInputs(`model-fit` = 1)
      finish(session, state)
      expect_length(state$fits, 1)
      script <- g$fit_script(state$fits[[1]], state$datasets)
      expect_match(paste(script, collapse = "\n"), if (button == "pyears-grouped") "names(df) <- c(\"age_band\"" else "df$age_band <- cut", fixed = TRUE)
    })
  }
})

test_that("bad cut points keep the last good table and block its use", {
  shiny::testServer(g$gui_server, {
    pyears_ready(session)
    session$setInputs(`pyears-cuts0` = "40, 60")
    session$elapse(600)
    good <- output$`pyears-grid`$html
    expect_match(good, "40-60", fixed = TRUE)
    session$setInputs(`pyears-cuts0` = "60, 40")
    session$elapse(600)
    expect_match(output$`pyears-grid`$html, "40-60", fixed = TRUE)
    expect_match(output$`pyears-note0`$html, "increasing", fixed = TRUE)
    session$setInputs(`pyears-grouped` = 1)
    expect_length(state$datasets, 1)
  })
})

test_that("splits are added and removed, and long records are split by default", {
  shiny::testServer(g$gui_server, {
    pyears_ready(session)
    expect_match(output$`pyears-mode_ui`$html, 'value="split" checked', fixed = TRUE)
    session$setInputs(`pyears-add` = "sex")
    expect_match(output$`pyears-levels`$html, "sex", fixed = TRUE)
    session$setInputs(`pyears-remove` = "2")
    expect_null(output$`pyears-levels`)
    expect_match(output$`pyears-account`$html, "All 462 cases", fixed = TRUE)
  })
})

test_that("a dataset without the chosen columns starts the table again", {
  shiny::testServer(g$gui_server, {
    pyears_ready(session)
    state$datasets$other <- data.table::data.table(a = 1:3, b = c("x", "y", "z"))
    state$active <- "other"
    session$flushReact()
    expect_match(output$`pyears-problems`$html, "Choose the event column", fixed = TRUE)
    expect_null(output$`pyears-grid`)
  })
})

test_that("a session with a grouped table opens on it", {
  dir <- withr::local_tempdir()
  d <- g$read_dataset(g$example_file())
  data.table::fwrite(d, file.path(dir, "a.csv"))
  py <- g$finish_pyears(g$new_pyears("case", "entry_age", "exit_age", time_cuts = c(40, 60), splits = list(g$value_split("sex"))), d)
  sources <- list(a.csv = file.path(dir, "a.csv"), t = list(from = file.path(dir, "a.csv"), pyears = py, result = "grouped"))
  g$save_session(file.path(dir, "s.json"), list(g$new_spec("poisson")), sources, "t")
  shiny::testServer(g$gui_server, {
    session$setInputs(session_file = list(datapath = file.path(dir, "s.json")))
    expect_identical(state$active, "t")
    expect_equal(state$datasets$t, g$run_lines(g$pyears_lines(py, "grouped"), d, "grouped"))
  })
})

test_that("cut points can be changed after using the table, and earlier fits keep their data", {
  shiny::testServer(g$gui_server, {
    pyears_ready(session)
    first <- state$active
    session$setInputs(`pyears-cuts0` = "40, 60")
    session$elapse(600)
    session$setInputs(`pyears-grouped` = 1)
    made <- state$active
    session$setInputs(`model-template` = "linear_err", `model-dose` = "dose", `model-build` = 1, `model-fit` = 1)
    finish(session, state)
    before <- state$datasets[[made]]
    script <- g$fit_script(state$fits[[1]], state$datasets)
    expect_match(output$`pyears-splits`$html, "40, 60", fixed = TRUE)
    expect_match(output$`pyears-account`$html, "All 462 cases", fixed = TRUE)
    session$setInputs(`pyears-cuts0` = "40, 50, 60")
    session$elapse(600)
    session$setInputs(`pyears-grouped` = 2)
    expect_length(state$datasets, 3)
    expect_identical(state$sources[[state$active]]$from, state$sources[[first]])
    expect_identical(levels(state$datasets[[state$active]]$age_band), c("<40", "40-50", "50-60", "60+"))
    expect_identical(state$datasets[[made]], before)
    expect_identical(g$fit_script(state$fits[[1]], state$datasets), script)
    state$active <- made
    session$flushReact()
    expect_match(output$`pyears-splits`$html, ">40, 60<", fixed = TRUE)
  })
})

test_that("a large file waits for the button, and an outdated table can't be used", {
  g <- gui_env()
  assign("LIVE_ROWS", 10, g)
  shiny::testServer(g$gui_server, {
    pyears_ready(session)
    expect_null(output$`pyears-grid`)
    session$setInputs(`pyears-update` = 1)
    expect_match(output$`pyears-grid`$html, "Total", fixed = TRUE)
    session$setInputs(`pyears-add` = "sex")
    expect_match(output$`pyears-grid`$html, "is-old", fixed = TRUE)
    session$setInputs(`pyears-grouped` = 1)
    expect_length(state$datasets, 1)
    session$setInputs(`pyears-update` = 2, `pyears-grouped` = 2)
    expect_length(state$datasets, 2)
  })
})

test_that("a bad age cut doesn't block a table made from a person-years column", {
  shiny::testServer(g$gui_server, {
    pyears_ready(session)
    session$setInputs(`pyears-cuts0` = "60, 40")
    session$setInputs(`pyears-basis` = "pyr")
    session$elapse(600)
    session$setInputs(`pyears-pyr` = "person_years")
    session$elapse(600)
    expect_no_match(output$`pyears-grid`$html, "is-old", fixed = TRUE)
    session$setInputs(`pyears-grouped` = 1)
    expect_length(state$datasets, 2)
  })
})
