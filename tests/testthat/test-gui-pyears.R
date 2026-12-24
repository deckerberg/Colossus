g <- gui_env()

annual <- function(n = 400, seed = 3) {
  withr::with_seed(seed, {
    k <- sample(5:30, n, TRUE)
    d <- data.table::data.table(id = rep(seq_len(n), k), start = rep(sample(20:45, n, TRUE), k))
    d$entry_age <- d$start + ave(d$id, d$id, FUN = seq_along) - 1
    d$exit_age <- d$entry_age + 1
    d$sex <- d$id %% 2
    d$dose <- round(ave(rexp(nrow(d), 10) * (d$id %% 5 != 0), d$id, FUN = cumsum), 3)
    d$case <- rbinom(nrow(d), 1, pmin(0.9, 0.01 * exp(0.05 * (d$entry_age - 40)) * (1 + d$dose)))
    d$start <- NULL
    d
  })
}
settings <- function(mode = "whole", ages = c(30, 40, 50), dose = c(0.1, 0.5, 1), zero = FALSE, sex = TRUE) {
  g$new_pyears(
    event = "case", entry = "entry_age", exit = "exit_age", mode = mode, time_cuts = ages,
    splits = c(list(g$band_split("dose", dose, zero)), if (sex) list(g$value_split("sex")))
  )
}
# Independent calculation: every record against every age band
by_hand <- function(d, mode, ages, dose) {
  lo <- c(-Inf, ages)
  hi <- c(ages, Inf)
  parts <- lapply(seq_along(lo), function(i) {
    if (mode == "whole") {
      py <- (d$exit_age - d$entry_age) * (d$entry_age >= lo[i] & d$entry_age < hi[i])
      n <- d$case * (py > 0)
    } else {
      py <- pmax(0, pmin(d$exit_age, hi[i]) - pmax(d$entry_age, lo[i]))
      n <- d$case * (d$exit_age > lo[i] & d$exit_age <= hi[i])
    }
    data.frame(age = i, band = findInterval(d$dose, dose), sex = d$sex, py = py, n = n, dose = d$dose * py)
  })
  all <- do.call(rbind, parts)
  out <- aggregate(cbind(py, n, dose) ~ sex + band + age, all, sum)
  out <- out[out$py > 0, ]
  out$dose <- out$dose / out$py
  out
}

test_that("both modes match an independent calculation, also at cut points", {
  d <- annual()
  d$exit_age[seq(1, nrow(d), 7)] <- d$entry_age[seq(1, nrow(d), 7)] + 0.4
  for (mode in c("whole", "split")) {
    out <- g$person_years(settings(mode), d)$cells
    out <- out[order(age_band, dose_band, sex)]
    hand <- by_hand(d, mode, c(30, 40, 50), c(0.1, 0.5, 1))
    expect_equal(out$person_years, hand$py, info = mode)
    expect_equal(out$cases, hand$n, info = mode)
    expect_equal(out$dose, hand$dose, info = mode)
  }
})

test_that("band names say what is in them, and nothing falls outside", {
  d <- annual()
  out <- g$person_years(settings(), d)$cells
  expect_identical(levels(out$age_band), c("<30", "30-40", "40-50", "50+"))
  expect_identical(levels(droplevels(out$dose_band)), c("<0.1", "0.1-0.5", "0.5-1", "1+"))
  zero <- g$person_years(settings(zero = TRUE), d)$cells
  expect_true(all(zero$dose[zero$dose_band == "0"] == 0))
  expect_identical(levels(droplevels(zero$dose_band))[1:2], c("0", ">0-0.1"))
  expect_identical(sum(zero$person_years[zero$dose_band == "0"]), sum(d$dose == 0) + 0)
})

test_that("the table and what is left out always add up to the file", {
  d <- annual()
  d$dose[1:40] <- NA
  d$case[50:55] <- NA
  d$sex[30:60] <- NA
  d$exit_age[100:110] <- d$entry_age[100:110]
  d$case[c(5, 105)] <- 1
  for (mode in c("whole", "split")) {
    out <- g$person_years(settings(mode), d)
    expect_equal(sum(out$cells$cases) + out$left_out$cases, sum(d$case, na.rm = TRUE))
    expect_equal(sum(out$cells$person_years) + out$left_out$person_years, sum(d$exit_age - d$entry_age))
    expect_identical(out$left_out$rows, 71L)
    expect_match(paste(out$left_out$why, collapse = " "), "dose", fixed = TRUE)
  }
})

test_that("a person-years column, counts and awkward names work", {
  d <- annual()
  d$py <- d$exit_age - d$entry_age
  d$n <- d$case * 3
  data.table::setnames(d, "dose", "Cum Dose (Gy)")
  d$job <- c("miner, coal", "", "`odd\"")[1 + d$id %% 3]
  py <- g$new_pyears(event = "n", pyr = "py", splits = list(g$band_split("Cum Dose (Gy)", 0.5), g$value_split("job")))
  out <- g$person_years(py, g$as_dataset(d))
  expect_equal(sum(out$cells$cases) + out$left_out$cases, sum(d$n))
  expect_true("Cum Dose (Gy)" %in% names(out$cells))
  expect_setequal(as.character(out$cells$job), c("miner, coal", "`odd\""))
})

test_that("split columns can share names the table uses", {
  d <- annual()
  data.table::setnames(d, c("dose", "sex", "case"), c("cases", "df", "ev"))
  d$person_years <- d$cases * 2
  py <- g$new_pyears(
    event = "ev", entry = "entry_age", exit = "exit_age",
    splits = list(g$band_split("cases", 0.5), g$value_split("df"), g$band_split("person_years", 0.7))
  )
  for (mode in c("whole", "split")) {
    py$mode <- mode
    py$time <- list(cuts = 40)
    out <- g$person_years(py, d)
    expect_identical(anyDuplicated(names(out$cells)), 0L)
    expect_equal(sum(out$cells$cases), sum(d$ev))
    expect_equal(sum(out$cells$person_years), nrow(d))
  }
})

test_that("banded records keep every row and column", {
  d <- annual()
  d$dose[1:5] <- NA
  out <- g$banded_data(settings(), d)
  expect_identical(nrow(out), nrow(d))
  expect_true(all(names(d) %in% names(out)))
  expect_identical(as.data.frame(out)[names(d)], as.data.frame(d))
  expect_identical(sum(is.na(out$dose_band)), 5L)
  expect_equal(out$person_years, d$exit_age - d$entry_age)
  expect_identical(names(d), names(annual()))
})

test_that("cut points are read from text", {
  expect_identical(g$parse_cuts("40, 50 60;70"), c(40, 50, 60, 70))
  expect_identical(g$parse_cuts(" 0.1  "), 0.1)
  for (bad in c("", "50, 40", "a, 3", "1, 1")) expect_null(g$parse_cuts(bad), info = bad)
})

test_that("suggested cut points fit the data", {
  d <- annual(2000)
  ages <- g$suggest_time(d$entry_age, d$exit_age)
  expect_true(all(ages %% 5 == 0) && all(diff(ages) == 5))
  expect_true(min(ages) > min(d$entry_age) && max(ages) < max(d$exit_age))
  expect_lte(length(g$suggest_time(c(0, 0), c(4, 9))), 14)
  s <- g$suggest_split("dose", d, "case")
  expect_true(s$zero)
  counts <- tapply(d$case, cut(d$dose, c(-Inf, 1e-9, s$cuts, Inf), right = FALSE), sum)[-1]
  expect_lt(max(counts) / min(counts), 2.5)
  expect_true(g$suggest_split("sex", d, "case")$values)
  d$zero <- 0
  d$few <- replace(d$dose, TRUE, seq_len(nrow(d)))
  d$none <- 0L
  expect_true(g$suggest_split("zero", d, "case")$values)
  expect_gt(length(g$suggest_split("few", d, "none")$cuts), 0)
})

test_that("records are kept whole when annual and split when long", {
  d <- annual()
  expect_identical(g$default_mode(settings(), d), "whole")
  long <- data.table::data.table(entry_age = 20, exit_age = 20 + 1:40, case = 1, dose = 1, sex = 0)
  expect_identical(g$default_mode(settings(), long), "split")
  code <- function(py, data) g$check_pyears(py, data)$code
  expect_true("long_whole" %in% code(settings(), long))
  expect_false("long_whole" %in% code(settings("split"), long))
  expect_true("full_year_split" %in% code(settings("split"), d))
  expect_false("full_year_split" %in% code(settings("split"), long))
  d$exit_age[d$case == 1] <- d$exit_age[d$case == 1] - 0.5
  expect_identical(nrow(g$check_pyears(settings("split"), d)), 0L)
})

test_that("settings that can't work are explained", {
  d <- annual()
  code <- function(py, data = d) g$check_pyears(py, data)$code
  expect_identical(nrow(g$check_pyears(settings(), d)), 0L)
  expect_identical(code(g$new_pyears()), "no_outcome")
  expect_identical(code(g$new_pyears("case", "entry_age", "exit_age")), "no_splits")
  expect_true("no_file_column" %in% code(settings(), d[, !"dose"]))
  expect_true("not_numeric" %in% code(settings(), data.table::copy(d)[, case := as.character(case)]))
  expect_true("event_negative" %in% code(settings(), data.table::copy(d)[, case := -1]))
  expect_true("no_cuts" %in% code(settings(dose = NULL)))
  expect_true("too_many_levels" %in% code(g$new_pyears("case", "entry_age", "exit_age", splits = list(g$value_split("id")))))
  expect_true("no_rows" %in% code(settings(), data.table::copy(d)[, dose := NA_real_]))
})

test_that("cells come sorted, with the mean age of the time in them", {
  d <- annual()
  for (mode in c("whole", "split")) {
    out <- g$person_years(settings(mode), d)$cells
    expect_identical(out, out[order(age_band, dose_band, sex)])
    total <- if (mode == "whole") (d$entry_age + d$exit_age) / 2 * (d$exit_age - d$entry_age) else (d$exit_age^2 - d$entry_age^2) / 2
    expect_equal(sum(out$age * out$person_years), sum(total), info = mode)
  }
  young <- g$person_years(settings("split"), d)$cells[age_band == "30-40"]
  expect_true(all(young$age > 30 & young$age < 40))
})

test_that("time bands work alone or with plain groups", {
  d <- annual()
  for (mode in c("whole", "split")) {
    out <- g$person_years(g$new_pyears("case", "entry_age", "exit_age", mode = mode, time_cuts = c(30, 40)), d)$cells
    expect_identical(nrow(out), 3L)
    out <- g$person_years(g$new_pyears("case", "entry_age", "exit_age", mode = mode, time_cuts = c(30, 40), splits = list(g$value_split("sex"))), d)$cells
    expect_identical(nrow(out), 6L)
    expect_equal(sum(out$cases), sum(d$case))
  }
})

test_that("an existing person-years column is reused only when it is right", {
  d <- annual()
  d$person_years <- d$exit_age - d$entry_age
  expect_false("person_years_1" %in% names(g$banded_data(settings(), d)))
  d$person_years <- 2
  expect_true("person_years_1" %in% names(g$banded_data(settings(), d)))
})

grouped_source <- function(file, py, data, result = "grouped") list(from = file, pyears = g$finish_pyears(py, data), result = result)

test_that("scripts rebuild the grouped table and banded records from the file", {
  skip_on_cran()
  d <- annual(3000)
  data.table::setnames(d, "dose", "Cum Dose (Gy)")
  d$job <- c("miner, coal", "", "`odd\"")[1 + d$id %% 3]
  file <- withr::local_tempfile(fileext = ".csv")
  data.table::fwrite(d, file)
  d <- g$read_dataset(file)
  for (result in c("grouped", "bands")) for (mode in c("whole", "split")) {
    if (result == "bands" && mode == "split") next
    py <- g$new_pyears("case", "entry_age", "exit_age", mode = mode, time_cuts = c(30, 40, 50), splits = list(
      g$suggest_split("Cum Dose (Gy)", d, "case"), g$value_split("sex"), g$value_split("job")
    ))
    made <- g$run_pyears(py, d, result)
    spec <- g$new_spec("poisson")
    names <- g$pyears_names(g$finish_pyears(py, d), result)
    spec$cols$pyr <- names$pyr
    spec$cols$event <- names$event
    spec$cols$strata <- names$time
    spec$missing <- "drop"
    spec$rows <- list(g$new_row(0, "loglinear", "sex"), g$new_row(1, "linear", "Cum Dose (Gy)"))
    expect_identical(sum(g$check_spec(spec, made)$level == "block"), 0L)
    fit <- run_job(g$start_fit(spec, made))
    expect_null(fit$error)
    script <- withr::local_tempfile(fileext = ".R")
    writeLines(c(g$build_script(spec, made, grouped_source(file, py, d, result)), 'cat("ESTIMATES", format(fit$beta_0, digits = 10), "\n")'), script)
    out <- callr::rscript(script, show = FALSE, libpath = .libPaths())$stdout
    line <- grep("^ESTIMATES", strsplit(out, "\n")[[1]], value = TRUE)
    expect_equal(as.numeric(strsplit(line, " +")[[1]][-1]), fit$result$beta_0, tolerance = 1e-6, info = paste(result, mode))
  }
})

test_that("a grouped fit is close to the ungrouped one", {
  skip_on_cran()
  d <- annual(6000)
  py <- settings(ages = seq(25, 70, 5), dose = c(0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1, 1.5, 2))
  slope <- function(data, names) {
    spec <- g$new_spec("poisson")
    spec$cols <- list(entry = NULL, exit = NULL, event = names$event, pyr = names$pyr, strata = names$time)
    spec$rows <- list(g$new_row(0, "loglinear", "sex"), g$new_row(1, "linear", "dose"))
    fit <- run_job(g$start_fit(spec, data))
    c(fit$result$beta_0[2], fit$result$Standard_Error[2])
  }
  done <- g$finish_pyears(py, d)
  a <- slope(g$banded_data(py, d), g$pyears_names(done, "bands"))
  b <- slope(g$grouped_data(py, d), g$pyears_names(done, "grouped"))
  expect_lt(abs(a[1] - b[1]), 0.15 * a[2])
})

test_that("sessions keep the table settings and refuse altered ones", {
  d <- annual()
  file <- withr::local_tempfile(fileext = ".json")
  source <- grouped_source("/data/a.csv", settings("split", zero = TRUE), d)
  spec <- pois_spec(g, "linear_err", "dose")
  g$save_session(file, list(spec), list(a.csv = "/data/a.csv", grouped = source))
  back <- g$load_session(file)$sources
  expect_identical(back$a.csv, "/data/a.csv")
  expect_identical(g$script_load(back$grouped), g$script_load(source))
  for (bad in list(
    function(x) modifyList(x, list(result = "quit()")),
    function(x) modifyList(x, list(pyears = list(mode = "quit()"))),
    function(x) {
      x$pyears$splits[[1]]$cuts <- list("quit()")
      x
    }
  )) {
    g$save_session(file, list(spec), list(grouped = bad(source)))
    expect_error(g$load_session(file), "not a Colossus session")
  }
})

test_that("a dataset can be rebuilt from its source", {
  d <- annual()
  file <- withr::local_tempfile(fileext = ".csv")
  data.table::fwrite(d, file)
  d <- g$read_dataset(file)
  source <- grouped_source(file, settings(), d)
  expect_equal(g$open_source(source), g$grouped_data(settings(), d))
  twice <- list(from = source, pyears = g$finish_pyears(g$new_pyears("cases", pyr = "person_years", splits = list(g$value_split("sex"))), g$open_source(source)), result = "grouped")
  expect_identical(nrow(g$open_source(twice)), 2L)
})

test_that("saved settings still count everything when the file has grown", {
  d <- annual()
  for (mode in c("whole", "split")) {
    lines <- g$pyears_lines(g$finish_pyears(settings(mode, zero = TRUE), d), "grouped")
    more <- rbind(d, data.table::data.table(id = 0, entry_age = -3, exit_age = 130, sex = 1, dose = 1e-5, case = 1))
    env <- new.env(parent = globalenv())
    env$data.table <- data.table::data.table
    env$Event_Time_Gen <- Colossus::Event_Time_Gen
    env$df <- more
    eval(parse(text = lines), env)
    expect_equal(sum(env$df$person_years), sum(more$exit_age - more$entry_age))
    expect_equal(sum(env$df$cases), sum(more$case))
    expect_true(all(env$df$dose[env$df$dose_band == "0"] == 0))
  }
})

test_that("settings survive a session unchanged", {
  d <- annual()
  file <- withr::local_tempfile(fileext = ".json")
  sources <- list(a.csv = "/data/a.csv", grouped = grouped_source("/data/a.csv", settings(zero = TRUE), d))
  g$save_session(file, list(pois_spec(g, "linear_err", "dose")), sources)
  expect_equal(g$load_session(file)$sources, sources)
  expect_true(identical(g$load_session(file)$sources$grouped, sources$grouped))
})

test_that("hovering a cell shows its rate and mean dose", {
  d <- annual()
  py <- settings()
  out <- g$person_years(py, d)
  html <- as.character(g$pyears_grid(out$cells, g$grid_layout(out$names, py), out$cells, "cases", stats::setNames(out$names$mean, "dose")))
  cell <- d$entry_age >= 40 & d$entry_age < 50 & d$dose >= 1
  expect_match(html, paste0("40-50, 1\\+: ", sum(d$case[cell]), " cases?, [0-9,]+ person-years, [0-9.]+ per [0-9,]+ person-years, mean dose ", signif(mean(d$dose[cell]), 3)))
})

test_that("a case at a cut point stays with the time that led to it", {
  one <- data.table::data.table(entry_age = c(35, 20), exit_age = c(40, 60), case = c(1, 0), dose = c(2, 0), sex = 0)
  py <- g$new_pyears("case", "entry_age", "exit_age", mode = "split", time_cuts = c(40, 50), splits = list(g$band_split("dose", 1)))
  out <- g$person_years(py, one)
  expect_equal(out$left_out$cases, 0)
  expect_identical(as.character(out$cells$age_band[out$cells$cases == 1]), "<40")
  expect_equal(out$cells$person_years[out$cells$cases == 1], 5)
  d <- annual()
  whole <- g$person_years(settings("whole"), d)$cells
  expect_equal(g$person_years(settings("split"), d)$cells, whole, tolerance = 1e-7)
  d$entry_age <- as.integer(d$entry_age)
  d$exit_age <- as.integer(d$exit_age)
  expect_silent(out <- g$person_years(settings("split"), d)$cells)
  expect_equal(out, whole, tolerance = 1e-7)
})

test_that("infinite values are refused", {
  d <- annual()
  for (x in c("dose", "exit_age", "case")) {
    bad <- data.table::copy(d)
    bad[[x]] <- replace(as.numeric(bad[[x]]), 1, Inf)
    expect_true("infinite" %in% g$check_pyears(settings(), bad)$code, info = x)
  }
})

test_that("split columns can have any name the calculation uses itself", {
  d <- annual()
  d$grp <- 1 + d$id %% 2
  py <- function(col, mode) g$new_pyears("case", "entry_age", "exit_age", mode = mode, time_cuts = c(30, 40), splits = list(g$value_split(col), g$band_split("dose", 0.5)))
  for (mode in c("whole", "split")) {
    right <- as.list(g$person_years(py("grp", mode), d)$cells)
    for (name in c("event", "start", "stop", "years", "x1", "x2", "group1", "band", "cell", "cells", "from", "ends", "when", "PYR", ".N", ".SD", "data.table", "keep")) {
      other <- data.table::copy(d)
      data.table::setnames(other, "grp", name)
      out <- g$person_years(py(name, mode), other)
      expect_equal(unname(as.list(out$cells)), unname(right), info = paste(name, mode))
      expect_equal(out$left_out$cases, 0)
    }
  }
})

test_that("time cuts work on a calendar scale", {
  d <- annual()
  d$entry_age <- d$entry_age + 1900
  d$exit_age <- d$exit_age + 1900
  cuts <- g$suggest_time(1900, 2000)
  expect_type(cuts, "double")
  out <- g$person_years(g$new_pyears("case", "entry_age", "exit_age", mode = "split", time_cuts = c(1930L, 1940L)), d)
  expect_equal(sum(out$cells$cases), sum(d$case))
  expect_type(g$band_split("sex", 1L)$cuts, "double")
})

test_that("banded records leave out rows without time at risk", {
  d <- annual()
  d$exit_age[1:3] <- d$entry_age[1:3]
  d$exit_age[4] <- NA
  names(d)[names(d) == "sex"] <- "df"
  out <- g$banded_data(settings(sex = FALSE), d)
  expect_identical(nrow(out), nrow(d) - 3L)
  expect_true(all(out$person_years > 0 | is.na(out$person_years)))
})

test_that("values above 1 in the event column are pointed out", {
  d <- annual()
  d$status <- d$id %% 4
  py <- g$new_pyears("status", "entry_age", "exit_age", time_cuts = 40)
  found <- g$check_pyears(py, d)
  expect_identical(found$level[found$code == "event_counts"], "warn")
  expect_null(g$guess_pyears(g$new_spec("cox"), d[, !"case"])$event)
  d$status <- d$case
  expect_identical(g$guess_pyears(g$new_spec("cox"), d[, !"case"])$event, "status")
})
