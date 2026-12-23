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
      n <- d$case * (d$exit_age >= lo[i] & d$exit_age < hi[i])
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
