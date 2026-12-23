g <- gui_env()

test_that("CSV and RDS files give the same table", {
  d <- sim_cohort(50)
  csv <- withr::local_tempfile(fileext = ".csv")
  rds <- withr::local_tempfile(fileext = ".rds")
  data.table::fwrite(d, csv)
  saveRDS(as.data.frame(d), rds)
  expect_s3_class(g$read_dataset(rds), "data.table")
  expect_equal(as.data.frame(g$read_dataset(csv)), as.data.frame(g$read_dataset(rds)))
})

test_that("unreadable files give a short message", {
  rds <- withr::local_tempfile(fileext = ".rds")
  saveRDS(list(1, 2), rds)
  expect_error(g$read_dataset(rds), "does not contain a table")
  txt <- withr::local_tempfile(fileext = ".docx")
  file.create(txt)
  expect_error(g$read_dataset(txt), "CSV, RDS or SAS")
  expect_error(g$read_dataset(tempfile(fileext = ".csv")), "can't be found")
  bad <- withr::local_tempfile(fileext = ".rds")
  writeLines("not an rds file", bad)
  expect_error(g$read_dataset(bad), "could not be read")
})

test_that("SAS labels are removed", {
  skip_if_not_installed("haven")
  rds <- withr::local_tempfile(fileext = ".rds")
  d <- data.frame(sex = haven::labelled(c(1, 2), c(male = 1, female = 2)), job = haven::labelled(c("a", "b"), label = "Job"))
  saveRDS(d, rds)
  out <- g$read_dataset(rds)
  expect_identical(out$sex, c(1, 2))
  expect_identical(out$job, c("a", "b"))
})

test_that("a text event column stays text and is reported", {
  d <- sim_cohort(50)
  d$ev <- as.character(d$ev)
  rds <- withr::local_tempfile(fileext = ".rds")
  saveRDS(d, rds)
  out <- g$read_dataset(rds)
  expect_type(out$ev, "character")
  expect_true("not_numeric" %in% g$check_spec(cox_spec(g, "linear_err", "dose", "sex"), out)$code)
})

test_that("column summaries count missing values", {
  d <- data.table::data.table(a = c(1, NA, 3), b = c("x", "y", NA), c = as.Date("2020-01-01") + 0:2, e = NA_real_)
  out <- g$summarise_columns(d)
  expect_identical(out$name, c("a", "b", "c", "e"))
  expect_identical(out$missing, c(1L, 1L, 0L, 3L))
  expect_identical(out$min, c("1", "", "2020-01-01", ""))
  expect_identical(out$max, c("3", "", "2020-01-03", ""))
  expect_identical(out$unique, c(2L, 2L, 3L, 0L))
})

test_that("the file browser lists folders and supported files", {
  dir <- withr::local_tempdir()
  dir.create(file.path(dir, "sub"))
  file.create(file.path(dir, c("a.csv", "b.SAS7BDAT", "c.docx", ".hidden.csv")))
  out <- g$list_dir(dir)
  expect_identical(out$name, c("sub", "a.csv", "b.SAS7BDAT"))
  expect_identical(out$is_dir, c(TRUE, FALSE, FALSE))
  expect_identical(nrow(g$list_dir(file.path(dir, "sub"))), 0L)
})

test_that("the example cohort supports Cox and Poisson models", {
  d <- g$read_dataset(system.file("shiny", "example", "cohort.csv", package = "Colossus"))
  expect_named(d, c("id", "entry_age", "exit_age", "person_years", "case", "dose", "sex", "birth_cohort"))
  expect_identical(nrow(d), 5000L)
  expect_gt(sum(d$case), 200)
  expect_true(all(d$exit_age > d$entry_age))
})

test_that("a CSV that can't be read in full is refused, and other warnings are kept", {
  file <- withr::local_tempfile(fileext = ".csv")
  lines <- c("a,b", paste(1:1000, 1:1000, sep = ","))
  writeLines(c(lines[1:500], "1,2,3,4", lines[501:1001]), file)
  expect_error(g$read_dataset(file), "only be read in part")
  writeLines(c(lines, "Total"), file)
  out <- g$read_dataset(file)
  expect_identical(nrow(out), 1000L)
  expect_match(attr(out, "notes"), "footer")
})

test_that("blank text counts as missing and the caller's table is left alone", {
  skip_if_not_installed("haven")
  d <- data.table::data.table(grp = c("", "A"), f = factor(c("", "B")), sex = haven::labelled(c(1, 2), c(m = 1)))
  before <- data.table::copy(d)
  out <- g$as_dataset(d)
  expect_identical(out$grp, c(NA, "A"))
  expect_identical(levels(out$f), "B")
  expect_identical(is.na(out$f), c(TRUE, FALSE))
  expect_identical(d, before)
})
