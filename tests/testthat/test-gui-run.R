skip_on_cran()
g <- gui_env()
big <- sim_cohort(20000)

run <- function(spec, data) {
  job <- g$start_fit(spec, data)
  wait(job)
  g$job_result(job)
}
wait <- function(job, limit = 120) {
  end <- Sys.time() + limit
  while (g$job_status(job) == "running" && Sys.time() < end) Sys.sleep(0.05)
  g$job_status(job)
}
hand <- function(risk, start, data = big, ll = cox_ll) {
  optim(start, function(b) -ll(data, risk(b)), method = "BFGS", control = list(reltol = 1e-14, maxit = 500))
}
expect_fit <- function(fit, best) {
  free <- !fit$params$fixed
  expect_true(fit$result$Converged)
  expect_equal(fit$result$beta_0[free], best$par, tolerance = 1e-3)
  expect_equal(fit$result$LogLik, -best$value, tolerance = 1e-7)
}
baseline <- function(b) exp(b * big$sex)

pois_with_missing <- function(d) {
  spec <- pois_spec(g, "linear_err", "Cum Dose (Gy)", "sex")
  spec$missing <- "zero"
  spec
}

test_that("Cox starting models match hand-coded likelihoods", {
  expect_fit(run(cox_spec(g, "loglinear", "dose", "sex"), big), hand(function(b) exp(b[1] * big$sex + b[2] * big$dose), c(0, 0)))
  expect_fit(run(cox_spec(g, "linear_err", "dose", "sex"), big), hand(function(b) baseline(b[1]) * (1 + b[2] * big$dose), c(0, 0.1)))
  expect_fit(run(cox_spec(g, "lq_err", "dose", "sex"), big), hand(function(b) baseline(b[1]) * (1 + b[2] * big$dose + b[3] * big$dose^2), c(0, 0.1, 0.1)))
  expect_fit(run(cox_spec(g, "err_modifier", "dose", "sex", "m"), big), hand(function(b) baseline(b[1]) * (1 + b[3] * big$dose * exp(b[2] * big$m)), c(0, 0, 0.3)))
  expect_fit(run(cox_spec(g, "categorical", "cat", "sex"), big), hand(function(b) exp(b[1] * big$sex + b[2] * (big$cat == 2) + b[3] * (big$cat == 3)), c(0, 0, 0)))
  expect_fit(run(cox_spec(g, "linear_err", "dose"), big), hand(function(b) 1 + b[1] * big$dose, 0.1))
})

test_that("Poisson starting models match hand-coded likelihoods", {
  expect_fit(run(pois_spec(g, "loglinear", "dose", "sex"), big), hand(function(b) exp(b[1] + b[2] * big$sex + b[3] * big$dose), c(-4, 0, 0), ll = pois_ll))
  expect_fit(run(pois_spec(g, "linear_err", "dose", "sex"), big), hand(function(b) exp(b[1] + b[2] * big$sex) * (1 + b[3] * big$dose), c(-4, 0, 0.1), ll = pois_ll))
})

test_that("one and two strata columns match a hand-coded stratified likelihood", {
  for (strata in list("cat", c("cat", "sex"))) {
    spec <- cox_spec(g)
    spec$cols$strata <- strata
    spec <- g$apply_template(spec, "loglinear", "m")
    parts <- split(big, as.list(as.data.frame(big)[strata]))
    best <- optim(0, function(b) -sum(vapply(parts, function(x) cox_ll(x, exp(b * x$m)), 1)), method = "BFGS", control = list(reltol = 1e-14))
    expect_fit(run(spec, big), best)
  }
})

test_that("a constraint is applied", {
  spec <- cox_spec(g, "loglinear", "dose", "sex")
  keys <- g$param_table(spec, big)$key
  spec$constraints <- list(list(coef = stats::setNames(c(1, -1), keys), value = 0))
  fit <- run(spec, big)
  best <- hand(function(b) exp(b * (big$sex + big$dose)), 0)
  expect_equal(fit$result$beta_0, rep(best$par, 2), tolerance = 1e-3)
})

test_that("likelihood bounds sit at the right height", {
  fit <- run(cox_spec(g, "linear_err", "dose", "sex"), big)
  job <- g$start_bound(fit, big, 2)
  expect_identical(wait(job), "done")
  lim <- g$job_result(job)[["2"]]
  expect_identical(lim$converged, c(TRUE, TRUE))
  for (b in lim$limits) {
    at <- -optimize(function(s) -cox_ll(big, exp(s * big$sex) * (1 + b * big$dose)), c(-2, 2))$objective
    expect_lt(abs(at - (fit$result$LogLik - qchisq(0.95, 1) / 2)), 0.01)
  }
})

script_check <- function(spec, data, type = ".rds") {
  file <- withr::local_tempfile(fileext = type)
  if (type == ".rds") saveRDS(as.data.frame(data), file) else data.table::fwrite(data, file)
  data <- g$read_dataset(file)
  fit <- run(spec, data)
  script <- withr::local_tempfile(fileext = ".R")
  writeLines(c(g$build_script(spec, data, file, bounds = nrow(fit$params)), 'cat("ESTIMATES", format(fit$beta_0, digits = 10), "\n")'), script)
  out <- callr::rscript(script, show = FALSE, libpath = .libPaths())$stdout
  line <- grep("^ESTIMATES", strsplit(out, "\n")[[1]], value = TRUE)
  expect_equal(as.numeric(strsplit(line, " +")[[1]][-1]), fit$result$beta_0, tolerance = 1e-6)
  fit
}

test_that("the exported script reproduces the fit in a clean session", {
  check <- script_check
  d <- data.table::copy(big)
  d$dose[seq(1, 20000, 10)] <- NA
  spec <- cox_spec(g, "linear_err", "dose", "sex")
  spec$missing <- "drop"
  fit <- check(spec, d)
  expect_identical(c(fit$rows_used, fit$rows_dropped), c(18000L, 2000L))
  names(d)[names(d) == "dose"] <- "Cum Dose (Gy)"
  check(pois_with_missing(d), d)
})

test_that("dropping rows equals fitting complete rows", {
  d <- data.table::copy(big)
  d$dose[seq_len(6000)] <- NA
  spec <- cox_spec(g, "linear_err", "dose", "sex")
  spec$missing <- "drop"
  expect_equal(run(spec, d)$result$beta_0, run(spec, big[6001:20000])$result$beta_0, tolerance = 1e-6)
})

test_that("a cancelled fit stops and the next one works", {
  spec <- cox_spec(g, "linear_err", "dose", "sex")
  job <- g$start_fit(spec, big)
  g$cancel_job(job)
  expect_identical(g$job_status(job), "cancelled")
  expect_false(job$process$is_alive())
  expect_true(run(spec, big)$result$Converged)
})

test_that("a bad start value fails with advice", {
  spec <- cox_spec(g, "linear_err", "dose", "sex")
  spec$rows[[2]]$start <- -50
  job <- g$start_fit(spec, big)
  expect_identical(wait(job), "failed")
  expect_match(g$job_result(job)$error, "starting value")
  expect_match(g$job_result(job)$detail, "NEGATIVE_RISK")
})

test_that("only needed columns are used", {
  expect_setequal(g$needed_columns(cox_spec(g, "linear_err", "dose", "sex")), c("t0", "t1", "ev", "sex", "dose"))
})

test_that("fits use one core, because Colossus 1.6.4 is unreliable with more", {
  spec <- cox_spec(g, "linear_err", "dose", "sex")
  spec$control$ncores <- 4
  expect_true(any(grepl("ncores = 1[,)]", g$script_fit(spec, big))))
})

test_that("starting models converge when dose is in mGy", {
  d <- data.table::copy(big)
  d$dose <- d$dose * 1000
  fit <- run(cox_spec(g, "lq_err", "dose", "sex"), d)
  expect_equal(fit$result$LogLik, run(cox_spec(g, "lq_err", "dose", "sex"), big)$result$LogLik, tolerance = 1e-6)
})

test_that("stratified Poisson matches stratum-specific intercepts", {
  spec <- pois_spec(g)
  spec$cols$strata <- "cat"
  spec <- g$apply_template(spec, "loglinear", "m", "sex")
  best <- glm(ev ~ sex + m + factor(cat) + offset(log(t1)), family = poisson, data = big)
  expect_equal(run(spec, big)$result$beta_0, unname(coef(best)[c("sex", "m")]), tolerance = 1e-3)
})

test_that("the example data is found by package, not by this computer's path", {
  path <- system.file("shiny", "example", "cohort.csv", package = "Colossus")
  expect_identical(g$script_load(path), 'df <- fread(system.file("shiny", "example", "cohort.csv", package = "Colossus"), integer64 = "double")')
})

test_that("untouched slopes are tried at three scales, typed and fixed values are not", {
  lines <- function(spec) g$script_fit(spec, big)
  spec <- cox_spec(g, "linear_err", "dose", "sex")
  expect_true(any(grepl("^a_n <- list\\(c\\(0, .*c\\(0, .*c\\(0, ", lines(spec))))
  expect_true(any(grepl("maxiters = c(10, 10, 10, 100)", lines(spec), fixed = TRUE)))
  spec$rows[[2]]$start <- 0.3
  expect_true("a_n <- c(0, 0.3)" %in% lines(spec))
  spec$rows[[2]]["start"] <- list(NULL)
  spec$rows[[2]]$fixed <- TRUE
  expect_true(any(grepl("^a_n <- c\\(", lines(spec))))
  expect_true(any(grepl("^a_n <- c\\(", lines(cox_spec(g, "loglinear", "dose", "sex")))))
})

test_that("the linear-quadratic model fits the example data", {
  d <- data.table::fread(system.file("shiny", "example", "cohort.csv", package = "Colossus"))
  d[, `:=`(t1 = person_years, ev = case)]
  best <- hand(function(b) exp(b[1] + b[2] * d$sex) * (1 + b[3] * d$dose + b[4] * d$dose^2), c(-6, 0, 0.4, 0.1), d, pois_ll)
  expect_fit(run(pois_spec(g, "lq_err", "dose", "sex"), d), best)
})

test_that("the script uses the same columns, blanks and large numbers as the screen", {
  d <- data.table::copy(big)
  data.table::setnames(d, "dose", "Cum Dose (Gy)")
  d <- cbind(data.table::data.table(Cum_Dose_Gy = rev(big$dose), df = 1), d)
  script_check(cox_spec(g, "linear_err", "Cum Dose (Gy)", "sex"), d)

  d <- data.table::copy(big)
  d$grp <- c("", "A", "B", "C")[1 + d$id %% 4]
  spec <- g$choose_missing(cox_spec(g, "linear_err", "dose"), d, "drop")
  spec$rows <- list(g$new_row(0, "loglinear", "grp", categorical = TRUE), g$new_row(1, "linear", "dose"))
  for (type in c(".rds", ".csv")) {
    spec$missing <- "drop"
    fit <- script_check(spec, d, type)
    expect_identical(fit$params$label, c("grp = B", "grp = C", "dose"))
    expect_identical(fit$rows_dropped, 5000L)
  }

  d <- data.table::copy(big)
  d$big_id <- 3e9 + round(d$m * 1e9)
  spec <- cox_spec(g, "loglinear", "big_id")
  spec$rows <- list(g$new_row(0, "loglinear", "sex"), g$new_row(1, "linear", "big_id", start = 1e-11, fixed = TRUE))
  script_check(spec, d, ".csv")
})

test_that("a geometric mixture fits the equation shown", {
  spec <- cox_spec(g)
  spec$rows <- list(g$new_row(0, "loglinear", "sex"), g$new_row(1, "linear", "dose"), g$new_row(2, "loglinear", "m"))
  spec$combine <- "GMIX"
  for (types in list(c("e", "r"), c("r", "e"), c("r", "r"))) {
    spec$gmix <- list(theta = 0.3, types = types)
    spec$rows[[2]]$start <- if (types[1] == "e") 0.5 else 1
    fit <- run(spec, big)
    b <- fit$result$beta_0
    part <- list(b[2] * big$dose, exp(b[3] * big$m))
    full <- Map(function(x, type) if (type == "e") 1 + x else x, part, types)
    less <- Map(function(x, type) if (type == "e") x else x - 1, part, types)
    risk <- exp(b[1] * big$sex) * Reduce(`*`, full)^0.3 * (1 + Reduce(`+`, less))^0.7
    expect_equal(fit$result$LogLik, cox_ll(big, risk), tolerance = 1e-7, info = paste(types, collapse = " "))
  }
})

test_that("constraints work with untouched slopes", {
  spec <- cox_spec(g, "err_modifier", "dose", c("sex", "cat"), "m")
  keys <- g$param_table(spec, big)$key
  spec$constraints <- list(list(coef = stats::setNames(c(1, -1), keys[1:2]), value = 0))
  fit <- run(spec, big)
  expect_null(fit$error)
  expect_equal(fit$result$beta_0[1], fit$result$beta_0[2], tolerance = 1e-6)
})

test_that("the order rows were added in does not change the fit", {
  spec <- cox_spec(g)
  spec$rows <- list(g$new_row(0, "loglinear", "sex"), g$new_row(1, "quadratic_dose", "dose"), g$new_row(1, "loglinear", "m"))
  best <- hand(function(b) baseline(b[1]) * (1 + b[3] * big$dose^2 * exp(b[2] * big$m)), c(0, 0, 0.3))
  expect_fit(run(g$arrange_rows(spec), big), best)
})
