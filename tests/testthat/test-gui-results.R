g <- gui_env()
d <- sim_cohort(3000)

run <- function(spec, data = d) {
  job <- g$start_fit(spec, data)
  while (g$job_status(job) == "running") Sys.sleep(0.05)
  g$job_result(job)
}

test_that("estimates carry Wald intervals and blanks for fixed parameters", {
  spec <- cox_spec(g, "linear_err", "dose", c("sex", "m"))
  spec$rows[[2]]$fixed <- TRUE
  fit <- run(spec)
  out <- g$estimate_table(fit)
  expect_identical(out$parameter, c("sex", "m", "dose"))
  expect_equal(out$wald_high[1], out$estimate[1] + qnorm(0.975) * out$se[1])
  expect_equal(out$wald_low[3], out$estimate[3] - qnorm(0.975) * out$se[3])
  expect_equal(out$p[1], 2 * pnorm(-abs(out$estimate[1] / out$se[1])))
  expect_true(all(is.na(unlist(out[2, c("se", "wald_low", "wald_high", "p")]))))
  expect_identical(out$fixed, c(FALSE, TRUE, FALSE))
})

test_that("an unconverged bound is never shown as a number", {
  fit <- run(cox_spec(g, "linear_err", "dose", "sex"))
  expect_true(all(is.na(g$estimate_table(fit)$lik_low)))
  fit$bounds <- list(`2` = list(limits = c(0.1, 2.5), converged = c(FALSE, TRUE)))
  out <- g$estimate_table(fit)
  expect_identical(out$lik_low[2], NA_real_)
  expect_identical(out$lik_high[2], 2.5)
  expect_identical(out$lik_note, c("", "lower did not converge"))
})

test_that("the summary reports fit, rows and events", {
  fit <- run(pois_spec(g, "linear_err", "dose", "sex"))
  out <- g$fit_summary(fit)
  expect_true(out$converged)
  expect_equal(out$m2ll, -2 * fit$result$LogLik)
  expect_equal(out$deviance, fit$result$Deviance)
  expect_equal(out$events, sum(d$ev))
  expect_identical(out$rows_used, 3000L)
  expect_null(g$fit_summary(run(cox_spec(g, "loglinear", "dose")))$deviance)
})

test_that("nested fits compare as in Colossus, and unlike fits are refused", {
  small <- run(cox_spec(g, "linear_err", "dose", "sex"))
  large <- run(cox_spec(g, "lq_err", "dose", "sex"))
  out <- g$compare_fits(large, small)
  ref <- Colossus::Likelihood_Ratio_Test(large$result, small$result)
  expect_equal(out$difference, ref$Difference)
  expect_equal(out$p, ref$`p value`)
  expect_identical(out$df, 1L)
  expect_match(g$compare_fits(small, large), "more free parameters")
  expect_match(g$compare_fits(large, run(cox_spec(g, "linear_err", "dose", "sex"), d[1:2000])), "same rows")
  expect_match(g$compare_fits(run(pois_spec(g, "lq_err", "dose", "sex")), small), "same rows")
  small$result[c("Converged", "First_Der")] <- list(FALSE, small$result$First_Der + 1)
  expect_match(g$compare_fits(large, small), "converge")
})

test_that("a session restores models exactly and holds no data", {
  d2 <- data.table::copy(d)
  d2$dose[1] <- 987654.321
  spec <- cox_spec(g, "err_modifier", "dose", "sex", "m")
  spec$cols$strata <- c("cat")
  spec$control <- list(maxiter = 50, ties = "efron")
  spec$rows[[3]]$start <- 0.123456789012
  spec$rows[[1]]$fixed <- TRUE
  spec$rows[[4]] <- g$new_row(1, "linear_dose", "dose", start = c(0.1, 2), fixed = c(FALSE, TRUE))
  spec$rows[[5]] <- g$new_row(0, "loglinear", "cat", categorical = TRUE, ref = "2")
  spec$constraints <- list(list(coef = stats::setNames(c(1, -1), g$param_table(spec, d2)$key[1:2]), value = 0.5))
  file <- withr::local_tempfile(fileext = ".json")
  g$save_session(file, list(spec, pois_spec(g, "lq_err", "dose")), c(main = "/data/cohort.csv"))
  back <- g$load_session(file)
  expect_equal(back$specs[[1]], spec)
  expect_identical(back$sources, list(main = "/data/cohort.csv"))
  expect_false(any(grepl("987654", readLines(file))))
})

test_that("a tampered or unrelated session file is refused", {
  file <- withr::local_tempfile(fileext = ".json")
  writeLines('{"a": 1}', file)
  expect_error(g$load_session(file), "not a Colossus session")
  spec <- cox_spec(g, "linear_err", "dose", "sex")
  spec$combine <- "system('ls'); ME"
  g$save_session(file, list(spec), character())
  expect_error(g$load_session(file), "not a Colossus session")
  spec$combine <- "ME"
  spec$rows[[1]]$subterm <- "quit"
  g$save_session(file, list(spec), character())
  expect_error(g$load_session(file), "not a Colossus session")
  spec$rows[[1]]$subterm <- "linear"
  spec$control <- list(maxiter = "quit()")
  g$save_session(file, list(spec), character())
  expect_error(g$load_session(file), "not a Colossus session")
})

test_that("a fit that stopped short is not called converged", {
  fit <- run(cox_spec(g, "linear_err", "dose", "sex"))
  expect_true(g$fit_summary(fit)$converged)
  stuck <- fit
  stuck$result$First_Der[2] <- 40
  expect_false(g$fit_summary(stuck)$converged)
  expect_match(g$compare_fits(run(cox_spec(g, "lq_err", "dose", "sex")), stuck), "converge")
  held <- fit
  held$result$model$keep_constant[1] <- 1
  expect_false(g$fit_summary(held)$converged)
})

test_that("comparisons that make no sense are refused", {
  small <- run(cox_spec(g, "linear_err", "dose", "sex"))
  large <- run(cox_spec(g, "lq_err", "dose", "sex"))
  worse <- large
  worse$result$LogLik <- small$result$LogLik - 5
  expect_match(g$compare_fits(worse, small), "fits worse")
  large$spec$control$ties <- "efron"
  expect_match(g$compare_fits(large, small), "tied event times")
})

test_that("a fit at its best estimates counts as converged even if Colossus says no", {
  fit <- function(score, se = 0.1, constraints = list()) {
    list(
      result = list(Converged = FALSE, First_Der = c(1e-5, score), Standard_Error = c(0.2, se), model = list(keep_constant = 0:0)),
      params = data.frame(fixed = c(FALSE, FALSE), tform = c("loglin", "lin")), spec = list(constraints = constraints)
    )
  }
  expect_true(g$has_converged(fit(0.005)))
  expect_false(g$has_converged(fit(0.02)))
  expect_false(g$has_converged(fit(0.005, NA)))
  expect_false(g$has_converged(fit(0.005, 0)))
  expect_false(g$has_converged(fit(NaN)))
  expect_false(g$has_converged(fit(0.005, constraints = list(1))))
})
