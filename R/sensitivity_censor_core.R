sensitivity_censor_replicate_file <- function(scenario_id, replicate_id) {
  project_path(
    "results", "sensitivity_sims", "random_censoring", "runs", scenario_id,
    sprintf("replicate_%04d.rds", as.integer(replicate_id))
  )
}

sensitivity_censor_warning_is_failure <- function(warnings) {
  if (length(warnings) == 0L) {
    return(FALSE)
  }

  patterns <- c(
    "conver",
    "did not converge",
    "failed",
    "ran out of iterations"
  )

  any(vapply(
    patterns,
    function(pattern) any(grepl(pattern, warnings, ignore.case = TRUE)),
    logical(1)
  ))
}

empty_sensitivity_censor_beta_rows <- function(method, scenario_row, failure_reason) {
  data.frame(
    method = method,
    true_value = as.numeric(scenario_row$beta[[1]]),
    estimate = NA_real_,
    se = NA_real_,
    success = FALSE,
    failure_reason = failure_reason,
    warning_count = 0L,
    warnings = "",
    converged = NA,
    n_requested = 1L,
    n_used = 0L,
    stringsAsFactors = FALSE
  )
}

generate_sensitivity_censor_covariates <- function(scenario_row) {
  set.seed(as.integer(scenario_row$covariate_seed[[1]]))

  n <- as.integer(scenario_row$N[[1]])

  data.frame(
    x = stats::rbinom(n, size = 1, prob = as.numeric(scenario_row$x_prob[[1]])),
    stringsAsFactors = FALSE
  )
}

create_sensitivity_censor_two_phase_data <- function(scenario_row, covariates_df, replicate_seed) {
  set.seed(as.integer(replicate_seed))

  n <- nrow(covariates_df)
  beta <- as.numeric(scenario_row$beta[[1]])
  event_scale <- as.numeric(scenario_row$event_scale[[1]])
  event_shape <- as.numeric(scenario_row$event_shape[[1]])
  lambda_c <- as.numeric(scenario_row$lambda_c[[1]])
  cases_n <- as.integer(scenario_row$cases_n[[1]])
  controls_n <- as.integer(scenario_row$controls_n[[1]])

  true_time <- as.numeric(
    (-log(stats::runif(n)) / (exp(covariates_df$x * beta) * event_scale))^(1 / event_shape)
  )
  censor_time <- stats::rexp(n, rate = lambda_c)

  observed_event_mask <- true_time <= censor_time
  if (sum(observed_event_mask) < cases_n) {
    stop("Fewer than required observed events before administrative truncation.", call. = FALSE)
  }

  tau <- sort(true_time[observed_event_mask])[cases_n]
  observed_time <- pmin(true_time, censor_time, tau)
  status <- as.integer(true_time <= censor_time & true_time <= tau)

  if (sum(status) != cases_n) {
    stop("Administrative truncation did not yield the required case count.", call. = FALSE)
  }

  full_dataset <- data.frame(
    time = observed_time,
    status = status,
    x = covariates_df$x,
    stringsAsFactors = FALSE
  )

  cases_index <- which(full_dataset$status == 1L)
  controls_index <- sample(which(full_dataset$status == 0L), size = controls_n, replace = FALSE)
  sample_dataset <- full_dataset[c(cases_index, controls_index), c("time", "status", "x"), drop = FALSE]
  sample_dataset$wts <- ifelse(
    sample_dataset$status == 0L,
    (n - cases_n) / controls_n,
    1
  )

  list(
    full_dataset = full_dataset,
    sample_dataset = sample_dataset,
    tau = tau,
    censoring_prop = mean(censor_time < true_time & censor_time < tau),
    observed_events = sum(status)
  )
}

resolve_sensitivity_censor_failure_reason <- function(converged_flag, failure_warning, estimate, se) {
  converged_ok <- isTRUE(converged_flag) || is.na(converged_flag)

  if (!converged_ok) {
    return("non_convergence")
  }

  if (failure_warning) {
    return("failure_warning")
  }

  if (!is.finite(estimate) || !is.finite(se)) {
    return("non_finite_estimate_or_se")
  }

  NA_character_
}

extract_sensitivity_censor_weighted_cox_results <- function(sample_dataset, scenario_row) {
  fit <- survival::coxph(
    survival::Surv(time, status) ~ x,
    data = sample_dataset,
    weights = sample_dataset$wts,
    robust = TRUE
  )

  fit_summary <- summary(fit)
  coef_table <- fit_summary$coef

  beta_out <- data.frame(
    method = "weighted_cox",
    true_value = as.numeric(scenario_row$beta[[1]]),
    estimate = unname(coef_table["x", "coef"]),
    se = unname(coef_table["x", "robust se"]),
    success = TRUE,
    failure_reason = NA_character_,
    warning_count = 0L,
    warnings = "",
    converged = NA,
    n_requested = 1L,
    n_used = 1L,
    stringsAsFactors = FALSE
  )

  beta_out
}

extract_sensitivity_censor_weighted_casebase_results <- function(sample_dataset, scenario_row) {
  fit <- casebaseweights::fitSmoothHazard(
    status ~ log(time) + x,
    data = sample_dataset,
    ratio = as.integer(scenario_row$casebase_ratio[[1]]),
    wts = sample_dataset$wts
  )

  covariance_result <- compute_weighted_casebase_jackknife_covariance(fit, target_terms = "x")
  fit_summary <- summary(fit)
  estimate <- unname(fit_summary$coef["x", "Estimate"])
  se <- unname(covariance_result$se[["x"]])
  converged_flag <- fit$glm$conv %||% NA
  failure_reason <- resolve_sensitivity_censor_failure_reason(
    converged_flag = converged_flag,
    failure_warning = FALSE,
    estimate = estimate,
    se = se
  )

  data.frame(
    method = "weighted_casebase",
    true_value = as.numeric(scenario_row$beta[[1]]),
    estimate = estimate,
    se = se,
    success = is.na(failure_reason),
    failure_reason = failure_reason,
    warning_count = 0L,
    warnings = "",
    converged = converged_flag,
    n_requested = 1L,
    n_used = as.integer(is.na(failure_reason)),
    stringsAsFactors = FALSE
  )
}

run_sensitivity_censor_replicate <- function(scenario_row, replicate_id, covariates_df) {
  replicate_seed <- as.integer(scenario_row$replicate_seed_base[[1]]) + as.integer(replicate_id)
  data_obj <- create_sensitivity_censor_two_phase_data(scenario_row, covariates_df, replicate_seed)

  start_time <- Sys.time()

  cox_capture <- capture_warnings(
    extract_sensitivity_censor_weighted_cox_results(
      sample_dataset = data_obj$sample_dataset,
      scenario_row = scenario_row
    )
  )

  casebase_capture <- capture_warnings(
    extract_sensitivity_censor_weighted_casebase_results(
      sample_dataset = data_obj$sample_dataset,
      scenario_row = scenario_row
    )
  )

  elapsed_seconds <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

  cox_results <- cox_capture$value
  cox_results$warning_count <- length(cox_capture$warnings)
  cox_results$warnings <- paste(unique(cox_capture$warnings), collapse = " | ")
  if (sensitivity_censor_warning_is_failure(cox_capture$warnings)) {
    cox_results$success[] <- FALSE
    cox_results$failure_reason[] <- "failure_warning"
    cox_results$n_used[] <- 0L
  }

  casebase_results <- casebase_capture$value
  casebase_results$warning_count <- length(casebase_capture$warnings)
  casebase_results$warnings <- paste(unique(casebase_capture$warnings), collapse = " | ")
  if (sensitivity_censor_warning_is_failure(casebase_capture$warnings)) {
    casebase_results$success[] <- FALSE
    casebase_results$failure_reason[] <- "failure_warning"
    casebase_results$n_used[] <- 0L
  }

  results <- rbind(cox_results, casebase_results)

  replicate_object <- list(
    meta = list(
      scenario_id = scenario_row$scenario_id[[1]],
      scenario_label = scenario_row$scenario_label[[1]],
      N = as.integer(scenario_row$N[[1]]),
      beta = as.numeric(scenario_row$beta[[1]]),
      event_scale = as.numeric(scenario_row$event_scale[[1]]),
      event_shape = as.numeric(scenario_row$event_shape[[1]]),
      lambda_c = as.numeric(scenario_row$lambda_c[[1]]),
      casebase_ratio = as.integer(scenario_row$casebase_ratio[[1]]),
      replicate_id = as.integer(replicate_id),
      replicate_seed = replicate_seed
    ),
    beta_results = results,
    censoring = list(
      censoring_prop = data_obj$censoring_prop,
      tau = data_obj$tau,
      observed_events = data_obj$observed_events
    ),
    runtime = list(
      elapsed_seconds = elapsed_seconds,
      status = "ok"
    )
  )

  validate_sensitivity_censor_replicate_object(replicate_object)
  replicate_object
}

save_sensitivity_censor_replicate <- function(result) {
  scenario_dir <- project_path(
    "results", "sensitivity_sims", "random_censoring", "runs",
    result$meta$scenario_id
  )
  ensure_dir(scenario_dir)
  saveRDS(
    result,
    sensitivity_censor_replicate_file(
      result$meta$scenario_id,
      result$meta$replicate_id
    )
  )
}

run_sensitivity_censor_scenario <- function(scenario_row, replicates = 1000L, n_cores = 1L) {
  scenario_id <- scenario_row$scenario_id[[1]]
  ensure_dir(project_path("results", "sensitivity_sims", "random_censoring", "runs", scenario_id))
  covariates_df <- generate_sensitivity_censor_covariates(scenario_row)
  replicate_ids <- seq_len(as.integer(replicates))

  runner <- function(replicate_id) {
    result <- run_sensitivity_censor_replicate(scenario_row, replicate_id, covariates_df)
    save_sensitivity_censor_replicate(result)
    invisible(result$meta$replicate_id)
  }

  if (as.integer(n_cores) > 1L && .Platform$OS.type != "windows") {
    parallel::mclapply(replicate_ids, runner, mc.cores = as.integer(n_cores))
  } else {
    lapply(replicate_ids, runner)
  }

  invisible(scenario_id)
}
