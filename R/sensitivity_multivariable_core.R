sensitivity_multivariable_replicate_file <- function(scenario_id, replicate_id) {
  project_path(
    "results", "sensitivity_sims", "multivariable", "runs", scenario_id,
    sprintf("replicate_%04d.rds", as.integer(replicate_id))
  )
}

sensitivity_multivariable_warning_is_failure <- function(warnings) {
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

resolve_sensitivity_multivariable_failure_reason <- function(converged_flag, failure_warning, estimate, se) {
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

empty_sensitivity_multivariable_estimator_rows <- function(method, scenario_row, failure_reason) {
  data.frame(
    method = method,
    parameter = c("beta_X1", "beta_X2"),
    true_value = c(
      as.numeric(scenario_row$beta_x1[[1]]),
      as.numeric(scenario_row$beta_x2[[1]])
    ),
    estimate = c(NA_real_, NA_real_),
    se = c(NA_real_, NA_real_),
    success = FALSE,
    failure_reason = failure_reason,
    warning_count = 0L,
    warnings = "",
    converged = NA,
    n_requested = 2L,
    n_used = 0L,
    stringsAsFactors = FALSE
  )
}

generate_multivariable_covariates <- function(scenario_row) {
  set.seed(as.integer(scenario_row$covariate_seed[[1]]))

  n <- as.integer(scenario_row$N[[1]])
  x1 <- stats::rbinom(n, 1, as.numeric(scenario_row$x1_prob[[1]]))
  x2 <- as.numeric(scenario_row$x2_shift[[1]]) * x1 + stats::rnorm(
    n,
    mean = 0,
    sd = as.numeric(scenario_row$x2_sd[[1]])
  )

  data.frame(x1 = x1, x2 = x2, stringsAsFactors = FALSE)
}

create_multivariable_two_phase_data <- function(scenario_row, covariates_df, replicate_seed) {
  set.seed(as.integer(replicate_seed))

  n <- nrow(covariates_df)
  beta_x1 <- as.numeric(scenario_row$beta_x1[[1]])
  beta_x2 <- as.numeric(scenario_row$beta_x2[[1]])
  event_scale <- as.numeric(scenario_row$event_scale[[1]])
  event_shape <- as.numeric(scenario_row$event_shape[[1]])
  cases_n <- as.integer(scenario_row$cases_n[[1]])
  controls_n <- as.integer(scenario_row$controls_n[[1]])

  linear_predictor <- beta_x1 * covariates_df$x1 + beta_x2 * covariates_df$x2
  true_time <- as.numeric(
    (-log(stats::runif(n)) / (exp(linear_predictor) * event_scale))^(1 / event_shape)
  )

  reorder_index <- order(true_time)
  covariates_df <- covariates_df[reorder_index, , drop = FALSE]
  true_time <- true_time[reorder_index]
  true_time[(cases_n + 1L):n] <- true_time[cases_n]
  status <- c(rep(1, cases_n), rep(0, n - cases_n))

  full_dataset <- data.frame(
    time = true_time,
    status = status,
    x1 = covariates_df$x1,
    x2 = covariates_df$x2,
    stringsAsFactors = FALSE
  )

  cases_index <- which(status == 1)
  controls_index <- sample(which(status == 0), size = controls_n, replace = FALSE)
  sample_dataset <- full_dataset[c(cases_index, controls_index), , drop = FALSE]
  sample_dataset$wts <- ifelse(
    sample_dataset$status == 0,
    (n - sum(sample_dataset$status == 1L)) / sum(sample_dataset$status == 0L),
    1
  )

  list(
    full_dataset = full_dataset,
    sample_dataset = sample_dataset
  )
}

extract_weighted_cox_results <- function(sample_dataset, scenario_row) {
  fit <- survival::coxph(
    survival::Surv(time, status) ~ x1 + x2,
    data = sample_dataset,
    weights = sample_dataset$wts,
    robust = TRUE
  )

  fit_summary <- summary(fit)
  coef_table <- fit_summary$coef
  warnings <- character(0)
  failure_warning <- sensitivity_multivariable_warning_is_failure(warnings)

  parameter_rows <- c("x1", "x2")
  true_values <- c(
    beta_X1 = as.numeric(scenario_row$beta_x1[[1]]),
    beta_X2 = as.numeric(scenario_row$beta_x2[[1]])
  )

  out <- data.frame(
    method = "weighted_cox",
    parameter = c("beta_X1", "beta_X2"),
    true_value = unname(true_values),
    estimate = unname(coef_table[parameter_rows, "coef"]),
    se = unname(coef_table[parameter_rows, "robust se"]),
    success = TRUE,
    failure_reason = NA_character_,
    warning_count = 0L,
    warnings = "",
    converged = isTRUE(fit$converged %||% TRUE),
    n_requested = 2L,
    n_used = 2L,
    stringsAsFactors = FALSE
  )

  failure_reason <- vapply(
    seq_len(nrow(out)),
    function(i) {
      resolve_sensitivity_multivariable_failure_reason(
        converged_flag = out$converged[[i]],
        failure_warning = failure_warning,
        estimate = out$estimate[[i]],
        se = out$se[[i]]
      )
    },
    character(1)
  )
  bad <- !is.na(failure_reason)
  out$success[bad] <- FALSE
  out$failure_reason[bad] <- failure_reason[bad]
  out$n_used <- as.integer(out$success)
  out
}

extract_weighted_casebase_results <- function(sample_dataset, scenario_row, warnings) {
  fit <- tryCatch(
    casebaseweights::fitSmoothHazard(
      status ~ log(time) + x1 + x2,
      data = sample_dataset,
      ratio = as.integer(scenario_row$casebase_ratio[[1]]),
      wts = sample_dataset$wts
    ),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    out <- empty_sensitivity_multivariable_estimator_rows(
      method = "weighted_casebase",
      scenario_row = scenario_row,
      failure_reason = "model_error"
    )
    out$warnings <- conditionMessage(fit)
    out$warning_count <- 1L
    return(out)
  }

  fit_summary <- summary(fit)
  coef_table <- fit_summary$coef
  covariance_result <- tryCatch(
    compute_weighted_casebase_jackknife_covariance(fit, target_terms = c("x1", "x2")),
    error = function(e) e
  )

  if (inherits(covariance_result, "error")) {
    out <- data.frame(
      method = "weighted_casebase",
      parameter = c("beta_X1", "beta_X2"),
      true_value = c(
        as.numeric(scenario_row$beta_x1[[1]]),
        as.numeric(scenario_row$beta_x2[[1]])
      ),
      estimate = unname(coef_table[c("x1", "x2"), "Estimate"]),
      se = c(NA_real_, NA_real_),
      success = FALSE,
      failure_reason = "variance_error",
      warning_count = length(warnings),
      warnings = paste(c(unique(warnings), conditionMessage(covariance_result)), collapse = " | "),
      converged = isTRUE(fit$converged %||% TRUE),
      n_requested = 2L,
      n_used = 0L,
      stringsAsFactors = FALSE
    )
    return(out)
  }

  out <- data.frame(
    method = "weighted_casebase",
    parameter = c("beta_X1", "beta_X2"),
    true_value = c(
      as.numeric(scenario_row$beta_x1[[1]]),
      as.numeric(scenario_row$beta_x2[[1]])
    ),
    estimate = unname(coef_table[c("x1", "x2"), "Estimate"]),
    se = unname(covariance_result$se[c("x1", "x2")]),
    success = TRUE,
    failure_reason = NA_character_,
    warning_count = length(warnings),
    warnings = paste(unique(warnings), collapse = " | "),
    converged = isTRUE(fit$converged %||% TRUE),
    n_requested = 2L,
    n_used = 2L,
    stringsAsFactors = FALSE
  )

  failure_warning <- sensitivity_multivariable_warning_is_failure(warnings)
  failure_reason <- vapply(
    seq_len(nrow(out)),
    function(i) {
      resolve_sensitivity_multivariable_failure_reason(
        converged_flag = out$converged[[i]],
        failure_warning = failure_warning,
        estimate = out$estimate[[i]],
        se = out$se[[i]]
      )
    },
    character(1)
  )
  bad <- !is.na(failure_reason)
  out$success[bad] <- FALSE
  out$failure_reason[bad] <- failure_reason[bad]
  out$n_used <- as.integer(out$success)
  out
}

run_sensitivity_multivariable_replicate <- function(scenario_row, replicate_id, covariates_df) {
  replicate_seed <- as.integer(scenario_row$replicate_seed_base[[1]]) + as.integer(replicate_id) - 1L
  start_time <- Sys.time()

  datasets <- create_multivariable_two_phase_data(
    scenario_row = scenario_row,
    covariates_df = covariates_df,
    replicate_seed = replicate_seed
  )

  cox_capture <- capture_warnings(
    extract_weighted_cox_results(
      sample_dataset = datasets$sample_dataset,
      scenario_row = scenario_row
    )
  )

  casebase_capture <- capture_warnings(
    extract_weighted_casebase_results(
      sample_dataset = datasets$sample_dataset,
      scenario_row = scenario_row,
      warnings = character(0)
    )
  )

  cox_results <- cox_capture$value
  cox_results$warning_count <- length(cox_capture$warnings)
  cox_results$warnings <- paste(unique(cox_capture$warnings), collapse = " | ")
  if (sensitivity_multivariable_warning_is_failure(cox_capture$warnings)) {
    cox_results$success[] <- FALSE
    cox_results$failure_reason[] <- "failure_warning"
    cox_results$n_used[] <- 0L
  }

  casebase_results <- casebase_capture$value
  casebase_results$warning_count <- length(casebase_capture$warnings)
  casebase_results$warnings <- paste(unique(casebase_capture$warnings), collapse = " | ")
  if (sensitivity_multivariable_warning_is_failure(casebase_capture$warnings)) {
    casebase_results$success[] <- FALSE
    casebase_results$failure_reason[] <- "failure_warning"
    casebase_results$n_used[] <- 0L
  }

  results <- rbind(cox_results, casebase_results)
  rownames(results) <- NULL
  validate_sensitivity_multivariable_results_df(results)

  list(
    meta = list(
      scenario_id = scenario_row$scenario_id[[1]],
      scenario_label = scenario_row$scenario_label[[1]],
      N = as.integer(scenario_row$N[[1]]),
      beta_x1 = as.numeric(scenario_row$beta_x1[[1]]),
      beta_x2 = as.numeric(scenario_row$beta_x2[[1]]),
      casebase_ratio = as.integer(scenario_row$casebase_ratio[[1]]),
      replicate_id = as.integer(replicate_id),
      replicate_seed = replicate_seed
    ),
    results = results,
    runtime = list(
      elapsed_seconds = as.numeric(difftime(Sys.time(), start_time, units = "secs")),
      status = "ok"
    )
  )
}

save_sensitivity_multivariable_replicate <- function(result) {
  ensure_dir(project_path(
    "results", "sensitivity_sims", "multivariable", "runs", result$meta$scenario_id
  ))
  validate_sensitivity_multivariable_replicate_object(result)
  saveRDS(
    result,
    sensitivity_multivariable_replicate_file(result$meta$scenario_id, result$meta$replicate_id)
  )
}

run_sensitivity_multivariable_scenario <- function(scenario_row, replicates = 10L, n_cores = 1L) {
  scenario_id <- scenario_row$scenario_id[[1]]
  ensure_dir(project_path("results", "sensitivity_sims", "multivariable", "runs", scenario_id))
  covariates_df <- generate_multivariable_covariates(scenario_row)
  replicate_ids <- seq_len(as.integer(replicates))

  runner <- function(replicate_id) {
    result <- run_sensitivity_multivariable_replicate(
      scenario_row = scenario_row,
      replicate_id = replicate_id,
      covariates_df = covariates_df
    )
    save_sensitivity_multivariable_replicate(result)
    invisible(result$meta$replicate_id)
  }

  if (as.integer(n_cores) > 1L && .Platform$OS.type != "windows") {
    parallel::mclapply(replicate_ids, runner, mc.cores = as.integer(n_cores))
  } else {
    lapply(replicate_ids, runner)
  }

  invisible(scenario_id)
}
