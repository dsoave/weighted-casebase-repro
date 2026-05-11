sensitivity_estweights_replicate_file <- function(scenario_id, replicate_id) {
  project_path(
    "results", "sensitivity_sims", "estimated_weights", "runs", scenario_id,
    sprintf("replicate_%04d.rds", as.integer(replicate_id))
  )
}

sensitivity_estweights_warning_is_failure <- function(warnings) {
  if (length(warnings) == 0L) {
    return(FALSE)
  }

  patterns <- c("conver", "did not converge", "failed", "ran out of iterations")
  any(vapply(
    patterns,
    function(pattern) any(grepl(pattern, warnings, ignore.case = TRUE)),
    logical(1)
  ))
}

calibrate_logistic_intercept <- function(linear_term, target_mean) {
  objective <- function(intercept) {
    mean(stats::plogis(intercept + linear_term)) - target_mean
  }
  stats::uniroot(objective, interval = c(-20, 20))$root
}

empty_sensitivity_estweights_beta_rows <- function(method, scenario_row, failure_reason) {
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

generate_sensitivity_estweights_covariates <- function(scenario_row) {
  set.seed(as.integer(scenario_row$covariate_seed[[1]]))

  n <- as.integer(scenario_row$N[[1]])
  z <- stats::rnorm(n)
  eta1 <- as.numeric(scenario_row$eta1_z_to_x[[1]])
  eta0 <- calibrate_logistic_intercept(
    linear_term = eta1 * z,
    target_mean = as.numeric(scenario_row$x_prob_target[[1]])
  )
  x_prob <- stats::plogis(eta0 + eta1 * z)
  x <- stats::rbinom(n, size = 1, prob = x_prob)

  data.frame(z = z, x = x, x_prob = x_prob, stringsAsFactors = FALSE)
}

create_sensitivity_estweights_two_phase_data <- function(scenario_row, covariates_df, replicate_seed) {
  set.seed(as.integer(replicate_seed))

  n <- nrow(covariates_df)
  beta <- as.numeric(scenario_row$beta[[1]])
  event_scale <- as.numeric(scenario_row$event_scale[[1]])
  event_shape <- as.numeric(scenario_row$event_shape[[1]])
  cases_n <- as.integer(scenario_row$cases_n[[1]])
  controls_target <- as.integer(scenario_row$controls_target[[1]])
  alpha1 <- as.numeric(scenario_row$alpha1_z_to_sampling[[1]])

  true_time <- as.numeric(
    (-log(stats::runif(n)) / (exp(covariates_df$x * beta) * event_scale))^(1 / event_shape)
  )

  reorder_index <- order(true_time)
  covariates_df <- covariates_df[reorder_index, , drop = FALSE]
  true_time <- true_time[reorder_index]
  tau <- true_time[cases_n]
  observed_time <- true_time
  observed_time[(cases_n + 1L):n] <- tau
  status <- c(rep(1L, cases_n), rep(0L, n - cases_n))

  full_dataset <- data.frame(
    time = observed_time,
    status = status,
    x = covariates_df$x,
    z = covariates_df$z,
    stringsAsFactors = FALSE
  )

  noncases_df <- full_dataset[full_dataset$status == 0L, c("z"), drop = FALSE]
  alpha0 <- calibrate_logistic_intercept(
    linear_term = alpha1 * noncases_df$z,
    target_mean = controls_target / nrow(noncases_df)
  )
  noncases_df$true_inclusion_prob <- stats::plogis(alpha0 + alpha1 * noncases_df$z)
  noncases_df$sampled <- stats::rbinom(nrow(noncases_df), size = 1L, prob = noncases_df$true_inclusion_prob)

  if (sum(noncases_df$sampled) == 0L) {
    stop("Estimated-weights scenario sampled zero controls.", call. = FALSE)
  }

  controls_index <- which(full_dataset$status == 0L)[noncases_df$sampled == 1L]
  sample_dataset <- full_dataset[c(which(full_dataset$status == 1L), controls_index), , drop = FALSE]

  n_cases_sampled <- sum(sample_dataset$status == 1L)
  sampled_prob <- noncases_df$true_inclusion_prob[noncases_df$sampled == 1L]
  sample_dataset$known_prob <- c(rep(1, n_cases_sampled), sampled_prob)
  sample_dataset$wts_known <- ifelse(sample_dataset$status == 1L, 1, 1 / sample_dataset$known_prob)

  inclusion_fit <- stats::glm(sampled ~ z, data = noncases_df, family = stats::binomial())
  estimated_prob_all <- pmin(pmax(stats::fitted(inclusion_fit), 1e-6), 1 - 1e-6)
  estimated_sampled_prob <- estimated_prob_all[noncases_df$sampled == 1L]
  sample_dataset$estimated_prob <- c(rep(1, n_cases_sampled), estimated_sampled_prob)
  sample_dataset$wts_estimated <- ifelse(sample_dataset$status == 1L, 1, 1 / sample_dataset$estimated_prob)

  sampling_summary <- data.frame(
    n_controls_sampled = sum(noncases_df$sampled),
    mean_known_weight = mean(sample_dataset$wts_known[sample_dataset$status == 0L]),
    median_known_weight = stats::median(sample_dataset$wts_known[sample_dataset$status == 0L]),
    p95_known_weight = as.numeric(stats::quantile(sample_dataset$wts_known[sample_dataset$status == 0L], probs = 0.95)),
    mean_estimated_weight = mean(sample_dataset$wts_estimated[sample_dataset$status == 0L]),
    median_estimated_weight = stats::median(sample_dataset$wts_estimated[sample_dataset$status == 0L]),
    p95_estimated_weight = as.numeric(stats::quantile(sample_dataset$wts_estimated[sample_dataset$status == 0L], probs = 0.95)),
    stringsAsFactors = FALSE
  )

  list(sample_dataset = sample_dataset, sampling_summary = sampling_summary)
}

resolve_sensitivity_estweights_failure_reason <- function(converged_flag, failure_warning, estimate, se) {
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

extract_sensitivity_estweights_weighted_cox_results <- function(sample_dataset, scenario_row, weight_var, method_name) {
  fit <- survival::coxph(
    survival::Surv(time, status) ~ x,
    data = sample_dataset,
    weights = sample_dataset[[weight_var]],
    robust = TRUE
  )

  coef_table <- summary(fit)$coef
  data.frame(
    method = method_name,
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
}

extract_sensitivity_estweights_weighted_casebase_results <- function(sample_dataset, scenario_row, weight_var, method_name) {
  casebase_dataset <- sample_dataset
  casebase_dataset$wts <- casebase_dataset[[weight_var]]

  fit <- tryCatch(
    casebaseweights::fitSmoothHazard(
      status ~ log(time) + x,
      data = casebase_dataset,
      ratio = as.integer(scenario_row$casebase_ratio[[1]]),
      wts = casebase_dataset$wts
    ),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    out <- empty_sensitivity_estweights_beta_rows(method_name, scenario_row, "model_error")
    out$warnings <- conditionMessage(fit)
    out$warning_count <- 1L
    return(out)
  }

  coef_table <- summary(fit)$coef
  covariance_result <- tryCatch(
    compute_weighted_casebase_jackknife_covariance(fit, target_terms = "x"),
    error = function(e) e
  )

  if (inherits(covariance_result, "error")) {
    out <- empty_sensitivity_estweights_beta_rows(method_name, scenario_row, "variance_error")
    out$estimate <- unname(coef_table["x", "Estimate"])
    out$warnings <- conditionMessage(covariance_result)
    out$warning_count <- 1L
    out$converged <- fit$glm$conv %||% NA
    return(out)
  }

  estimate <- unname(coef_table["x", "Estimate"])
  se <- unname(covariance_result$se[["x"]])
  warnings <- character(0)
  failure_reason <- resolve_sensitivity_estweights_failure_reason(
    converged_flag = fit$glm$conv %||% NA,
    failure_warning = sensitivity_estweights_warning_is_failure(warnings),
    estimate = estimate,
    se = se
  )

  data.frame(
    method = method_name,
    true_value = as.numeric(scenario_row$beta[[1]]),
    estimate = estimate,
    se = se,
    success = is.na(failure_reason),
    failure_reason = failure_reason,
    warning_count = 0L,
    warnings = "",
    converged = fit$glm$conv %||% NA,
    n_requested = 1L,
    n_used = as.integer(is.na(failure_reason)),
    stringsAsFactors = FALSE
  )
}

run_sensitivity_estweights_replicate <- function(scenario_row, replicate_id, covariates_df) {
  replicate_seed <- as.integer(scenario_row$replicate_seed_base[[1]]) + as.integer(replicate_id)
  data_obj <- create_sensitivity_estweights_two_phase_data(scenario_row, covariates_df, replicate_seed)
  sample_dataset <- data_obj$sample_dataset

  start_time <- Sys.time()

  cox_known <- capture_warnings(
    extract_sensitivity_estweights_weighted_cox_results(sample_dataset, scenario_row, "wts_known", "weighted_cox_known")
  )
  cox_estimated <- capture_warnings(
    extract_sensitivity_estweights_weighted_cox_results(sample_dataset, scenario_row, "wts_estimated", "weighted_cox_estimated")
  )
  casebase_known <- capture_warnings(
    extract_sensitivity_estweights_weighted_casebase_results(sample_dataset, scenario_row, "wts_known", "weighted_casebase_known")
  )
  casebase_estimated <- capture_warnings(
    extract_sensitivity_estweights_weighted_casebase_results(sample_dataset, scenario_row, "wts_estimated", "weighted_casebase_estimated")
  )

  beta_results <- do.call(
    rbind,
    lapply(list(cox_known, cox_estimated, casebase_known, casebase_estimated), function(capture) {
      out <- capture$value
      out$warning_count <- length(capture$warnings)
      out$warnings <- paste(unique(capture$warnings), collapse = " | ")
      out
    })
  )
  rownames(beta_results) <- NULL

  obj <- list(
    meta = list(
      scenario_id = scenario_row$scenario_id[[1]],
      scenario_label = scenario_row$scenario_label[[1]],
      N = as.integer(scenario_row$N[[1]]),
      beta = as.numeric(scenario_row$beta[[1]]),
      event_scale = as.numeric(scenario_row$event_scale[[1]]),
      event_shape = as.numeric(scenario_row$event_shape[[1]]),
      eta1_z_to_x = as.numeric(scenario_row$eta1_z_to_x[[1]]),
      alpha1_z_to_sampling = as.numeric(scenario_row$alpha1_z_to_sampling[[1]]),
      cases_n = as.integer(scenario_row$cases_n[[1]]),
      controls_target = as.integer(scenario_row$controls_target[[1]]),
      casebase_ratio = as.integer(scenario_row$casebase_ratio[[1]]),
      replicate_id = as.integer(replicate_id),
      replicate_seed = replicate_seed
    ),
    beta_results = beta_results,
    sampling = data_obj$sampling_summary,
    runtime = list(
      elapsed_seconds = as.numeric(difftime(Sys.time(), start_time, units = "secs")),
      status = "ok"
    )
  )

  validate_sensitivity_estweights_replicate_object(obj)
  obj
}

run_sensitivity_estweights_scenario <- function(scenario_row, replicates, n_cores = 1L) {
  covariates_df <- generate_sensitivity_estweights_covariates(scenario_row)
  ensure_dir(project_path("results", "sensitivity_sims", "estimated_weights", "runs", scenario_row$scenario_id[[1]]))

  for (replicate_id in seq_len(as.integer(replicates))) {
    saveRDS(
      run_sensitivity_estweights_replicate(scenario_row, replicate_id, covariates_df),
      sensitivity_estweights_replicate_file(scenario_row$scenario_id[[1]], replicate_id)
    )
  }

  invisible(TRUE)
}
