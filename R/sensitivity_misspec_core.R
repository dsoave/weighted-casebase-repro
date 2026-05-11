sensitivity_misspec_replicate_file <- function(scenario_id, replicate_id) {
  project_path(
    "results", "sensitivity_sims", "misspecification", "runs", scenario_id,
    sprintf("replicate_%04d.rds", as.integer(replicate_id))
  )
}

sensitivity_misspec_warning_is_failure <- function(warnings) {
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

empty_sensitivity_misspec_beta_rows <- function(method, scenario_row, failure_reason) {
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

empty_sensitivity_misspec_risk_rows <- function(method, scenario_row, failure_reason, t_star = NA_real_) {
  data.frame(
    method = method,
    t_star = t_star,
    x_ref = as.numeric(scenario_row$risk_x_ref[[1]]),
    true_risk = NA_real_,
    predicted_risk = NA_real_,
    risk_bias = NA_real_,
    success = FALSE,
    failure_reason = failure_reason,
    warning_count = 0L,
    warnings = "",
    n_requested = 1L,
    n_used = 0L,
    stringsAsFactors = FALSE
  )
}

generate_misspec_covariates <- function(scenario_row) {
  set.seed(as.integer(scenario_row$covariate_seed[[1]]))

  data.frame(
    x = stats::rbinom(
      as.integer(scenario_row$N[[1]]),
      size = 1,
      prob = as.numeric(scenario_row$x_prob[[1]])
    ),
    stringsAsFactors = FALSE
  )
}

create_misspec_two_phase_data <- function(scenario_row, covariates_df, replicate_seed) {
  set.seed(as.integer(replicate_seed))

  n <- nrow(covariates_df)
  beta <- as.numeric(scenario_row$beta[[1]])
  alpha_g <- as.numeric(scenario_row$alpha_g[[1]])
  lambda_g <- as.numeric(scenario_row$lambda_g[[1]])
  cases_n <- as.integer(scenario_row$cases_n[[1]])
  controls_n <- as.integer(scenario_row$controls_n[[1]])

  u <- stats::runif(n)
  event_time <- (1 / alpha_g) * log(
    1 + (alpha_g * (-log(u))) / (lambda_g * exp(beta * covariates_df$x))
  )

  reorder_index <- order(event_time)
  covariates_df <- covariates_df[reorder_index, , drop = FALSE]
  event_time <- event_time[reorder_index]

  truncated_time <- event_time
  truncated_time[(cases_n + 1L):n] <- event_time[cases_n]
  status <- c(rep(1L, cases_n), rep(0L, n - cases_n))

  full_dataset <- data.frame(
    time = truncated_time,
    status = status,
    x = covariates_df$x,
    stringsAsFactors = FALSE
  )

  cases_index <- which(full_dataset$status == 1L)
  controls_index <- sample(which(full_dataset$status == 0L), size = controls_n, replace = FALSE)
  sample_dataset <- full_dataset[c(cases_index, controls_index), , drop = FALSE]
  sample_dataset$wts <- ifelse(
    sample_dataset$status == 0L,
    (n - cases_n) / controls_n,
    1
  )

  list(
    full_dataset = full_dataset,
    sample_dataset = sample_dataset,
    t_star = stats::median(full_dataset$time[full_dataset$status == 1L])
  )
}

gompertz_true_risk <- function(t_star, x, beta, alpha_g, lambda_g) {
  cumulative_hazard <- (lambda_g / alpha_g) * (exp(alpha_g * t_star) - 1) * exp(beta * x)
  1 - exp(-cumulative_hazard)
}

cox_predicted_risk <- function(fit, t_star, x_ref) {
  bh <- survival::basehaz(fit, centered = FALSE)
  h0_t_star <- stats::approx(
    x = bh$time,
    y = bh$hazard,
    xout = t_star,
    method = "constant",
    f = 0,
    rule = 2,
    yleft = 0
  )$y
  1 - exp(-h0_t_star * exp(as.numeric(stats::coef(fit)[["x"]]) * x_ref))
}

casebase_predicted_risk <- function(fit, t_star, x_ref, grid_points = 200L) {
  if (!is.finite(t_star) || t_star <= 0) {
    stop("t_star must be positive and finite for absolute risk prediction.", call. = FALSE)
  }

  times <- seq(max(t_star / as.integer(grid_points), 1e-6), t_star, length.out = as.integer(grid_points))
  newdata <- data.frame(
    time = times,
    x = rep(x_ref, length(times)),
    offset = 0
  )
  predicted_log_hazard <- as.numeric(predict(fit, newdata = newdata, type = "link"))
  predicted_hazard <- exp(predicted_log_hazard)
  cumulative_hazard <- sum(diff(times) * (predicted_hazard[-1] + predicted_hazard[-length(predicted_hazard)]) / 2)
  1 - exp(-cumulative_hazard)
}

resolve_sensitivity_misspec_failure_reason <- function(converged_flag, failure_warning, estimate, se) {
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

build_misspec_risk_row <- function(method, scenario_row, t_star, predicted_risk) {
  x_ref <- as.numeric(scenario_row$risk_x_ref[[1]])
  true_risk <- gompertz_true_risk(
    t_star = t_star,
    x = x_ref,
    beta = as.numeric(scenario_row$beta[[1]]),
    alpha_g = as.numeric(scenario_row$alpha_g[[1]]),
    lambda_g = as.numeric(scenario_row$lambda_g[[1]])
  )

  data.frame(
    method = method,
    t_star = t_star,
    x_ref = x_ref,
    true_risk = true_risk,
    predicted_risk = predicted_risk,
    risk_bias = predicted_risk - true_risk,
    success = is.finite(predicted_risk) && is.finite(true_risk),
    failure_reason = if (is.finite(predicted_risk) && is.finite(true_risk)) NA_character_ else "non_finite_risk",
    warning_count = 0L,
    warnings = "",
    n_requested = 1L,
    n_used = as.integer(is.finite(predicted_risk) && is.finite(true_risk)),
    stringsAsFactors = FALSE
  )
}

extract_misspec_weighted_cox_results <- function(sample_dataset, scenario_row, t_star) {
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
    converged = isTRUE(fit$converged %||% TRUE),
    n_requested = 1L,
    n_used = 1L,
    stringsAsFactors = FALSE
  )

  failure_reason <- resolve_sensitivity_misspec_failure_reason(
    converged_flag = beta_out$converged[[1]],
    failure_warning = FALSE,
    estimate = beta_out$estimate[[1]],
    se = beta_out$se[[1]]
  )
  if (!is.na(failure_reason)) {
    beta_out$success[] <- FALSE
    beta_out$failure_reason[] <- failure_reason
    beta_out$n_used[] <- 0L
  }

  risk_out <- if (isTRUE(beta_out$success[[1]])) {
    build_misspec_risk_row(
      method = "weighted_cox",
      scenario_row = scenario_row,
      t_star = t_star,
      predicted_risk = cox_predicted_risk(
        fit = fit,
        t_star = t_star,
        x_ref = as.numeric(scenario_row$risk_x_ref[[1]])
      )
    )
  } else {
    empty_sensitivity_misspec_risk_rows("weighted_cox", scenario_row, beta_out$failure_reason[[1]], t_star = t_star)
  }

  list(beta_results = beta_out, risk_results = risk_out)
}

extract_misspec_casebase_results <- function(sample_dataset, scenario_row, t_star, time_formula, method_label, warnings) {
  fit <- tryCatch(
    casebaseweights::fitSmoothHazard(
      formula = stats::as.formula(paste("status ~", time_formula, "+ x")),
      data = sample_dataset,
      ratio = as.integer(scenario_row$casebase_ratio[[1]]),
      wts = sample_dataset$wts
    ),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    beta_out <- empty_sensitivity_misspec_beta_rows(method_label, scenario_row, "model_error")
    beta_out$warnings <- conditionMessage(fit)
    beta_out$warning_count <- 1L
    risk_out <- empty_sensitivity_misspec_risk_rows(method_label, scenario_row, "model_error", t_star = t_star)
    risk_out$warnings <- conditionMessage(fit)
    risk_out$warning_count <- 1L
    return(list(beta_results = beta_out, risk_results = risk_out))
  }

  fit_summary <- summary(fit)
  coef_table <- fit_summary$coef
  covariance_result <- tryCatch(
    compute_weighted_casebase_jackknife_covariance(fit, target_terms = "x"),
    error = function(e) e
  )

  if (inherits(covariance_result, "error")) {
    beta_out <- data.frame(
      method = method_label,
      true_value = as.numeric(scenario_row$beta[[1]]),
      estimate = unname(coef_table["x", "Estimate"]),
      se = NA_real_,
      success = FALSE,
      failure_reason = "variance_error",
      warning_count = length(warnings),
      warnings = paste(c(unique(warnings), conditionMessage(covariance_result)), collapse = " | "),
      converged = isTRUE(fit$converged %||% TRUE),
      n_requested = 1L,
      n_used = 0L,
      stringsAsFactors = FALSE
    )
    risk_out <- empty_sensitivity_misspec_risk_rows(method_label, scenario_row, "variance_error", t_star = t_star)
    risk_out$warnings <- beta_out$warnings
    risk_out$warning_count <- beta_out$warning_count
    return(list(beta_results = beta_out, risk_results = risk_out))
  }

  beta_out <- data.frame(
    method = method_label,
    true_value = as.numeric(scenario_row$beta[[1]]),
    estimate = unname(coef_table["x", "Estimate"]),
    se = unname(covariance_result$se[["x"]]),
    success = TRUE,
    failure_reason = NA_character_,
    warning_count = length(warnings),
    warnings = paste(unique(warnings), collapse = " | "),
    converged = isTRUE(fit$converged %||% TRUE),
    n_requested = 1L,
    n_used = 1L,
    stringsAsFactors = FALSE
  )

  failure_warning <- sensitivity_misspec_warning_is_failure(warnings)
  failure_reason <- resolve_sensitivity_misspec_failure_reason(
    converged_flag = beta_out$converged[[1]],
    failure_warning = failure_warning,
    estimate = beta_out$estimate[[1]],
    se = beta_out$se[[1]]
  )
  if (!is.na(failure_reason)) {
    beta_out$success[] <- FALSE
    beta_out$failure_reason[] <- failure_reason
    beta_out$n_used[] <- 0L
  }

  risk_out <- if (isTRUE(beta_out$success[[1]])) {
    risk_row <- tryCatch(
      build_misspec_risk_row(
        method = method_label,
        scenario_row = scenario_row,
        t_star = t_star,
        predicted_risk = casebase_predicted_risk(
          fit = fit,
          t_star = t_star,
          x_ref = as.numeric(scenario_row$risk_x_ref[[1]])
        )
      ),
      error = function(e) e
    )

    if (inherits(risk_row, "error")) {
      risk_fail <- empty_sensitivity_misspec_risk_rows(method_label, scenario_row, "risk_error", t_star = t_star)
      risk_fail$warnings <- paste(c(unique(warnings), conditionMessage(risk_row)), collapse = " | ")
      risk_fail$warning_count <- length(unique(c(warnings, conditionMessage(risk_row))))
      risk_fail
    } else {
      risk_row$warning_count <- length(warnings)
      risk_row$warnings <- paste(unique(warnings), collapse = " | ")
      risk_row
    }
  } else {
    risk_out <- empty_sensitivity_misspec_risk_rows(method_label, scenario_row, beta_out$failure_reason[[1]], t_star = t_star)
    risk_out$warnings <- beta_out$warnings
    risk_out$warning_count <- beta_out$warning_count
    risk_out
  }

  list(beta_results = beta_out, risk_results = risk_out)
}

run_sensitivity_misspec_replicate <- function(scenario_row, replicate_id, covariates_df) {
  replicate_seed <- as.integer(scenario_row$replicate_seed_base[[1]]) + as.integer(replicate_id) - 1L
  start_time <- Sys.time()

  datasets <- create_misspec_two_phase_data(
    scenario_row = scenario_row,
    covariates_df = covariates_df,
    replicate_seed = replicate_seed
  )

  cox_capture <- capture_warnings(
    extract_misspec_weighted_cox_results(
      sample_dataset = datasets$sample_dataset,
      scenario_row = scenario_row,
      t_star = datasets$t_star
    )
  )
  weibull_capture <- capture_warnings(
    extract_misspec_casebase_results(
      sample_dataset = datasets$sample_dataset,
      scenario_row = scenario_row,
      t_star = datasets$t_star,
      time_formula = "log(time)",
      method_label = "weighted_casebase_weibull",
      warnings = character(0)
    )
  )
  spline_capture <- capture_warnings(
    extract_misspec_casebase_results(
      sample_dataset = datasets$sample_dataset,
      scenario_row = scenario_row,
      t_star = datasets$t_star,
      time_formula = paste0("splines::ns(log(time), df = ", as.integer(scenario_row$spline_df[[1]]), ")"),
      method_label = "weighted_casebase_spline",
      warnings = character(0)
    )
  )

  cox_beta <- cox_capture$value$beta_results
  cox_risk <- cox_capture$value$risk_results
  if (sensitivity_misspec_warning_is_failure(cox_capture$warnings)) {
    cox_beta$success[] <- FALSE
    cox_beta$failure_reason[] <- "failure_warning"
    cox_beta$n_used[] <- 0L
    cox_risk$success[] <- FALSE
    cox_risk$failure_reason[] <- "failure_warning"
    cox_risk$n_used[] <- 0L
  }
  cox_beta$warning_count[] <- length(cox_capture$warnings)
  cox_beta$warnings[] <- paste(unique(cox_capture$warnings), collapse = " | ")
  cox_risk$warning_count[] <- length(cox_capture$warnings)
  cox_risk$warnings[] <- paste(unique(cox_capture$warnings), collapse = " | ")

  weibull_beta <- weibull_capture$value$beta_results
  weibull_risk <- weibull_capture$value$risk_results
  if (sensitivity_misspec_warning_is_failure(weibull_capture$warnings)) {
    weibull_beta$success[] <- FALSE
    weibull_beta$failure_reason[] <- "failure_warning"
    weibull_beta$n_used[] <- 0L
    weibull_risk$success[] <- FALSE
    weibull_risk$failure_reason[] <- "failure_warning"
    weibull_risk$n_used[] <- 0L
  }
  weibull_beta$warning_count[] <- length(weibull_capture$warnings)
  weibull_beta$warnings[] <- paste(unique(weibull_capture$warnings), collapse = " | ")
  weibull_risk$warning_count[] <- length(weibull_capture$warnings)
  weibull_risk$warnings[] <- paste(unique(weibull_capture$warnings), collapse = " | ")

  spline_beta <- spline_capture$value$beta_results
  spline_risk <- spline_capture$value$risk_results
  if (sensitivity_misspec_warning_is_failure(spline_capture$warnings)) {
    spline_beta$success[] <- FALSE
    spline_beta$failure_reason[] <- "failure_warning"
    spline_beta$n_used[] <- 0L
    spline_risk$success[] <- FALSE
    spline_risk$failure_reason[] <- "failure_warning"
    spline_risk$n_used[] <- 0L
  }
  spline_beta$warning_count[] <- length(spline_capture$warnings)
  spline_beta$warnings[] <- paste(unique(spline_capture$warnings), collapse = " | ")
  spline_risk$warning_count[] <- length(spline_capture$warnings)
  spline_risk$warnings[] <- paste(unique(spline_capture$warnings), collapse = " | ")

  beta_results <- rbind(cox_beta, weibull_beta, spline_beta)
  risk_results <- rbind(cox_risk, weibull_risk, spline_risk)
  rownames(beta_results) <- NULL
  rownames(risk_results) <- NULL

  validate_sensitivity_misspec_results_df(
    beta_results,
    expected_sensitivity_misspec_beta_columns()
  )
  validate_sensitivity_misspec_results_df(
    risk_results,
    expected_sensitivity_misspec_risk_columns()
  )

  list(
    meta = list(
      scenario_id = scenario_row$scenario_id[[1]],
      scenario_label = scenario_row$scenario_label[[1]],
      N = as.integer(scenario_row$N[[1]]),
      beta = as.numeric(scenario_row$beta[[1]]),
      alpha_g = as.numeric(scenario_row$alpha_g[[1]]),
      lambda_g = as.numeric(scenario_row$lambda_g[[1]]),
      casebase_ratio = as.integer(scenario_row$casebase_ratio[[1]]),
      replicate_id = as.integer(replicate_id),
      replicate_seed = replicate_seed,
      risk_x_ref = as.numeric(scenario_row$risk_x_ref[[1]])
    ),
    beta_results = beta_results,
    risk_results = risk_results,
    runtime = list(
      elapsed_seconds = as.numeric(difftime(Sys.time(), start_time, units = "secs")),
      status = "ok"
    )
  )
}

save_sensitivity_misspec_replicate <- function(result) {
  ensure_dir(project_path(
    "results", "sensitivity_sims", "misspecification", "runs", result$meta$scenario_id
  ))
  validate_sensitivity_misspec_replicate_object(result)
  saveRDS(
    result,
    sensitivity_misspec_replicate_file(result$meta$scenario_id, result$meta$replicate_id)
  )
}

run_sensitivity_misspec_scenario <- function(scenario_row, replicates = 10L, n_cores = 1L) {
  scenario_id <- scenario_row$scenario_id[[1]]
  ensure_dir(project_path("results", "sensitivity_sims", "misspecification", "runs", scenario_id))
  covariates_df <- generate_misspec_covariates(scenario_row)
  replicate_ids <- seq_len(as.integer(replicates))

  runner <- function(replicate_id) {
    result <- run_sensitivity_misspec_replicate(
      scenario_row = scenario_row,
      replicate_id = replicate_id,
      covariates_df = covariates_df
    )
    save_sensitivity_misspec_replicate(result)
    invisible(result$meta$replicate_id)
  }

  if (as.integer(n_cores) > 1L && .Platform$OS.type != "windows") {
    parallel::mclapply(replicate_ids, runner, mc.cores = as.integer(n_cores))
  } else {
    lapply(replicate_ids, runner)
  }

  invisible(scenario_id)
}
