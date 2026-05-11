source_repo_file("R", "utils.R")
source_repo_file("R", "primary_simulation_core.R")
source_repo_file("R", "sensitivity_censor_core.R")

sensitivity_censor_audit_dir <- function(...) {
  project_path("results", "sensitivity_sims", "nonuniform_censoring_audit", ...)
}

load_primary_normal_scenario <- function(n_value) {
  scenarios <- utils::read.csv(
    project_path("config", "primary_scenarios.csv"),
    stringsAsFactors = FALSE
  )
  row <- scenarios[scenarios$distribution == "normal" & scenarios$n == n_value, , drop = FALSE]
  if (nrow(row) != 1L) {
    stop("Expected one primary normal scenario for n = ", n_value, call. = FALSE)
  }
  row$ratios <- "100,200,500"
  row$x_seed <- 251L
  row
}

load_censor_scenario <- function(n_value) {
  scenarios <- utils::read.csv(
    project_path("config", "sensitivity_censor_scenarios.csv"),
    stringsAsFactors = FALSE
  )
  row <- scenarios[scenarios$N == n_value, , drop = FALSE]
  if (nrow(row) != 1L) {
    stop("Expected one censoring scenario for N = ", n_value, call. = FALSE)
  }
  row
}

compute_casebase_jackknife_audit <- function(fit, target_terms = "x") {
  model_matrix <- model.matrix(fit)
  event_values <- fit$data[[fit$eventVar]]
  fitted_values <- fit$fit
  weights <- fit$data$wts
  information_inverse <- summary(fit)$cov.unscaled

  dfbeta_moments <- (event_values - fitted_values) * model_matrix
  dfbeta_moments <- dfbeta_moments %*% information_inverse
  dfbeta_moments <- dfbeta_moments * weights
  cluster_influence <- rowsum(dfbeta_moments, group = fit$data$temp_id, reorder = FALSE)
  covariance_matrix <- crossprod(cluster_influence)
  covariance_matrix <- covariance_matrix[target_terms, target_terms, drop = FALSE]

  list(
    covariance_matrix = covariance_matrix,
    se = sqrt(diag(covariance_matrix))
  )
}

generate_normal_covariates_audit <- function(n_value, seed = 251L, mean = 0, sd = 1) {
  set.seed(seed)
  data.frame(
    id = seq_len(n_value),
    x = stats::rnorm(n_value, mean = mean, sd = sd),
    stringsAsFactors = FALSE
  )
}

create_primary_trace_data_audit <- function(n_value, replicate_seed, controls_n = 200L, cases_n = 200L) {
  scenario_row <- load_primary_normal_scenario(n_value)
  covariates_df <- generate_normal_covariates_audit(n_value, seed = as.integer(scenario_row$x_seed[[1]]))
  set.seed(as.integer(replicate_seed))

  true_time <- as.numeric(
    (-log(stats::runif(n_value)) / (exp(covariates_df$x * as.numeric(scenario_row$beta[[1]])) *
      as.numeric(scenario_row$event_scale[[1]])))^(1 / as.numeric(scenario_row$event_shape[[1]]))
  )

  reorder_index <- order(true_time)
  ordered <- covariates_df[reorder_index, , drop = FALSE]
  ordered$true_time <- true_time[reorder_index]
  tau <- ordered$true_time[[cases_n]]
  ordered$observed_time <- ordered$true_time
  ordered$observed_time[(cases_n + 1L):n_value] <- tau
  ordered$status <- c(rep(1L, cases_n), rep(0L, n_value - cases_n))

  cases_index <- which(ordered$status == 1L)
  eligible_controls <- which(ordered$status == 0L)
  controls_index <- sample(eligible_controls, size = controls_n, replace = FALSE)

  sample_dataset <- ordered[c(cases_index, controls_index), c("id", "observed_time", "status", "x"), drop = FALSE]
  names(sample_dataset)[names(sample_dataset) == "observed_time"] <- "time"
  sample_dataset$wts <- ifelse(sample_dataset$status == 0L, (n_value - cases_n) / controls_n, 1)

  full_dataset <- ordered[, c("id", "observed_time", "status", "x", "true_time"), drop = FALSE]
  names(full_dataset)[names(full_dataset) == "observed_time"] <- "time"

  cox_fit <- survival::coxph(
    survival::Surv(time, status) ~ x,
    data = sample_dataset,
    weights = sample_dataset$wts,
    robust = TRUE
  )
  cb_fit <- casebaseweights::fitSmoothHazard(
    status ~ log(time) + x,
    data = sample_dataset,
    ratio = 200L,
    wts = sample_dataset$wts
  )
  cb_cov <- compute_casebase_jackknife_audit(cb_fit, target_terms = "x")

  list(
    branch = "primary",
    meta = list(
      n = n_value,
      replicate_seed = replicate_seed,
      tau = tau,
      events_before_truncation = sum(full_dataset$true_time <= tau),
      observed_events = sum(full_dataset$status),
      eligible_control_pool_size = length(eligible_controls)
    ),
    covariates = covariates_df,
    full_dataset = full_dataset,
    sampled_control_ids = sample_dataset$id[sample_dataset$status == 0L],
    weighted_cox_dataset = sample_dataset,
    weighted_casebase_dataset = cb_fit$data,
    fits = list(
      weighted_cox = list(
        estimate = unname(coef(summary(cox_fit))["x", "coef"]),
        se = unname(coef(summary(cox_fit))["x", "robust se"])
      ),
      weighted_casebase = list(
        estimate = unname(summary(cb_fit)$coef["x", "Estimate"]),
        se = unname(cb_cov$se[["x"]])
      )
    )
  )
}

create_censor_trace_data_audit <- function(n_value, replicate_seed, controls_n = 200L, cases_n = 200L) {
  scenario_row <- load_censor_scenario(n_value)
  covariates_df <- generate_normal_covariates_audit(n_value, seed = as.integer(scenario_row$covariate_seed[[1]]))
  set.seed(as.integer(replicate_seed))

  true_time <- as.numeric(
    (-log(stats::runif(n_value)) / (exp(covariates_df$x * as.numeric(scenario_row$beta[[1]])) *
      as.numeric(scenario_row$event_scale[[1]])))^(1 / as.numeric(scenario_row$event_shape[[1]]))
  )
  censor_time <- stats::rexp(n_value, rate = as.numeric(scenario_row$lambda_c[[1]]))
  observed_event_mask <- true_time <= censor_time
  tau <- sort(true_time[observed_event_mask])[cases_n]
  observed_time <- pmin(true_time, censor_time, tau)
  status <- as.integer(true_time <= censor_time & true_time <= tau)

  full_dataset <- data.frame(
    id = covariates_df$id,
    x = covariates_df$x,
    true_time = true_time,
    censor_time = censor_time,
    time = observed_time,
    status = status,
    stringsAsFactors = FALSE
  )

  cases_index <- which(full_dataset$status == 1L)
  eligible_controls <- which(full_dataset$status == 0L)
  controls_index <- sample(eligible_controls, size = controls_n, replace = FALSE)
  sample_dataset <- full_dataset[c(cases_index, controls_index), c("id", "time", "status", "x"), drop = FALSE]
  sample_dataset$wts <- ifelse(sample_dataset$status == 0L, (n_value - cases_n) / controls_n, 1)

  cox_fit <- survival::coxph(
    survival::Surv(time, status) ~ x,
    data = sample_dataset,
    weights = sample_dataset$wts,
    robust = TRUE
  )
  cb_fit <- casebaseweights::fitSmoothHazard(
    status ~ log(time) + x,
    data = sample_dataset,
    ratio = 200L,
    wts = sample_dataset$wts
  )
  cb_cov <- compute_casebase_jackknife_audit(cb_fit, target_terms = "x")

  list(
    branch = "scenario3",
    meta = list(
      n = n_value,
      replicate_seed = replicate_seed,
      lambda_c = as.numeric(scenario_row$lambda_c[[1]]),
      tau = tau,
      events_before_censoring = sum(observed_event_mask),
      observed_events = sum(status),
      eligible_control_pool_size = length(eligible_controls),
      censored_before_tau = sum(censor_time < true_time & censor_time < tau),
      censoring_prop = mean(censor_time < true_time & censor_time < tau)
    ),
    covariates = covariates_df,
    full_dataset = full_dataset,
    sampled_control_ids = sample_dataset$id[sample_dataset$status == 0L],
    weighted_cox_dataset = sample_dataset,
    weighted_casebase_dataset = cb_fit$data,
    fits = list(
      weighted_cox = list(
        estimate = unname(coef(summary(cox_fit))["x", "coef"]),
        se = unname(coef(summary(cox_fit))["x", "robust se"])
      ),
      weighted_casebase = list(
        estimate = unname(summary(cb_fit)$coef["x", "Estimate"]),
        se = unname(cb_cov$se[["x"]])
      )
    )
  )
}

summarize_diagnostic_results <- function(results_df, n_reps) {
  groups <- split(results_df, interaction(results_df$diagnostic, results_df$N, results_df$method, drop = TRUE))
  out <- do.call(rbind, lapply(groups, function(group_df) {
    success_df <- group_df[group_df$success & is.finite(group_df$estimate) & is.finite(group_df$se), , drop = FALSE]
    n_success <- nrow(success_df)
    n_fail <- n_reps - n_success
    if (n_success == 0L) {
      stats <- c(mean_coef = NA_real_, bias = NA_real_, mean_se = NA_real_, emp_se = NA_real_, coverage = NA_real_)
    } else {
      stats <- c(
        mean_coef = mean(success_df$estimate),
        bias = mean(success_df$estimate - success_df$true_value),
        mean_se = sqrt(mean(success_df$se^2)),
        emp_se = stats::sd(success_df$estimate),
        coverage = mean(
          success_df$estimate - 1.96 * success_df$se <= success_df$true_value &
            success_df$estimate + 1.96 * success_df$se >= success_df$true_value
        )
      )
    }
    data.frame(
      diagnostic = group_df$diagnostic[[1]],
      N = group_df$N[[1]],
      method = group_df$method[[1]],
      true_value = group_df$true_value[[1]],
      mean_coef = stats[["mean_coef"]],
      bias = stats[["bias"]],
      mean_se = stats[["mean_se"]],
      emp_se = stats[["emp_se"]],
      coverage = stats[["coverage"]],
      n_reps_requested = n_reps,
      n_success = n_success,
      n_fail = n_fail,
      stringsAsFactors = FALSE
    )
  }))
  rownames(out) <- NULL
  out[order(out$diagnostic, out$N, out$method), , drop = FALSE]
}

fit_weighted_methods_audit <- function(sample_dataset, true_value, casebase_ratio = 200L) {
  cox_capture <- capture_warnings(
    survival::coxph(
      survival::Surv(time, status) ~ x,
      data = sample_dataset,
      weights = sample_dataset$wts,
      robust = TRUE
    )
  )
  cb_capture <- capture_warnings(
    casebaseweights::fitSmoothHazard(
      status ~ log(time) + x,
      data = sample_dataset,
      ratio = casebase_ratio,
      wts = sample_dataset$wts
    )
  )

  cox_fit <- cox_capture$value
  cox_warning_fail <- sensitivity_censor_warning_is_failure(cox_capture$warnings)
  cox_est <- unname(coef(summary(cox_fit))["x", "coef"])
  cox_se <- unname(coef(summary(cox_fit))["x", "robust se"])
  cox_reason <- resolve_sensitivity_censor_failure_reason(NA, cox_warning_fail, cox_est, cox_se)

  cb_fit <- cb_capture$value
  cb_cov_capture <- tryCatch(
    compute_casebase_jackknife_audit(cb_fit, target_terms = "x"),
    error = function(e) e
  )
  if (inherits(cb_cov_capture, "error")) {
    cb_est <- NA_real_
    cb_se <- NA_real_
    cb_reason <- "variance_error"
  } else {
    cb_est <- unname(summary(cb_fit)$coef["x", "Estimate"])
    cb_se <- unname(cb_cov_capture$se[["x"]])
    cb_reason <- resolve_sensitivity_censor_failure_reason(
      converged_flag = cb_fit$glm$conv %||% NA,
      failure_warning = sensitivity_censor_warning_is_failure(cb_capture$warnings),
      estimate = cb_est,
      se = cb_se
    )
  }

  data.frame(
    method = c("weighted_cox", "weighted_casebase"),
    true_value = true_value,
    estimate = c(cox_est, cb_est),
    se = c(cox_se, cb_se),
    success = c(is.na(cox_reason), is.na(cb_reason)),
    failure_reason = c(cox_reason, cb_reason),
    warning_count = c(length(cox_capture$warnings), length(cb_capture$warnings)),
    warnings = c(
      paste(unique(cox_capture$warnings), collapse = " | "),
      paste(unique(cb_capture$warnings), collapse = " | ")
    ),
    stringsAsFactors = FALSE
  )
}

fit_ordinary_cox_audit <- function(dataset, true_value) {
  fit_capture <- capture_warnings(
    survival::coxph(survival::Surv(time, status) ~ x, data = dataset)
  )
  fit <- fit_capture$value
  est <- unname(coef(summary(fit))["x", "coef"])
  se <- unname(coef(summary(fit))["x", "se(coef)"])
  reason <- resolve_sensitivity_censor_failure_reason(NA, sensitivity_censor_warning_is_failure(fit_capture$warnings), est, se)

  data.frame(
    method = "ordinary_cox",
    true_value = true_value,
    estimate = est,
    se = se,
    success = is.na(reason),
    failure_reason = reason,
    warning_count = length(fit_capture$warnings),
    warnings = paste(unique(fit_capture$warnings), collapse = " | "),
    stringsAsFactors = FALSE
  )
}

run_censor_audit_diagnostic_set <- function(n_value, n_reps = 100L) {
  primary_row <- load_primary_normal_scenario(n_value)
  censor_row <- load_censor_scenario(n_value)
  covariates_df <- generate_normal_covariates_audit(n_value, seed = 251L)

  one_rep <- function(replicate_id) {
    seed <- 900000L + n_value + replicate_id
    beta <- as.numeric(primary_row$beta[[1]])
    event_scale <- as.numeric(primary_row$event_scale[[1]])
    event_shape <- as.numeric(primary_row$event_shape[[1]])
    lambda_c <- as.numeric(censor_row$lambda_c[[1]])

    set.seed(seed)
    true_time <- as.numeric(
      (-log(stats::runif(n_value)) / (exp(covariates_df$x * beta) * event_scale))^(1 / event_shape)
    )
    censor_time <- stats::rexp(n_value, rate = lambda_c)

    diag1_df <- data.frame(time = true_time, status = 1L, x = covariates_df$x, stringsAsFactors = FALSE)

    diag2_df <- data.frame(
      time = pmin(true_time, censor_time),
      status = as.integer(true_time <= censor_time),
      x = covariates_df$x,
      stringsAsFactors = FALSE
    )

    primary_trace <- create_primary_trace_data_audit(n_value, replicate_seed = seed)
    censor_trace <- create_censor_trace_data_audit(n_value, replicate_seed = seed)

    tau_alt <- sort(true_time)[200L]
    alt_full <- data.frame(
      id = covariates_df$id,
      x = covariates_df$x,
      time = pmin(true_time, censor_time, tau_alt),
      status = as.integer(true_time <= censor_time & true_time <= tau_alt),
      stringsAsFactors = FALSE
    )
    alt_cases <- which(alt_full$status == 1L)
    alt_controls <- sample(which(alt_full$status == 0L), size = 200L, replace = FALSE)
    alt_sample <- alt_full[c(c(alt_cases, alt_controls)), c("id", "time", "status", "x"), drop = FALSE]
    alt_sample$wts <- ifelse(alt_sample$status == 0L, (n_value - sum(alt_full$status == 1L)) / 200L, 1)

    out1 <- fit_ordinary_cox_audit(diag1_df, true_value = beta)
    out1$diagnostic <- "diag1_full_no_censor_no_two_phase"
    out1$N <- n_value
    out1$replicate_id <- replicate_id

    out2 <- fit_ordinary_cox_audit(diag2_df, true_value = beta)
    out2$diagnostic <- "diag2_full_independent_censor_no_two_phase"
    out2$N <- n_value
    out2$replicate_id <- replicate_id

    out3 <- fit_weighted_methods_audit(primary_trace$weighted_cox_dataset, true_value = beta)
    out3$diagnostic <- "diag3_two_phase_no_censor"
    out3$N <- n_value
    out3$replicate_id <- replicate_id

    out4 <- fit_weighted_methods_audit(censor_trace$weighted_cox_dataset, true_value = beta)
    out4$diagnostic <- "diag4_two_phase_independent_censor"
    out4$N <- n_value
    out4$replicate_id <- replicate_id

    out5 <- fit_weighted_methods_audit(alt_sample, true_value = beta)
    out5$diagnostic <- "diag5_tau_before_censor_diagnostic"
    out5$N <- n_value
    out5$replicate_id <- replicate_id

    rbind(out1, out2, out3, out4, out5)
  }

  results <- do.call(rbind, lapply(seq_len(n_reps), one_rep))
  rownames(results) <- NULL
  list(
    replicate_results = results,
    summary = summarize_diagnostic_results(results, n_reps = n_reps)
  )
}
