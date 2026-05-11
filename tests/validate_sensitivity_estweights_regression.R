source("R/utils.R")
source("R/primary_validation.R")
source("R/primary_simulation_core.R")
source("R/sensitivity_estweights_config.R")
source("R/sensitivity_estweights_validation.R")
source("R/sensitivity_estweights_core.R")

scenario_row <- load_sensitivity_estweights_scenarios()
scenario_row <- scenario_row[scenario_row$scenario_id == "estweights_binary_n10000", , drop = FALSE]
covariates_df <- generate_sensitivity_estweights_covariates(scenario_row)

check_single_replicate_alignment <- function() {
  replicate_seed <- as.integer(scenario_row$replicate_seed_base[[1]]) + 1L
  data_obj <- create_sensitivity_estweights_two_phase_data(scenario_row, covariates_df, replicate_seed)
  sample_dataset <- data_obj$sample_dataset

  set.seed(replicate_seed)
  n <- nrow(covariates_df)
  true_time <- as.numeric(
    (-log(stats::runif(n)) / (exp(covariates_df$x * scenario_row$beta[[1]]) * scenario_row$event_scale[[1]]))^(1 / scenario_row$event_shape[[1]])
  )
  reorder_index <- order(true_time)
  covariates_sorted <- covariates_df[reorder_index, , drop = FALSE]
  true_time <- true_time[reorder_index]
  tau <- true_time[scenario_row$cases_n[[1]]]
  full_dataset <- data.frame(
    time = c(true_time[1:scenario_row$cases_n[[1]]], rep(tau, n - scenario_row$cases_n[[1]])),
    status = c(rep(1L, scenario_row$cases_n[[1]]), rep(0L, n - scenario_row$cases_n[[1]])),
    x = covariates_sorted$x,
    z = covariates_sorted$z,
    stringsAsFactors = FALSE
  )

  noncases_df <- full_dataset[full_dataset$status == 0L, "z", drop = FALSE]
  alpha0 <- calibrate_logistic_intercept(
    linear_term = as.numeric(scenario_row$alpha1_z_to_sampling[[1]]) * noncases_df$z,
    target_mean = as.numeric(scenario_row$controls_target[[1]]) / nrow(noncases_df)
  )
  true_inclusion_prob <- stats::plogis(alpha0 + as.numeric(scenario_row$alpha1_z_to_sampling[[1]]) * noncases_df$z)
  sampled <- stats::rbinom(nrow(noncases_df), size = 1L, prob = true_inclusion_prob)
  expected_sampled_prob <- true_inclusion_prob[sampled == 1L]

  first_control_row <- which(sample_dataset$status == 0L)[1]
  if (!isTRUE(all.equal(sample_dataset$known_prob[[first_control_row]], expected_sampled_prob[[1]], tolerance = 1e-12))) {
    stop("First sampled control does not have the correct known inclusion probability.", call. = FALSE)
  }

  invisible(TRUE)
}

check_weighted_balance <- function(reps = 25L) {
  rows <- lapply(seq_len(reps), function(i) {
    replicate_seed <- as.integer(scenario_row$replicate_seed_base[[1]]) + i
    set.seed(replicate_seed)
    n <- nrow(covariates_df)
    true_time <- as.numeric(
      (-log(stats::runif(n)) / (exp(covariates_df$x * scenario_row$beta[[1]]) * scenario_row$event_scale[[1]]))^(1 / scenario_row$event_shape[[1]])
    )
    reorder_index <- order(true_time)
    covariates_sorted <- covariates_df[reorder_index, , drop = FALSE]
    true_time <- true_time[reorder_index]
    tau <- true_time[scenario_row$cases_n[[1]]]
    full_dataset <- data.frame(
      time = c(true_time[1:scenario_row$cases_n[[1]]], rep(tau, n - scenario_row$cases_n[[1]])),
      status = c(rep(1L, scenario_row$cases_n[[1]]), rep(0L, n - scenario_row$cases_n[[1]])),
      x = covariates_sorted$x,
      z = covariates_sorted$z,
      stringsAsFactors = FALSE
    )
    data_obj <- create_sensitivity_estweights_two_phase_data(scenario_row, covariates_df, replicate_seed)
    sample_dataset <- data_obj$sample_dataset
    full_noncases <- full_dataset[full_dataset$status == 0L, , drop = FALSE]
    sample_controls <- sample_dataset[sample_dataset$status == 0L, , drop = FALSE]

    data.frame(
      full_x = mean(full_noncases$x),
      weighted_x = stats::weighted.mean(sample_controls$x, sample_controls$wts_known),
      full_z = mean(full_noncases$z),
      weighted_z = stats::weighted.mean(sample_controls$z, sample_controls$wts_known)
    )
  })

  balance_df <- do.call(rbind, rows)
  if (abs(mean(balance_df$weighted_x - balance_df$full_x)) > 0.03) {
    stop("Known-weight sampled controls do not recover the full noncase mean of X.", call. = FALSE)
  }
  if (abs(mean(balance_df$weighted_z - balance_df$full_z)) > 0.03) {
    stop("Known-weight sampled controls do not recover the full noncase mean of Z.", call. = FALSE)
  }

  invisible(TRUE)
}

check_alpha1_zero_degeneracy <- function(reps = 40L) {
  degenerate_row <- scenario_row
  degenerate_row$alpha1_z_to_sampling <- 0
  degenerate_covariates <- generate_sensitivity_estweights_covariates(degenerate_row)

  est_rows <- lapply(seq_len(reps), function(i) {
    replicate_seed <- as.integer(degenerate_row$replicate_seed_base[[1]]) + i
    data_obj <- create_sensitivity_estweights_two_phase_data(degenerate_row, degenerate_covariates, replicate_seed)
    sample_dataset <- data_obj$sample_dataset

    cox_fit <- survival::coxph(
      survival::Surv(time, status) ~ x,
      data = sample_dataset,
      weights = sample_dataset$wts_known,
      robust = TRUE
    )
    cb_fit <- casebaseweights::fitSmoothHazard(
      status ~ log(time) + x,
      data = transform(sample_dataset, wts = sample_dataset$wts_known),
      ratio = as.integer(degenerate_row$casebase_ratio[[1]]),
      wts = sample_dataset$wts_known
    )

    data.frame(
      cox = unname(summary(cox_fit)$coef["x", "coef"]),
      cb = unname(summary(cb_fit)$coef["x", "Estimate"])
    )
  })
  est_df <- do.call(rbind, est_rows)

  primary_row <- utils::read.csv(project_path("config", "primary_scenarios.csv"), stringsAsFactors = FALSE)
  primary_row <- primary_row[primary_row$scenario_id == "bin10k", , drop = FALSE]
  x_vector <- generate_covariate_vector(transform(primary_row, x_seed = degenerate_row$covariate_seed[[1]]))

  primary_rows <- lapply(seq_len(reps), function(i) {
    set.seed(as.integer(degenerate_row$replicate_seed_base[[1]]) + i)
    datasets <- create_primary_data(
      n = as.integer(primary_row$n[[1]]),
      x = x_vector,
      beta = as.numeric(primary_row$beta[[1]]),
      event_scale = as.numeric(primary_row$event_scale[[1]]),
      event_shape = as.numeric(primary_row$event_shape[[1]]),
      cases_n = as.integer(primary_row$cases_n[[1]]),
      controls_n = as.integer(primary_row$controls_n[[1]])
    )
    fit <- fit_primary_models(datasets$full_dataset, datasets$sample_dataset, ratios = c(100, 200, 500))
    data.frame(
      cox = fit$cox_coef_robust[[1]],
      cb = fit$cb_r200_coef_robust[[1]]
    )
  })
  primary_df <- do.call(rbind, primary_rows)

  if (abs(mean(est_df$cox) - mean(primary_df$cox)) > 0.05) {
    stop("Alpha1 = 0 degeneracy does not match the primary weighted Cox behavior.", call. = FALSE)
  }
  if (abs(mean(est_df$cb) - mean(primary_df$cb)) > 0.05) {
    stop("Alpha1 = 0 degeneracy does not match the primary weighted casebase behavior.", call. = FALSE)
  }

  invisible(TRUE)
}

check_single_replicate_alignment()
check_weighted_balance()
check_alpha1_zero_degeneracy()

message("Estimated-weights regression validation passed.")
