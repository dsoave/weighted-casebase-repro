generate_covariate_vector <- function(scenario_row, seed = as.integer(scenario_row$x_seed[[1]])) {
  set.seed(seed)

  distribution <- scenario_row$distribution[[1]]
  n <- as.integer(scenario_row$n[[1]])
  x_param1 <- as.numeric(scenario_row$x_param1[[1]])
  x_param2 <- as.numeric(scenario_row$x_param2[[1]])

  switch(
    distribution,
    binary = stats::rbinom(n, 1, x_param1),
    normal = stats::rnorm(n, mean = x_param1, sd = x_param2),
    lognormal = stats::rlnorm(n, meanlog = x_param1, sdlog = x_param2),
    stop("Unsupported distribution: ", distribution, call. = FALSE)
  )
}

create_primary_data <- function(n, x, beta, event_scale, event_shape, cases_n = 200L, controls_n = 200L) {
  true_time <- as.numeric(
    (-log(stats::runif(n)) / (exp(x * beta) * event_scale))^(1 / event_shape)
  )

  reorder_index <- order(true_time)
  x <- x[reorder_index]
  true_time <- true_time[reorder_index]
  true_time[(cases_n + 1L):n] <- true_time[cases_n]
  status <- c(rep(1, cases_n), rep(0, n - cases_n))

  full_dataset <- data.frame(
    time = true_time,
    x = x,
    status = status,
    stringsAsFactors = FALSE
  )

  cases_index <- which(status == 1)
  controls_index <- sample(which(status == 0), size = controls_n, replace = FALSE)
  sample_dataset <- data.frame(
    time = true_time[c(cases_index, controls_index)],
    x = x[c(cases_index, controls_index)],
    status = status[c(cases_index, controls_index)],
    stringsAsFactors = FALSE
  )

  sample_dataset$wts <- ifelse(
    sample_dataset$status == 0,
    (n - sum(sample_dataset$status == 1)) / sum(sample_dataset$status == 0),
    1
  )

  list(
    full_dataset = full_dataset,
    sample_dataset = sample_dataset
  )
}

extract_casebase_coef_se <- function(model_summary, coefficient_row = 3L) {
  c(
    coef = unname(model_summary$coef[coefficient_row, 1]),
    se = unname(model_summary$coef[coefficient_row, 2])
  )
}

fit_primary_models <- function(full_dataset, sample_dataset, ratios) {
  full_cox <- survival::coxph(survival::Surv(time, status) ~ x, data = full_dataset)
  naive_cox <- survival::coxph(survival::Surv(time, status) ~ x, data = sample_dataset)
  robust_cox <- survival::coxph(
    survival::Surv(time, status) ~ x,
    data = sample_dataset,
    weights = sample_dataset$wts,
    robust = TRUE
  )

  output <- list(
    cox_coef_full = unname(stats::coef(summary(full_cox))[1]),
    cox_se_full = unname(stats::coef(summary(full_cox))[3]),
    cox_coef_naive = unname(stats::coef(summary(naive_cox))[1]),
    cox_se_naive = unname(stats::coef(summary(naive_cox))[3]),
    cox_coef_robust = unname(stats::coef(summary(robust_cox))[1]),
    cox_se_robust = unname(stats::coef(summary(robust_cox))[4])
  )

  for (ratio_i in ratios) {
    full_cb <- casebase::fitSmoothHazard(
      status ~ log(time) + x,
      data = full_dataset,
      ratio = ratio_i
    )
    naive_cb <- casebase::fitSmoothHazard(
      status ~ log(time) + x,
      data = sample_dataset,
      ratio = ratio_i
    )
    robust_cb <- casebaseweights::fitSmoothHazard(
      status ~ log(time) + x,
      data = sample_dataset,
      ratio = ratio_i,
      wts = sample_dataset$wts
    )

    full_cb_stats <- extract_casebase_coef_se(summary(full_cb))
    naive_cb_stats <- extract_casebase_coef_se(summary(naive_cb))
    robust_cb_covariance <- compute_weighted_casebase_jackknife_covariance(
      robust_cb,
      target_terms = "x"
    )

    prefix <- paste0("cb_r", ratio_i)
    output[[paste0(prefix, "_coef_full")]] <- full_cb_stats[["coef"]]
    output[[paste0(prefix, "_se_full")]] <- full_cb_stats[["se"]]
    output[[paste0(prefix, "_coef_naive")]] <- naive_cb_stats[["coef"]]
    output[[paste0(prefix, "_se_naive")]] <- naive_cb_stats[["se"]]
    output[[paste0(prefix, "_coef_robust")]] <- unname(summary(robust_cb)$coef[3, 1])
    output[[paste0(prefix, "_se_robust")]] <- unname(robust_cb_covariance$se[["x"]])
  }

  out <- as.data.frame(output, stringsAsFactors = FALSE)
  validate_primary_estimates_df(out)
  out
}

run_primary_replicate <- function(scenario_row, replicate_id, x_vector) {
  scenario <- scenario_row$scenario_id[[1]]
  ratios <- scenario_row$ratios[[1]]

  datasets <- create_primary_data(
    n = as.integer(scenario_row$n[[1]]),
    x = x_vector,
    beta = as.numeric(scenario_row$beta[[1]]),
    event_scale = as.numeric(scenario_row$event_scale[[1]]),
    event_shape = as.numeric(scenario_row$event_shape[[1]]),
    cases_n = as.integer(scenario_row$cases_n[[1]]),
    controls_n = as.integer(scenario_row$controls_n[[1]])
  )

  start_time <- Sys.time()
  fit_capture <- capture_warnings(
    fit_primary_models(
      full_dataset = datasets$full_dataset,
      sample_dataset = datasets$sample_dataset,
      ratios = ratios
    )
  )
  elapsed_seconds <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

  list(
    meta = list(
      scenario_id = scenario,
      table_id = scenario_row$table_id[[1]],
      distribution = scenario_row$distribution[[1]],
      n = as.integer(scenario_row$n[[1]]),
      beta = as.numeric(scenario_row$beta[[1]]),
      event_scale = as.numeric(scenario_row$event_scale[[1]]),
      event_shape = as.numeric(scenario_row$event_shape[[1]]),
      replicate_id = as.integer(replicate_id),
      seed = as.integer(scenario_row$x_seed[[1]]),
      ratios = ratios
    ),
    estimates = fit_capture$value,
    runtime = list(
      warnings = fit_capture$warnings,
      elapsed_seconds = elapsed_seconds,
      status = "ok"
    )
  )
}

save_primary_replicate <- function(result) {
  scenario_dir <- project_path("results", "primary_sims", "runs", result$meta$scenario_id)
  ensure_dir(scenario_dir)
  validate_primary_replicate_object(result)
  saveRDS(result, replicate_file(result$meta$scenario_id, result$meta$replicate_id))
}

run_primary_scenario <- function(scenario_row, replicates = 1000L, n_cores = 1L) {
  scenario_id <- scenario_row$scenario_id[[1]]
  ensure_dir(project_path("results", "primary_sims", "runs", scenario_id))
  x_vector <- generate_covariate_vector(scenario_row)

  replicate_ids <- seq_len(as.integer(replicates))

  runner <- function(replicate_id) {
    result <- run_primary_replicate(scenario_row, replicate_id, x_vector = x_vector)
    save_primary_replicate(result)
    invisible(result$meta$replicate_id)
  }

  if (as.integer(n_cores) > 1L && .Platform$OS.type != "windows") {
    parallel::mclapply(replicate_ids, runner, mc.cores = as.integer(n_cores))
  } else {
    lapply(replicate_ids, runner)
  }

  invisible(scenario_id)
}
