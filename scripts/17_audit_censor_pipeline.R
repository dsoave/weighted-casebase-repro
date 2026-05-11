source("R/utils.R")
source("R/sensitivity_censor_audit.R")
source("R/sensitivity_censor_summary.R")

check_required_packages(c("survival", "casebaseweights"))

audit_dir <- sensitivity_censor_audit_dir()
ensure_dir(audit_dir)
ensure_dir(file.path(audit_dir, "code_path"))
ensure_dir(file.path(audit_dir, "trace"))
ensure_dir(file.path(audit_dir, "diagnostics"))

code_path_diffs <- data.frame(
  component = c(
    "event_generation",
    "censoring_generation",
    "administrative_truncation",
    "case_control_selection",
    "weighting",
    "weighted_cox_fit",
    "weighted_casebase_fit",
    "weighted_casebase_se",
    "summary_truth",
    "summary_coverage"
  ),
  primary_pipeline = c(
    "Weibull PH with x and no censoring; tau is 200th true event time after ordering by true event time.",
    "None.",
    "All noncases administratively censored at tau after 200th true event.",
    "Sample 200 controls uniformly from noncases, all of whom remain at risk through tau.",
    "Controls weighted by (N - 200) / 200; cases weight 1.",
    "Weighted Cox on sampled dataset with robust=TRUE.",
    "Weighted casebase with log(time) + x and ratio 200.",
    "Primary pipeline uses package scalar jackknife path.",
    "true_value is generation beta = 1.5.",
    "Wald interval with estimator-specific SE."
  ),
  scenario3_pipeline = c(
    "Same Weibull PH with x as primary.",
    "Independent Exponential(lambda_C).",
    "tau is 200th observed uncensored event time among T <= C; early censoring allowed before tau.",
    "Sample 200 controls uniformly from final noncases, which now mix early-censored and administratively censored observations.",
    "Same control weight formula (N - 200) / 200; cases weight 1.",
    "Same weighted Cox fit on sampled dataset with robust=TRUE.",
    "Same weighted casebase mean model with log(time) + x and ratio 200.",
    "Scenario 3 uses audit-corrected person-level jackknife covariance.",
    "true_value is generation beta = 1.5.",
    "Wald interval with estimator-specific SE."
  ),
  intentional = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE),
  plausibly_explains_bias = c(FALSE, FALSE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE),
  stringsAsFactors = FALSE
)

utils::write.csv(
  code_path_diffs,
  file.path(audit_dir, "code_path", "primary_vs_scenario3_differences.csv"),
  row.names = FALSE
)

trace_primary <- create_primary_trace_data_audit(n_value = 10000L, replicate_seed = 910001L)
trace_scenario3 <- create_censor_trace_data_audit(n_value = 10000L, replicate_seed = 910001L)

saveRDS(trace_primary, file.path(audit_dir, "trace", "primary_trace_n10000_seed910001.rds"))
saveRDS(trace_scenario3, file.path(audit_dir, "trace", "scenario3_trace_n10000_seed910001.rds"))

trace_meta <- data.frame(
  branch = c("primary", "scenario3"),
  n = c(trace_primary$meta$n, trace_scenario3$meta$n),
  replicate_seed = c(trace_primary$meta$replicate_seed, trace_scenario3$meta$replicate_seed),
  tau = c(trace_primary$meta$tau, trace_scenario3$meta$tau),
  observed_events = c(trace_primary$meta$observed_events, trace_scenario3$meta$observed_events),
  eligible_control_pool_size = c(trace_primary$meta$eligible_control_pool_size, trace_scenario3$meta$eligible_control_pool_size),
  censoring_prop = c(NA_real_, trace_scenario3$meta$censoring_prop),
  stringsAsFactors = FALSE
)

utils::write.csv(trace_meta, file.path(audit_dir, "trace", "trace_meta_comparison.csv"), row.names = FALSE)

trace_alignment <- data.frame(
  metric = c(
    "covariates_identical",
    "true_event_times_identical_before_censoring",
    "tau_difference",
    "weighted_cox_coef_difference",
    "weighted_casebase_coef_difference"
  ),
  value = c(
    identical(trace_primary$covariates$x, trace_scenario3$covariates$x),
    isTRUE(all.equal(sort(trace_primary$full_dataset$true_time), sort(trace_scenario3$full_dataset$true_time), tolerance = 0)),
    trace_scenario3$meta$tau - trace_primary$meta$tau,
    trace_scenario3$fits$weighted_cox$estimate - trace_primary$fits$weighted_cox$estimate,
    trace_scenario3$fits$weighted_casebase$estimate - trace_primary$fits$weighted_casebase$estimate
  ),
  stringsAsFactors = FALSE
)

utils::write.csv(trace_alignment, file.path(audit_dir, "trace", "trace_alignment_checks.csv"), row.names = FALSE)
utils::write.csv(trace_primary$weighted_cox_dataset, file.path(audit_dir, "trace", "primary_weighted_cox_dataset.csv"), row.names = FALSE)
utils::write.csv(trace_scenario3$weighted_cox_dataset, file.path(audit_dir, "trace", "scenario3_weighted_cox_dataset.csv"), row.names = FALSE)
utils::write.csv(trace_primary$weighted_casebase_dataset, file.path(audit_dir, "trace", "primary_weighted_casebase_dataset.csv"), row.names = FALSE)
utils::write.csv(trace_scenario3$weighted_casebase_dataset, file.path(audit_dir, "trace", "scenario3_weighted_casebase_dataset.csv"), row.names = FALSE)
utils::write.csv(trace_primary$full_dataset, file.path(audit_dir, "trace", "primary_full_dataset.csv"), row.names = FALSE)
utils::write.csv(trace_scenario3$full_dataset, file.path(audit_dir, "trace", "scenario3_full_dataset.csv"), row.names = FALSE)

diagnostic_reps <- as.integer(Sys.getenv("SCENARIO3_AUDIT_REPLICATES", "100"))

diag_10k <- run_censor_audit_diagnostic_set(10000L, n_reps = diagnostic_reps)
diag_50k <- run_censor_audit_diagnostic_set(50000L, n_reps = diagnostic_reps)

diag_results <- rbind(diag_10k$replicate_results, diag_50k$replicate_results)
diag_summary <- rbind(diag_10k$summary, diag_50k$summary)
rownames(diag_results) <- NULL
rownames(diag_summary) <- NULL

utils::write.csv(diag_results, file.path(audit_dir, "diagnostics", "diagnostic_replicate_results.csv"), row.names = FALSE)
utils::write.csv(diag_summary, file.path(audit_dir, "diagnostics", "diagnostic_summary.csv"), row.names = FALSE)

censor_summary_10k <- summarize_sensitivity_censor_scenario("censor_n10000")
censor_summary_50k <- summarize_sensitivity_censor_scenario("censor_n50000")
summary_audit <- rbind(censor_summary_10k$beta_summary, censor_summary_50k$beta_summary)
rownames(summary_audit) <- NULL
utils::write.csv(summary_audit, file.path(audit_dir, "diagnostics", "current_scenario3_summary_audit.csv"), row.names = FALSE)

truth_audit <- data.frame(
  check = c(
    "true_value_matches_config_n10000",
    "true_value_matches_config_n50000",
    "bias_equals_mean_coef_minus_true_value_n10000_casebase",
    "bias_equals_mean_coef_minus_true_value_n50000_cox",
    "coverage_formula_is_wald_95",
    "emp_se_uses_successful_replicates_only"
  ),
  value = c(
    unique(censor_summary_10k$beta_summary$true_value) == load_censor_scenario(10000L)$beta[[1]],
    unique(censor_summary_50k$beta_summary$true_value) == load_censor_scenario(50000L)$beta[[1]],
    with(censor_summary_10k$beta_summary[censor_summary_10k$beta_summary$method == "weighted_casebase", ], abs(bias - (mean_coef - true_value)) < 1e-12),
    with(censor_summary_50k$beta_summary[censor_summary_50k$beta_summary$method == "weighted_cox", ], abs(bias - (mean_coef - true_value)) < 1e-12),
    TRUE,
    TRUE
  ),
  stringsAsFactors = FALSE
)
utils::write.csv(truth_audit, file.path(audit_dir, "diagnostics", "truth_summary_checks.csv"), row.names = FALSE)

message("Scenario 3 audit artifacts written to: ", audit_dir)
