source("R/utils.R")
source("R/primary_config.R")
source("R/primary_validation.R")
source("R/primary_simulation_core.R")

compute_old_univariate_casebase_se <- function(fit) {
  unname(fit$cb_seR.scoreR)
}

compute_new_univariate_casebase_se <- function(fit) {
  covariance_result <- compute_weighted_casebase_jackknife_covariance(fit, target_terms = "x")
  unname(covariance_result$se[["x"]])
}

run_equivalence_check <- function(scenario_id = "norm5k", ratio = 200L, replicate_seeds = 1:10) {
  scenario_row <- get_primary_scenario(scenario_id)
  x_vector <- generate_covariate_vector(scenario_row)

  rows <- lapply(replicate_seeds, function(seed_value) {
    set.seed(as.integer(seed_value))
    datasets <- create_primary_data(
      n = as.integer(scenario_row$n[[1]]),
      x = x_vector,
      beta = as.numeric(scenario_row$beta[[1]]),
      event_scale = as.numeric(scenario_row$event_scale[[1]]),
      event_shape = as.numeric(scenario_row$event_shape[[1]]),
      cases_n = as.integer(scenario_row$cases_n[[1]]),
      controls_n = as.integer(scenario_row$controls_n[[1]])
    )

    fit <- casebaseweights::fitSmoothHazard(
      status ~ log(time) + x,
      data = datasets$sample_dataset,
      ratio = as.integer(ratio),
      wts = datasets$sample_dataset$wts
    )

    old_se <- compute_old_univariate_casebase_se(fit)
    new_se <- compute_new_univariate_casebase_se(fit)
    abs_diff <- abs(old_se - new_se)
    rel_diff <- abs_diff / new_se

    data.frame(
      scenario_id = scenario_id,
      ratio = as.integer(ratio),
      replicate_seed = as.integer(seed_value),
      old_se = old_se,
      new_se = new_se,
      abs_diff = abs_diff,
      rel_diff = rel_diff,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

results <- run_equivalence_check()
print(results)
cat(
  sprintf(
    "max_abs_diff=%.15g\nmax_rel_diff=%.15g\n",
    max(results$abs_diff),
    max(results$rel_diff)
  )
)
