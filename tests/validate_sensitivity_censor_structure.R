source("R/utils.R")
source("R/sensitivity_censor_validation.R")

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 1L)

obj <- readRDS(args[[1]])
validate_sensitivity_censor_replicate_object(obj)

if (length(args) > 1L) {
  summary_obj <- readRDS(args[[2]])
  validate_sensitivity_censor_summary_df(
    summary_obj$beta_summary,
    expected_sensitivity_censor_summary_columns()
  )
  validate_sensitivity_censor_summary_df(
    summary_obj$censoring_summary,
    expected_sensitivity_censor_censoring_columns()
  )
}
