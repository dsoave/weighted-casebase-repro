build_sensitivity_misspec_beta_latex_table <- function(summary_df, scenario_id) {
  scenario_row <- get_sensitivity_misspec_scenario(scenario_id)
  n_value <- as.integer(scenario_row$N[[1]])

  formatted <- summary_df
  formatted$true_value <- sprintf("%.2f", formatted$true_value)
  formatted$mean_coef <- ifelse(is.na(formatted$mean_coef), "NA", sprintf("%.3f", formatted$mean_coef))
  formatted$bias <- ifelse(is.na(formatted$bias), "NA", sprintf("%.3f", formatted$bias))
  formatted$mean_se <- ifelse(is.na(formatted$mean_se), "NA", sprintf("%.3f", formatted$mean_se))
  formatted$emp_se <- ifelse(is.na(formatted$emp_se), "NA", sprintf("%.3f", formatted$emp_se))
  formatted$coverage <- ifelse(is.na(formatted$coverage), "NA", sprintf("%.3f", formatted$coverage))
  formatted$fail_rate <- sprintf("%.3f", formatted$fail_rate)
  formatted$method_label <- c(
    weighted_casebase_spline = "Weighted casebase spline",
    weighted_casebase_weibull = "Weighted casebase Weibull",
    weighted_cox = "Weighted Cox"
  )[formatted$method]

  c(
    "\\begin{table}[htbp]",
    "\\centering",
    paste0(
      "\\caption{Binary baseline hazard misspecification sensitivity results for $\\beta$, $N = ",
      format(n_value, big.mark = ","),
      "$. Target covariate $X \\sim \\mathrm{Bernoulli}(0.3)$. Event times follow a Gompertz proportional hazards model. Coef: mean coefficient estimate. EmpSE: empirical standard error. Mean SE: root mean squared estimated standard error.}"
    ),
    paste0("\\label{tab:", scenario_id, "_misspec_beta}"),
    "\\begin{tabular}{l|c|c|c|c|c|c|c}",
    "\\toprule",
    "Method & True & Mean coef & Bias & Mean SE & EmpSE & Coverage & Fail rate\\\\",
    "\\midrule",
    apply(formatted, 1, function(row) {
      paste0(
        row[["method_label"]], " & ",
        row[["true_value"]], " & ",
        row[["mean_coef"]], " & ",
        row[["bias"]], " & ",
        row[["mean_se"]], " & ",
        row[["emp_se"]], " & ",
        row[["coverage"]], " & ",
        row[["fail_rate"]], " \\\\"
      )
    }),
    "\\bottomrule",
    "\\end{tabular}",
    "\\end{table}"
  )
}

build_sensitivity_misspec_risk_latex_table <- function(summary_df, scenario_id) {
  scenario_row <- get_sensitivity_misspec_scenario(scenario_id)
  n_value <- as.integer(scenario_row$N[[1]])

  formatted <- summary_df
  formatted$x_ref <- sprintf("%.1f", formatted$x_ref)
  formatted$mean_t_star <- ifelse(is.na(formatted$mean_t_star), "NA", sprintf("%.3f", formatted$mean_t_star))
  formatted$mean_true_risk <- ifelse(is.na(formatted$mean_true_risk), "NA", sprintf("%.3f", formatted$mean_true_risk))
  formatted$mean_predicted_risk <- ifelse(is.na(formatted$mean_predicted_risk), "NA", sprintf("%.3f", formatted$mean_predicted_risk))
  formatted$mean_risk_bias <- ifelse(is.na(formatted$mean_risk_bias), "NA", sprintf("%.3f", formatted$mean_risk_bias))
  formatted$fail_rate <- sprintf("%.3f", formatted$fail_rate)
  formatted$method_label <- c(
    weighted_casebase_spline = "Weighted casebase spline",
    weighted_casebase_weibull = "Weighted casebase Weibull",
    weighted_cox = "Weighted Cox"
  )[formatted$method]

  c(
    "\\begin{table}[htbp]",
    "\\centering",
    paste0(
      "\\caption{Binary baseline hazard misspecification absolute risk calibration at $t^{\\star}$, $N = ",
      format(n_value, big.mark = ","),
      "$, evaluated at reference covariate value $x = ",
      formatted$x_ref[[1]],
      "$.}"
    ),
    paste0("\\label{tab:", scenario_id, "_misspec_risk}"),
    "\\begin{tabular}{l|c|c|c|c|c}",
    "\\toprule",
    "Method & Mean $t^{\\star}$ & Mean true risk & Mean predicted risk & Mean risk bias & Fail rate\\\\",
    "\\midrule",
    apply(formatted, 1, function(row) {
      paste0(
        row[["method_label"]], " & ",
        row[["mean_t_star"]], " & ",
        row[["mean_true_risk"]], " & ",
        row[["mean_predicted_risk"]], " & ",
        row[["mean_risk_bias"]], " & ",
        row[["fail_rate"]], " \\\\"
      )
    }),
    "\\bottomrule",
    "\\end{tabular}",
    "\\end{table}"
  )
}

write_sensitivity_misspec_table_outputs <- function(scenario_id, summary_obj) {
  ensure_dir(project_path("results", "sensitivity_sims", "misspecification", "tables"))
  writeLines(
    build_sensitivity_misspec_beta_latex_table(summary_obj$beta_summary, scenario_id),
    project_path(
      "results", "sensitivity_sims", "misspecification", "tables",
      paste0(scenario_id, "_beta_summary_table.tex")
    )
  )
  writeLines(
    build_sensitivity_misspec_risk_latex_table(summary_obj$risk_summary, scenario_id),
    project_path(
      "results", "sensitivity_sims", "misspecification", "tables",
      paste0(scenario_id, "_risk_summary_table.tex")
    )
  )
}
