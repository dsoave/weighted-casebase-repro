`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0L) {
    y
  } else {
    x
  }
}

project_root <- function(start = getwd()) {
  current <- normalizePath(start, winslash = "/", mustWork = TRUE)

  repeat {
    marker <- file.path(current, ".casebase-repro-root")
    if (file.exists(marker)) {
      return(current)
    }

    parent <- dirname(current)
    if (identical(parent, current)) {
      stop("Could not locate project root from: ", start, call. = FALSE)
    }
    current <- parent
  }
}

project_path <- function(..., root = project_root()) {
  file.path(root, ...)
}

ensure_dir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

source_repo_file <- function(...) {
  source(project_path(...), chdir = FALSE)
}

check_required_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0L) {
    stop(
      "Missing required packages: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(packages)
}

replicate_file <- function(scenario_id, replicate_id) {
  project_path(
    "results", "primary_sims", "runs", scenario_id,
    sprintf("replicate_%04d.rds", as.integer(replicate_id))
  )
}

capture_warnings <- function(expr) {
  warnings <- character(0)
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  list(
    value = value,
    warnings = unique(warnings)
  )
}

compute_weighted_casebase_jackknife_covariance <- function(fit, target_terms) {
  if (!"temp_id" %in% names(fit$data)) {
    stop("Weighted casebase fit is missing temp_id in fit$data.", call. = FALSE)
  }

  model_matrix <- model.matrix(fit)
  event_values <- fit$data[[fit$eventVar]]
  fitted_values <- fit$fit
  weights <- fit$data$wts
  information_inverse <- summary(fit)$cov.unscaled

  if (is.null(colnames(model_matrix))) {
    stop("Weighted casebase model matrix is missing coefficient names.", call. = FALSE)
  }

  if (!all(dim(information_inverse) == c(ncol(model_matrix), ncol(model_matrix)))) {
    stop("Weighted casebase cov.unscaled has incompatible dimensions.", call. = FALSE)
  }

  dfbeta_moments <- (event_values - fitted_values) * model_matrix
  dfbeta_moments <- dfbeta_moments %*% information_inverse
  dfbeta_moments <- dfbeta_moments * weights

  cluster_influence <- rowsum(
    dfbeta_moments,
    group = fit$data$temp_id,
    reorder = FALSE
  )
  covariance_matrix <- crossprod(cluster_influence)

  if (!all(target_terms %in% colnames(covariance_matrix))) {
    stop("Weighted casebase covariance matrix is missing target coefficient(s).", call. = FALSE)
  }

  covariance_matrix <- covariance_matrix[target_terms, target_terms, drop = FALSE]
  se <- sqrt(diag(covariance_matrix))

  if (!all(is.finite(se))) {
    stop("Weighted casebase jackknife SEs are not finite.", call. = FALSE)
  }

  list(
    covariance_matrix = covariance_matrix,
    se = se
  )
}
