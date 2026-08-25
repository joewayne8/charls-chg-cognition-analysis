# Formal B4-source inverse-probability-of-observation weighting (IPOW)
# sensitivity for the continuous cognition trajectory.
#
# This driver independently rebuilds the locked in-memory panels, imputes only
# the 13 baseline adjustment covariates on each marker-specific B4 source, and
# rebuilds visit-history weights and the marginal GEE in every imputation.
# Community/PSU-cluster inference is primary; participant-cluster inference is
# retained as an explicitly named sensitivity. Only aggregates are persisted.

options(stringsAsFactors = FALSE)

.p4_script_path <- function() {
  arguments <- commandArgs(trailingOnly = FALSE)
  file_argument <- grep("^--file=", arguments, value = TRUE)
  if (length(file_argument)) {
    return(normalizePath(
      sub("^--file=", "", file_argument[[1L]]),
      winslash = "/", mustWork = TRUE
    ))
  }
  normalizePath(
    file.path(getwd(), "analysis", "04_ipcw_continuous_sensitivity.R"),
    winslash = "/", mustWork = TRUE
  )
}

script_path <- .p4_script_path()
inferred_project_root <- normalizePath(
  file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE
)
if (!nzchar(Sys.getenv("CHARLS_PROJECT_ROOT", unset = ""))) {
  Sys.setenv(CHARLS_PROJECT_ROOT = inferred_project_root)
}

source(file.path(inferred_project_root, "analysis", "config.R"))
for (module in c(
  "archive_io.R", "wave_maps.R", "exposure_scores.R",
  "cognition_scores.R", "cognitive_outcomes.R",
  "build_cognitive_outcomes.R", "followup_states.R",
  "covariate_harmonization.R", "build_exposure_panel.R",
  "build_cognition_panel.R", "build_followup_tracking.R",
  "build_covariate_panel.R", "cohort_helpers.R",
  "final_cohort_construction.R", "imputation_helpers.R",
  "primary_model_prep.R", "ipcw_models.R"
)) {
  source(file.path(analysis_dir, "R", module))
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
started_all <- proc.time()[["elapsed"]]

.p4_elapsed <- function(start) unname(proc.time()[["elapsed"]] - start)

.p4_numeric <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  output <- suppressWarnings(as.numeric(x))
  output[!is.finite(output)] <- NA_real_
  output
}

.p4_ess <- function(weight) {
  weight <- weight[is.finite(weight) & weight > 0]
  if (!length(weight)) return(NA_real_)
  sum(weight)^2 / sum(weight^2)
}

.p4_run_test <- function(name, test) {
  started <- proc.time()[["elapsed"]]
  error_message <- ""
  status <- tryCatch(
    {
      test()
      "passed"
    },
    error = function(error) {
      error_message <<- conditionMessage(error)
      "failed"
    }
  )
  data.frame(
    test = name, status = status,
    elapsed_seconds = .p4_elapsed(started), message = error_message,
    stringsAsFactors = FALSE
  )
}

.p4_assert_aggregate <- function(data, name) {
  if (!is.data.frame(data) || any(vapply(data, is.list, logical(1L)))) {
    stop("Aggregate output `", name, "` is not a flat data.frame.",
         call. = FALSE)
  }
  forbidden <- c(
    "id", "personid", "participantid", "householdid", "communityid",
    "participant_row"
  )
  if (any(tolower(names(data)) %in% forbidden)) {
    stop("Aggregate output `", name, "` contains an identifier column.",
         call. = FALSE)
  }
  character_columns <- names(data)[vapply(data, is.character, logical(1L))]
  for (column in character_columns) {
    value <- data[[column]]
    if (any(grepl("^[0-9]{12}$", value[!is.na(value)]))) {
      stop("Aggregate output `", name,
           "` contains an identifier-like value.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

.p4_add_marker <- function(data, marker) {
  data$marker <- rep(marker, nrow(data))
  data[, c("marker", setdiff(names(data), "marker")), drop = FALSE]
}

.p4_bind <- function(results, name) {
  rows <- lapply(results, `[[`, name)
  rows <- rows[vapply(rows, is.data.frame, logical(1L))]
  if (!length(rows)) return(data.frame())
  output <- do.call(rbind, rows)
  rownames(output) <- NULL
  output
}

.p4_formal_postfit_gates <- function(results) {
  chain <- .p4_bind(results, "imputation_chain_summary")
  imputation_diagnostics <- .p4_bind(results, "imputation_diagnostics")
  logged_events <- .p4_bind(results, "imputation_logged_events")
  probability <- .p4_bind(results, "probability_diagnostics")
  per_imputation <- .p4_bind(results, "per_imputation")
  fit_diagnostics <- .p4_bind(results, "fit_diagnostics")
  cluster_diagnostics <- .p4_bind(results, "cluster_diagnostics")
  pooled <- .p4_bind(results, "pooled")
  expected_markers <- c("CHG-WC", "CHG-CVAI")
  expected_weights <- c(
    "unweighted", "blood_weight_2015", "ipcw",
    "blood_weight_2015_x_ipcw"
  )
  expected_roles <- c(
    "community_primary", "participant_cluster_sensitivity"
  )
  expected_fit_rows <- length(expected_markers) *
    length(expected_weights) * 30L
  expected_inference_rows <- expected_fit_rows * length(expected_roles)
  expected_probability_rows <- length(expected_markers) * 30L * 4L

  assessable <- chain$chain_assessment_available %in% TRUE
  chain_pass <- nrow(chain) > 0L && any(assessable) &&
    all(chain$all_chain_statistics_finite[assessable] %in% TRUE)
  imputation_pass <- nrow(imputation_diagnostics) == 2L &&
    all(imputation_diagnostics$imputations_n == 30L) &&
    all(imputation_diagnostics$iterations_n == 20L) &&
    all(imputation_diagnostics$logged_events_n == 0L) &&
    all(imputation_diagnostics$completed_without_missing_targets %in% TRUE) &&
    all(imputation_diagnostics$observed_values_unchanged %in% TRUE) &&
    nrow(logged_events) == 0L

  probability_numeric <- c(
    "probability_min", "probability_p01", "probability_p05",
    "probability_median", "probability_p95", "probability_p99",
    "probability_max"
  )
  probability_finite <- nrow(probability) == expected_probability_rows &&
    all(vapply(
      probability[probability_numeric],
      function(x) all(is.finite(.p4_numeric(x))), logical(1L)
    ))
  probability_model_levels <- c(
    "2018_denominator", "2018_numerator",
    "2020_denominator", "2020_numerator"
  )
  probability_table <- table(
    factor(probability$marker, levels = expected_markers),
    factor(probability$imputation, levels = seq_len(30L)),
    factor(
      paste(probability$wave, probability$probability_model, sep = "_"),
      levels = probability_model_levels
    )
  )
  probability_pass <- probability_finite &&
    all(probability_table == 1L) &&
    all(probability$converged %in% TRUE) &&
    all(probability$finite_coefficients %in% TRUE) &&
    all(probability$separation_detected %in% FALSE) &&
    all(.p4_numeric(probability$warnings_n) == 0) &&
    all(.p4_numeric(probability$design_rank) ==
          .p4_numeric(probability$fitted_coefficients_n)) &&
    all(.p4_numeric(probability$probability_min) > 0) &&
    all(.p4_numeric(probability$probability_max) < 1)

  gee_numeric <- c(
    "estimate", "cluster_robust_std_error", "cluster_count", "cluster_df",
    "p_value", "conf_low", "conf_high"
  )
  expected_fit_table <- table(
    factor(per_imputation$marker, levels = expected_markers),
    factor(per_imputation$weight_specification, levels = expected_weights),
    factor(per_imputation$imputation, levels = seq_len(30L)),
    factor(per_imputation$inference_role, levels = expected_roles)
  )
  primary_rows <- per_imputation$inference_role == "community_primary"
  sensitivity_rows <- per_imputation$inference_role ==
    "participant_cluster_sensitivity"
  primary_key <- paste(
    per_imputation$marker[primary_rows],
    per_imputation$weight_specification[primary_rows],
    per_imputation$imputation[primary_rows], sep = "\r"
  )
  sensitivity_key <- paste(
    per_imputation$marker[sensitivity_rows],
    per_imputation$weight_specification[sensitivity_rows],
    per_imputation$imputation[sensitivity_rows], sep = "\r"
  )
  sensitivity_match <- match(primary_key, sensitivity_key)
  point_estimates_identical <- length(primary_key) == expected_fit_rows &&
    !anyNA(sensitivity_match) && identical(
      .p4_numeric(per_imputation$estimate[primary_rows]),
      .p4_numeric(
        per_imputation$estimate[sensitivity_rows][sensitivity_match]
      )
    )
  gee_pass <- nrow(per_imputation) == expected_inference_rows &&
    all(expected_fit_table == 1L) &&
    all(vapply(
      per_imputation[gee_numeric],
      function(x) all(is.finite(.p4_numeric(x))), logical(1L)
    )) &&
    all(.p4_numeric(per_imputation$cluster_robust_std_error) > 0) &&
    all(.p4_numeric(per_imputation$cluster_count) >= 2) &&
    all(.p4_numeric(per_imputation$cluster_df) ==
          .p4_numeric(per_imputation$cluster_count) - 1) &&
    all(per_imputation$cluster_variable[primary_rows] == "communityID") &&
    all(per_imputation$cluster_unit[primary_rows] ==
          "CHARLS community/PSU") &&
    all(per_imputation$cluster_method[primary_rows] ==
          "one-way community-cluster sandwich") &&
    all(per_imputation$complete_data_df_rule[primary_rows] ==
          "G_community - 1") &&
    all(per_imputation$cluster_variable[sensitivity_rows] == "ID") &&
    all(per_imputation$cluster_unit[sensitivity_rows] == "participant") &&
    all(per_imputation$cluster_method[sensitivity_rows] ==
          "one-way participant-cluster sandwich") &&
    all(per_imputation$complete_data_df_rule[sensitivity_rows] ==
          "N_participant - 1") &&
    point_estimates_identical &&
    nrow(fit_diagnostics) == expected_fit_rows &&
    all(.p4_numeric(fit_diagnostics$participants_n) > 1) &&
    all(.p4_numeric(fit_diagnostics$communities_n) > 1) &&
    all(.p4_numeric(fit_diagnostics$community_cluster_df) ==
          .p4_numeric(fit_diagnostics$communities_n) - 1) &&
    all(.p4_numeric(fit_diagnostics$participant_cluster_df) ==
          .p4_numeric(fit_diagnostics$participants_n) - 1) &&
    all(fit_diagnostics$robust_cluster_primary ==
          "CHARLS community/PSU") &&
    all(fit_diagnostics$robust_cluster_sensitivity == "participant") &&
    all(.p4_numeric(fit_diagnostics$fixed_effect_parameters_n) > 0) &&
    all(.p4_numeric(fit_diagnostics$residual_df_working) > 0) &&
    all(.p4_numeric(fit_diagnostics$weight_mean) > 0) &&
    all(.p4_numeric(fit_diagnostics$weight_min) > 0) &&
    all(is.finite(.p4_numeric(fit_diagnostics$weight_max)))

  cluster_key <- paste(
    cluster_diagnostics$marker,
    cluster_diagnostics$weight_specification, sep = "\r"
  )
  cluster_table <- table(
    factor(cluster_diagnostics$marker, levels = expected_markers),
    factor(
      cluster_diagnostics$weight_specification,
      levels = expected_weights
    ),
    factor(cluster_diagnostics$imputation, levels = seq_len(30L))
  )
  mapping_stable <- nrow(cluster_diagnostics) == expected_fit_rows &&
    all(vapply(
      split(cluster_diagnostics$protected_mapping_sha256, cluster_key),
      function(value) length(unique(value)) == 1L,
      logical(1L)
    ))
  cluster_pass <- nrow(cluster_diagnostics) == expected_fit_rows &&
    all(cluster_table == 1L) &&
    all(cluster_diagnostics$participant_mapping_complete %in% TRUE) &&
    all(cluster_diagnostics$participant_maps_to_one_community %in% TRUE) &&
    all(.p4_numeric(cluster_diagnostics$primary_clusters_n) >= 2) &&
    all(.p4_numeric(cluster_diagnostics$primary_complete_data_df) ==
          .p4_numeric(cluster_diagnostics$primary_clusters_n) - 1) &&
    all(cluster_diagnostics$primary_inference_role ==
          "community_primary") &&
    all(cluster_diagnostics$primary_cluster_variable == "communityID") &&
    all(cluster_diagnostics$primary_cluster_unit ==
          "CHARLS community/PSU") &&
    all(cluster_diagnostics$primary_cluster_method ==
          "one-way community-cluster sandwich") &&
    all(cluster_diagnostics$primary_df_rule == "G_community - 1") &&
    all(cluster_diagnostics$participant_sensitivity_role ==
          "participant_cluster_sensitivity") &&
    all(cluster_diagnostics$participant_sensitivity_cluster_variable ==
          "ID") &&
    all(cluster_diagnostics$participant_sensitivity_cluster_unit ==
          "participant") &&
    all(cluster_diagnostics$participant_sensitivity_cluster_method ==
          "one-way participant-cluster sandwich") &&
    all(.p4_numeric(
      cluster_diagnostics$participant_sensitivity_clusters_n
    ) >= 2) &&
    all(.p4_numeric(
      cluster_diagnostics$participant_sensitivity_complete_data_df
    ) == .p4_numeric(
      cluster_diagnostics$participant_sensitivity_clusters_n
    ) - 1) &&
    all(cluster_diagnostics$participant_sensitivity_df_rule ==
          "N_participant - 1") &&
    all(.p4_numeric(cluster_diagnostics$participants_per_community_min) >=
          1) &&
    all(.p4_numeric(cluster_diagnostics$observations_per_community_min) >=
          1) &&
    all(grepl(
      "^[0-9a-f]{64}$", cluster_diagnostics$protected_mapping_sha256
    )) &&
    mapping_stable

  pooled_table <- table(
    factor(pooled$marker, levels = expected_markers),
    factor(pooled$weight_specification, levels = expected_weights),
    factor(pooled$inference_role, levels = expected_roles)
  )
  pooled_numeric <- c(
    "estimate", "cluster_robust_std_error", "df", "p_value",
    "conf_low", "conf_high", "total_variance", "complete_data_clusters_n",
    "complete_data_df"
  )
  pooled_primary <- pooled$inference_role == "community_primary"
  pooled_sensitivity <- pooled$inference_role ==
    "participant_cluster_sensitivity"
  pooled_primary_key <- paste(
    pooled$marker[pooled_primary],
    pooled$weight_specification[pooled_primary], sep = "\r"
  )
  pooled_sensitivity_key <- paste(
    pooled$marker[pooled_sensitivity],
    pooled$weight_specification[pooled_sensitivity], sep = "\r"
  )
  pooled_match <- match(pooled_primary_key, pooled_sensitivity_key)
  pooled_point_estimates_identical <-
    length(pooled_primary_key) == 8L && !anyNA(pooled_match) && identical(
      .p4_numeric(pooled$estimate[pooled_primary]),
      .p4_numeric(pooled$estimate[pooled_sensitivity][pooled_match])
    )
  pooled_pass <- nrow(pooled) == 16L && all(pooled_table == 1L) &&
    all(.p4_numeric(pooled$imputations_m) == 30L) &&
    all(vapply(
      pooled[pooled_numeric],
      function(x) all(is.finite(.p4_numeric(x))), logical(1L)
    )) &&
    all(.p4_numeric(pooled$cluster_robust_std_error) > 0) &&
    all(.p4_numeric(pooled$complete_data_clusters_n) >= 2) &&
    all(.p4_numeric(pooled$complete_data_df) ==
          .p4_numeric(pooled$complete_data_clusters_n) - 1) &&
    all(pooled$cluster_variable[pooled_primary] == "communityID") &&
    all(pooled$cluster_unit[pooled_primary] == "CHARLS community/PSU") &&
    all(pooled$cluster_method[pooled_primary] ==
          "one-way community-cluster sandwich") &&
    all(pooled$complete_data_df_rule[pooled_primary] ==
          "G_community - 1") &&
    all(pooled$df_method[pooled_primary] ==
          "Barnard-Rubin with complete-data df = G_community - 1") &&
    all(pooled$cluster_variable[pooled_sensitivity] == "ID") &&
    all(pooled$cluster_unit[pooled_sensitivity] == "participant") &&
    all(pooled$cluster_method[pooled_sensitivity] ==
          "one-way participant-cluster sandwich") &&
    all(pooled$complete_data_df_rule[pooled_sensitivity] ==
          "N_participant - 1") &&
    all(pooled$df_method[pooled_sensitivity] ==
          "Barnard-Rubin with complete-data df = N_participant - 1") &&
    pooled_point_estimates_identical &&
    all(.p4_numeric(pooled$analysis_participants_n) > 1)

  gates <- data.frame(
    gate = c(
      "assessable MICE chain statistics finite",
      "MICE completed with zero logged events",
      "selection probability models valid",
      "community mapping and cluster contracts valid",
      "all per-imputation GEE fits valid",
      "exactly sixteen marker-by-weight-by-inference pooled results"
    ),
    status = ifelse(
      c(
        chain_pass, imputation_pass, probability_pass, cluster_pass,
        gee_pass, pooled_pass
      ),
      "passed", "failed"
    ),
    observed_rows = c(
      sum(assessable), nrow(imputation_diagnostics), nrow(probability),
      nrow(cluster_diagnostics), nrow(per_imputation), nrow(pooled)
    ),
    expected_rows = c(
      sum(assessable), 2L, expected_probability_rows,
      expected_fit_rows, expected_inference_rows, 16L
    ),
    stringsAsFactors = FALSE
  )
  if (any(gates$status != "passed")) {
    stop(
      "A formal post-fit IPCW gate failed: ",
      paste(gates$gate[gates$status != "passed"], collapse = "; "),
      ". No final 04 outputs were written.", call. = FALSE
    )
  }
  gates
}

# Aggregate-only shape and adversarial checks for the formal post-fit gate.
# These fixtures contain no participant identifiers or participant rows.
.p4_community_cluster_gate_self_tests <- function() {
  markers <- c("CHG-WC", "CHG-CVAI")
  weights <- c(
    "unweighted", "blood_weight_2015", "ipcw",
    "blood_weight_2015_x_ipcw"
  )
  roles <- c("community_primary", "participant_cluster_sensitivity")
  fit_grid <- expand.grid(
    marker = markers, weight_specification = weights,
    imputation = seq_len(30L), stringsAsFactors = FALSE
  )
  inference_grid <- merge(
    fit_grid, data.frame(inference_role = roles, stringsAsFactors = FALSE),
    all = TRUE, sort = FALSE
  )
  inference_grid$phase <- "formal"
  inference_grid$population <- "synthetic aggregate"
  inference_grid$source_B4_participants_n <- 500L
  inference_grid$analysis_participants_n <- 500L
  inference_grid$
    excluded_missing_or_nonpositive_blood_weight_participants_n <- 0L
  inference_grid$estimand <- "exposure_by_actual_time"
  inference_grid$term <- ".iw_time:.iw_exposure_z"
  inference_grid$units <-
    "cognition points/year per 1-SD higher marker TWA"
  primary <- inference_grid$inference_role == "community_primary"
  inference_grid$cluster_variable <- ifelse(primary, "communityID", "ID")
  inference_grid$cluster_unit <- ifelse(
    primary, "CHARLS community/PSU", "participant"
  )
  inference_grid$cluster_method <- ifelse(
    primary, "one-way community-cluster sandwich",
    "one-way participant-cluster sandwich"
  )
  inference_grid$cluster_count <- ifelse(primary, 40L, 500L)
  inference_grid$complete_data_df_rule <- ifelse(
    primary, "G_community - 1", "N_participant - 1"
  )
  inference_grid$estimate <- ifelse(
    inference_grid$marker == "CHG-WC", -0.04, -0.03
  )
  inference_grid$cluster_robust_std_error <- ifelse(
    primary, 0.02, 0.015
  )
  inference_grid$cluster_df <- inference_grid$cluster_count - 1L
  inference_grid$p_value <- 0.05
  inference_grid$conf_low <- inference_grid$estimate - 0.04
  inference_grid$conf_high <- inference_grid$estimate + 0.04

  fit_diagnostics <- fit_grid
  fit_diagnostics$phase <- "formal"
  fit_diagnostics$observations_n <- 900L
  fit_diagnostics$participants_n <- 500L
  fit_diagnostics$communities_n <- 40L
  fit_diagnostics$participants_with_followup_observation_n <- 420L
  fit_diagnostics$fixed_effect_parameters_n <- 30L
  fit_diagnostics$residual_df_working <- 870L
  fit_diagnostics$community_cluster_df <- 39L
  fit_diagnostics$participant_cluster_df <- 499L
  fit_diagnostics$outcome_min <- 0
  fit_diagnostics$outcome_max <- 21
  fit_diagnostics$analysis_time_min_years <- 0
  fit_diagnostics$analysis_time_max_years <- 5
  fit_diagnostics$weight_mean <- 1
  fit_diagnostics$weight_min <- 0.2
  fit_diagnostics$weight_max <- 5
  fit_diagnostics$working_correlation <- "independence"
  fit_diagnostics$link <- "identity"
  fit_diagnostics$variance <- "Gaussian"
  fit_diagnostics$robust_cluster_primary <- "CHARLS community/PSU"
  fit_diagnostics$robust_cluster_sensitivity <- "participant"

  cluster_diagnostics <- fit_grid
  cluster_diagnostics$phase <- "formal"
  cluster_diagnostics$primary_inference_role <- "community_primary"
  cluster_diagnostics$primary_cluster_variable <- "communityID"
  cluster_diagnostics$primary_cluster_unit <- "CHARLS community/PSU"
  cluster_diagnostics$primary_cluster_method <-
    "one-way community-cluster sandwich"
  cluster_diagnostics$primary_clusters_n <- 40L
  cluster_diagnostics$primary_complete_data_df <- 39L
  cluster_diagnostics$primary_df_rule <- "G_community - 1"
  cluster_diagnostics$participant_sensitivity_role <-
    "participant_cluster_sensitivity"
  cluster_diagnostics$participant_sensitivity_cluster_variable <- "ID"
  cluster_diagnostics$participant_sensitivity_cluster_unit <- "participant"
  cluster_diagnostics$participant_sensitivity_cluster_method <-
    "one-way participant-cluster sandwich"
  cluster_diagnostics$participant_sensitivity_clusters_n <- 500L
  cluster_diagnostics$participant_sensitivity_complete_data_df <- 499L
  cluster_diagnostics$participant_sensitivity_df_rule <-
    "N_participant - 1"
  cluster_diagnostics$participant_mapping_complete <- TRUE
  cluster_diagnostics$participant_maps_to_one_community <- TRUE
  cluster_diagnostics$participants_per_community_min <- 5L
  cluster_diagnostics$participants_per_community_median <- 12
  cluster_diagnostics$participants_per_community_max <- 20L
  cluster_diagnostics$observations_per_community_min <- 8L
  cluster_diagnostics$observations_per_community_median <- 22
  cluster_diagnostics$observations_per_community_max <- 40L
  cluster_diagnostics$singleton_communities_n <- 0L
  cluster_diagnostics$protected_mapping_sha256 <-
    paste(rep("a", 64L), collapse = "")

  probability <- expand.grid(
    marker = markers, imputation = seq_len(30L),
    model_key = c(
      "2018_denominator", "2018_numerator",
      "2020_denominator", "2020_numerator"
    ),
    stringsAsFactors = FALSE
  )
  probability$wave <- as.integer(substr(probability$model_key, 1L, 4L))
  probability$probability_model <- sub(
    "^[0-9]+_", "", probability$model_key
  )
  probability$model_key <- NULL
  probability$probability_min <- 0.2
  probability$probability_p01 <- 0.25
  probability$probability_p05 <- 0.3
  probability$probability_median <- 0.7
  probability$probability_p95 <- 0.9
  probability$probability_p99 <- 0.92
  probability$probability_max <- 0.95
  probability$converged <- TRUE
  probability$finite_coefficients <- TRUE
  probability$separation_detected <- FALSE
  probability$warnings_n <- 0L
  probability$design_rank <- 10L
  probability$fitted_coefficients_n <- 10L

  pooled <- expand.grid(
    marker = markers, weight_specification = weights,
    inference_role = roles, stringsAsFactors = FALSE
  )
  pooled_primary <- pooled$inference_role == "community_primary"
  pooled$cluster_variable <- ifelse(pooled_primary, "communityID", "ID")
  pooled$cluster_unit <- ifelse(
    pooled_primary, "CHARLS community/PSU", "participant"
  )
  pooled$cluster_method <- ifelse(
    pooled_primary, "one-way community-cluster sandwich",
    "one-way participant-cluster sandwich"
  )
  pooled$complete_data_clusters_n <- ifelse(pooled_primary, 40L, 500L)
  pooled$complete_data_df_rule <- ifelse(
    pooled_primary, "G_community - 1", "N_participant - 1"
  )
  pooled$imputations_m <- 30L
  pooled$estimate <- ifelse(pooled$marker == "CHG-WC", -0.04, -0.03)
  pooled$cluster_robust_std_error <- ifelse(pooled_primary, 0.02, 0.015)
  pooled$df <- ifelse(pooled_primary, 30, 300)
  pooled$p_value <- 0.05
  pooled$conf_low <- pooled$estimate - 0.04
  pooled$conf_high <- pooled$estimate + 0.04
  pooled$total_variance <- pooled$cluster_robust_std_error^2
  pooled$complete_data_df <- pooled$complete_data_clusters_n - 1L
  pooled$df_method <- paste0(
    "Barnard-Rubin with complete-data df = ",
    pooled$complete_data_df_rule
  )
  pooled$analysis_participants_n <- 500L

  fixture <- list(
    imputation_chain_summary = data.frame(
      marker = markers, chain_assessment_available = TRUE,
      all_chain_statistics_finite = TRUE, stringsAsFactors = FALSE
    ),
    imputation_diagnostics = data.frame(
      marker = markers, imputations_n = 30L, iterations_n = 20L,
      logged_events_n = 0L,
      completed_without_missing_targets = TRUE,
      observed_values_unchanged = TRUE, stringsAsFactors = FALSE
    ),
    imputation_logged_events = data.frame(),
    probability_diagnostics = probability,
    per_imputation = inference_grid,
    fit_diagnostics = fit_diagnostics,
    cluster_diagnostics = cluster_diagnostics,
    pooled = pooled
  )
  passed <- .p4_formal_postfit_gates(list(fixture))
  stopifnot(nrow(passed) == 6L, all(passed$status == "passed"))

  mapping_drift <- fixture
  drift_row <- which(
    mapping_drift$cluster_diagnostics$marker == "CHG-WC" &
      mapping_drift$cluster_diagnostics$weight_specification ==
        "unweighted" &
      mapping_drift$cluster_diagnostics$imputation == 2L
  )[1L]
  mapping_drift$cluster_diagnostics$protected_mapping_sha256[drift_row] <-
    paste(rep("b", 64L), collapse = "")
  mapping_drift_error <- try(
    .p4_formal_postfit_gates(list(mapping_drift)), silent = TRUE
  )
  one_community <- fixture
  one_community$cluster_diagnostics$primary_clusters_n[1L] <- 1L
  one_community_error <- try(
    .p4_formal_postfit_gates(list(one_community)), silent = TRUE
  )
  stopifnot(
    inherits(mapping_drift_error, "try-error"),
    inherits(one_community_error, "try-error")
  )
  invisible(TRUE)
}

.p4_make_weight_variants <- function(weighted, exposure_panel, marker) {
  if (!"blood_weight_2015" %in% names(exposure_panel)) {
    stop("The exposure panel lacks locked 2015 Blood_weight.", call. = FALSE)
  }
  data <- weighted$analysis_data
  index <- match(as.character(data$ID), as.character(exposure_panel$ID))
  if (anyNA(index)) {
    stop("B4 IPCW rows are not fully represented in the exposure panel.",
         call. = FALSE)
  }
  released <- .p4_numeric(exposure_panel$blood_weight_2015[index])
  valid_released <- is.finite(released) & released > 0
  source_participants_n <- length(unique(as.character(data$ID)))
  valid_released_ids <- unique(as.character(data$ID[valid_released]))
  specifications <- c(
    "unweighted", "blood_weight_2015", "ipcw",
    "blood_weight_2015_x_ipcw"
  )
  variants <- setNames(vector("list", length(specifications)), specifications)
  diagnostics <- list()
  diagnostic_index <- 0L
  for (specification in specifications) {
    requires_released <- specification %in%
      c("blood_weight_2015", "blood_weight_2015_x_ipcw")
    keep <- if (requires_released) valid_released else rep(TRUE, nrow(data))
    variant_data <- data[keep, , drop = FALSE]
    released_kept <- released[keep]
    raw_weight <- switch(
      specification,
      unweighted = rep(1, nrow(variant_data)),
      blood_weight_2015 = released_kept,
      ipcw = .p4_numeric(variant_data$ipcw_truncated),
      blood_weight_2015_x_ipcw =
        released_kept * .p4_numeric(variant_data$ipcw_truncated)
    )
    weight_column <- paste0(".p4_weight_", specification)
    variant_data[[weight_column]] <- NA_real_
    for (wave in c(2015L, 2018L, 2020L)) {
      wave_rows <- which(variant_data$wave == wave)
      if (!length(wave_rows)) {
        stop("A weight specification has no observed rows in an analysis wave.",
             call. = FALSE)
      }
      wave_raw <- raw_weight[wave_rows]
      if (any(!is.finite(wave_raw) | wave_raw <= 0)) {
        stop("A formal analysis weight is nonfinite or nonpositive.",
             call. = FALSE)
      }
      normalized <- wave_raw / mean(wave_raw)
      variant_data[[weight_column]][wave_rows] <- normalized
      source_wave_rows <- sum(data$wave == wave)
      diagnostic_index <- diagnostic_index + 1L
      diagnostics[[diagnostic_index]] <- data.frame(
        marker = marker,
        weight_specification = specification,
        wave = wave,
        source_B4_participants_n = source_participants_n,
        analysis_participants_n =
          length(unique(as.character(variant_data$ID))),
        excluded_missing_or_nonpositive_blood_weight_participants_n =
          if (requires_released) {
            source_participants_n - length(valid_released_ids)
          } else {
            0L
          },
        source_observed_rows_n = source_wave_rows,
        analysis_observed_rows_n = length(wave_rows),
        excluded_observed_rows_n = source_wave_rows - length(wave_rows),
        raw_weight_min = min(wave_raw),
        raw_weight_max = max(wave_raw),
        normalized_weight_mean = mean(normalized),
        normalized_weight_min = min(normalized),
        normalized_weight_max = max(normalized),
        effective_sample_size = .p4_ess(normalized),
        normalization = "mean 1 within observed analysis wave",
        released_weight_required = requires_released,
        inferential_model_fitted = TRUE,
        stringsAsFactors = FALSE
      )
    }
    variant <- weighted
    variant$analysis_data <- variant_data
    variant$weight_contract <- list(
      observation_weight_contract = weighted$weight_contract,
      analysis_weight_specification = specification,
      analysis_weight_column = weight_column,
      source_population = "marker-specific B4 source",
      released_weight_subset = requires_released,
      source_B4_participants_n = source_participants_n,
      analysis_participants_n = length(unique(as.character(variant_data$ID))),
      excluded_missing_or_nonpositive_blood_weight_participants_n =
        if (requires_released) {
          source_participants_n - length(valid_released_ids)
        } else {
          0L
        },
      normalization = "mean 1 within observed analysis wave",
      released_weight = if (requires_released) {
        "2015 Blood_weight"
      } else {
        "not used"
      },
      cross_wave_released_weight_multiplication = FALSE
    )
    diagnostic_rows <- diagnostics[vapply(
      diagnostics, function(x) {
        identical(as.character(x$weight_specification), specification)
      }, logical(1L)
    )]
    variant$wave_weight_diagnostics <- do.call(rbind, diagnostic_rows)
    variant$weight_diagnostics <- data.frame(
      marker = marker,
      weight_specification = specification,
      source_B4_participants_n = source_participants_n,
      analysis_participants_n = length(unique(as.character(variant_data$ID))),
      analysis_observations_n = nrow(variant_data),
      excluded_missing_or_nonpositive_blood_weight_participants_n =
        if (requires_released) {
          source_participants_n - length(valid_released_ids)
        } else {
          0L
        },
      final_weight_mean = mean(variant_data[[weight_column]]),
      final_weight_min = min(variant_data[[weight_column]]),
      final_weight_max = max(variant_data[[weight_column]]),
      final_effective_sample_size =
        .p4_ess(variant_data[[weight_column]]),
      normalization = "mean 1 within observed analysis wave",
      stringsAsFactors = FALSE
    )
    variants[[specification]] <- list(
      weighted = variant,
      weight_column = weight_column
    )
  }
  list(variants = variants, diagnostics = do.call(rbind, diagnostics))
}

.p4_fit_marker <- function(
    marker, exposure_column, seed, m, maxit, phase,
    membership, exposure_panel, cognition_panel, tracking_panel,
    covariate_panel) {
  marker_started <- proc.time()[["elapsed"]]
  standardization <- derive_b_landmark_exposure_standardization(
    membership = membership,
    exposure_panel = exposure_panel,
    marker = marker,
    exposure_column = exposure_column
  )
  prepared_observed <- prepare_b_continuous_ipcw_spine(
    membership = membership,
    exposure_panel = exposure_panel,
    cognition_panel = cognition_panel,
    tracking_panel = tracking_panel,
    completed_covariates = covariate_panel,
    standardization = standardization,
    marker = marker
  )
  imputation_frame <- prepare_b4_ipcw_imputation_frame(prepared_observed)
  imputed <- run_locked_covariate_imputation(
    participant_data = imputation_frame$participant_data,
    impute_columns = imputation_frame$impute_columns,
    predictor_columns = imputation_frame$predictor_columns,
    id_column = "ID",
    id_columns = c("ID", "communityID"),
    m = m,
    maxit = maxit,
    seed = seed,
    logged_events = "error",
    add_protected_missing_indicators = FALSE,
    standardize_numeric_predictors = TRUE,
    ridge = 1e-4
  )

  weight_specifications <- c(
    "unweighted", "blood_weight_2015", "ipcw",
    "blood_weight_2015_x_ipcw"
  )
  fits <- setNames(lapply(
    weight_specifications,
    function(x) vector("list", length(imputed$completed))
  ), weight_specifications)
  per_imputation <- list()
  probability_qc <- vector("list", length(imputed$completed))
  weight_qc <- vector("list", length(imputed$completed))
  wave_weight_qc <- vector("list", length(imputed$completed))
  model_specification <- vector("list", length(imputed$completed))
  fit_diagnostics <- list()
  cluster_diagnostics <- list()
  formula_specification <- list()
  analysis_weight_qc <- vector("list", length(imputed$completed))
  fit_index <- 0L

  for (i in seq_along(imputed$completed)) {
    completed <- imputed$completed[[i]]
    prepared <- prepare_b_continuous_ipcw_spine(
      membership = membership,
      exposure_panel = exposure_panel,
      cognition_panel = cognition_panel,
      tracking_panel = tracking_panel,
      completed_covariates = completed,
      standardization = standardization,
      marker = marker
    )
    weighted <- estimate_b_continuous_ipcw(prepared)
    variants <- .p4_make_weight_variants(weighted, exposure_panel, marker)
    probability_qc[[i]] <- cbind(
      data.frame(phase = phase, imputation = i, stringsAsFactors = FALSE),
      weighted$probability_diagnostics
    )
    weight_qc[[i]] <- cbind(
      data.frame(phase = phase, imputation = i, stringsAsFactors = FALSE),
      weighted$weight_diagnostics
    )
    wave_weight_qc[[i]] <- cbind(
      data.frame(phase = phase, imputation = i, stringsAsFactors = FALSE),
      weighted$wave_weight_diagnostics
    )
    model_specification[[i]] <- cbind(
      data.frame(phase = phase, imputation = i, stringsAsFactors = FALSE),
      weighted$model_specification
    )
    analysis_weight_qc[[i]] <- cbind(
      data.frame(phase = phase, imputation = i, stringsAsFactors = FALSE),
      variants$diagnostics
    )
    for (specification in weight_specifications) {
      fit_index <- fit_index + 1L
      variant <- variants$variants[[specification]]
      fitted <- fit_ipcw_marginal_gee(
        variant$weighted, weight = variant$weight_column
      )
      contract <- fitted$analysis_contract$weight_contract
      targets <- list(
        fitted$primary_estimand,
        fitted$participant_cluster_sensitivity_estimand
      )
      per_imputation[[fit_index]] <- do.call(rbind, lapply(
        targets, function(target) {
          standard_error <- if (
            target$inference_role == "community_primary"
          ) {
            target$community_cluster_robust_std_error
          } else {
            target$participant_cluster_robust_std_error
          }
          df_rule <- if (target$inference_role == "community_primary") {
            "G_community - 1"
          } else {
            "N_participant - 1"
          }
          data.frame(
            marker = marker, phase = phase, imputation = i,
            weight_specification = specification,
            inference_role = target$inference_role,
            population = if (contract$released_weight_subset) {
              "B4 participants with positive 2015 Blood_weight"
            } else {
              "marker-specific B4 source"
            },
            source_B4_participants_n = contract$source_B4_participants_n,
            analysis_participants_n = contract$analysis_participants_n,
            excluded_missing_or_nonpositive_blood_weight_participants_n =
              contract[[
                "excluded_missing_or_nonpositive_blood_weight_participants_n"
              ]],
            estimand = target$estimand, term = target$term,
            units = target$units,
            cluster_variable = target$cluster_variable,
            cluster_unit = target$cluster_unit,
            cluster_method = target$cluster_method,
            cluster_count = target$clusters_n,
            complete_data_df_rule = df_rule,
            estimate = target$estimate,
            cluster_robust_std_error = standard_error,
            cluster_df = target$df,
            p_value = target$p_value,
            conf_low = target$conf_low,
            conf_high = target$conf_high,
            stringsAsFactors = FALSE
          )
        }
      ))
      fit_diagnostics[[fit_index]] <- cbind(
        data.frame(
          marker = marker, phase = phase, imputation = i,
          weight_specification = specification,
          stringsAsFactors = FALSE
        ),
        fitted$fit_diagnostics
      )
      cluster_diagnostics[[fit_index]] <- cbind(
        data.frame(
          marker = marker, phase = phase, imputation = i,
          weight_specification = specification,
          stringsAsFactors = FALSE
        ),
        fitted$cluster_diagnostics
      )
      formula_specification[[fit_index]] <- cbind(
        data.frame(
          marker = marker, phase = phase, imputation = i,
          weight_specification = specification,
          stringsAsFactors = FALSE
        ),
        fitted$formula_specification
      )
      fitted$coefficients <- NULL
      fitted$participant_cluster_sensitivity_coefficients <- NULL
      fits[[specification]][[i]] <- fitted
      rm(variant, fitted)
    }
    rm(completed, prepared, weighted, variants)
  }
  pooled <- do.call(rbind, lapply(weight_specifications, function(specification) {
    result <- pool_ipcw_gee_estimand(fits[[specification]])
    contract <- fits[[specification]][[1L]]$analysis_contract$weight_contract
    result$phase <- phase
    result$weight_specification <- specification
    result$population <- if (contract$released_weight_subset) {
      "B4 participants with positive 2015 Blood_weight"
    } else {
      "marker-specific B4 source"
    }
    result$source_B4_participants_n <- contract$source_B4_participants_n
    result$analysis_participants_n <- contract$analysis_participants_n
    result$excluded_missing_or_nonpositive_blood_weight_participants_n <-
      contract$excluded_missing_or_nonpositive_blood_weight_participants_n
    result$analysis <- paste0(
      m, "-imputation ", specification, " marginal GEE; ",
      result$inference_role
    )
    result$confirmatory_status <- ifelse(
      result$inference_role == "community_primary",
      if (specification == "ipcw") {
        paste(
          "primary community-cluster inference for essential IPOW",
          "sensitivity; not confirmatory"
        )
      } else {
        paste(
          "primary community-cluster inference for prespecified",
          "marginal-GEE sensitivity; not confirmatory"
        )
      },
      paste(
        "participant-cluster sensitivity inference; not primary and",
        "not confirmatory"
      )
    )
    result[, c(
      "marker", "phase", "weight_specification", "population",
      "source_B4_participants_n", "analysis_participants_n",
      "excluded_missing_or_nonpositive_blood_weight_participants_n",
      "analysis", "confirmatory_status",
      setdiff(
        names(result),
        c(
          "marker", "phase", "weight_specification", "population",
          "source_B4_participants_n", "analysis_participants_n",
          "excluded_missing_or_nonpositive_blood_weight_participants_n",
          "analysis", "confirmatory_status"
        )
      )
    ), drop = FALSE]
  }))

  source_qc <- prepared_observed$aggregate_source_qc
  source_qc$phase <- phase
  source_qc <- source_qc[, c("marker", "phase", setdiff(
    names(source_qc), c("marker", "phase")
  )), drop = FALSE]
  source_flow <- prepared_observed$aggregate_flow
  source_flow$phase <- phase
  source_flow <- source_flow[, c("marker", "phase", setdiff(
    names(source_flow), c("marker", "phase")
  )), drop = FALSE]
  interface_contract <- prepared_observed$interface_contract
  interface_contract <- .p4_add_marker(interface_contract, marker)
  interface_contract$phase <- phase
  interface_contract <- interface_contract[, c(
    "marker", "phase", setdiff(names(interface_contract), c("marker", "phase"))
  ), drop = FALSE]
  scaling <- data.frame(
    marker = marker, phase = phase,
    exposure_column = exposure_column,
    center = standardization$center,
    scale = standardization$scale,
    reference_n = standardization$reference_n,
    reference_population = standardization$source,
    frozen_before_future_score_selection = TRUE,
    stringsAsFactors = FALSE
  )
  prep_qc <- .p4_add_marker(imputation_frame$aggregate_qc, marker)
  prep_qc$phase <- phase
  prep_qc <- prep_qc[, c(
    "marker", "phase", setdiff(names(prep_qc), c("marker", "phase"))
  ), drop = FALSE]
  auxiliary_dictionary <- .p4_add_marker(
    imputation_frame$auxiliary_dictionary, marker
  )
  auxiliary_dictionary$phase <- phase
  auxiliary_dictionary <- auxiliary_dictionary[, c(
    "marker", "phase",
    setdiff(names(auxiliary_dictionary), c("marker", "phase"))
  ), drop = FALSE]

  add_imputation_metadata <- function(data) {
    data <- .p4_add_marker(data, marker)
    data$phase <- rep(phase, nrow(data))
    data[, c("marker", "phase", setdiff(
      names(data), c("marker", "phase")
    )), drop = FALSE]
  }
  output <- list(
    pooled = pooled,
    per_imputation = do.call(rbind, per_imputation),
    source_qc = source_qc,
    source_flow = source_flow,
    interface_contract = interface_contract,
    scaling = scaling,
    prep_qc = prep_qc,
    auxiliary_dictionary = auxiliary_dictionary,
    imputation_missingness = add_imputation_metadata(imputed$missingness),
    imputation_diagnostics = add_imputation_metadata(imputed$diagnostics),
    imputation_roles = add_imputation_metadata(imputed$roles),
    imputation_chain_trace = add_imputation_metadata(imputed$chain_trace),
    imputation_chain_summary = add_imputation_metadata(imputed$chain_summary),
    imputation_distributions = add_imputation_metadata(
      imputed$distribution_diagnostics
    ),
    predictor_transformations = add_imputation_metadata(
      imputed$predictor_transformations
    ),
    imputation_logged_events = add_imputation_metadata(
      imputed$logged_event_summary
    ),
    imputation_specification = add_imputation_metadata(imputed$specification),
    probability_diagnostics = do.call(rbind, probability_qc),
    weight_diagnostics = do.call(rbind, weight_qc),
    wave_weight_diagnostics = do.call(rbind, wave_weight_qc),
    weight_model_specification = do.call(rbind, model_specification),
    fit_diagnostics = do.call(rbind, fit_diagnostics),
    cluster_diagnostics = do.call(rbind, cluster_diagnostics),
    formula_specification = do.call(rbind, formula_specification),
    analysis_weight_diagnostics = do.call(rbind, analysis_weight_qc),
    runtime = data.frame(
      marker = marker, phase = phase,
      imputations_n = m, iterations_n = maxit,
      elapsed_seconds = .p4_elapsed(marker_started),
      stringsAsFactors = FALSE
    )
  )
  rm(fits, imputed, prepared_observed, imputation_frame)
  invisible(gc())
  output
}

synthetic_tests <- do.call(rbind, list(
  .p4_run_test("run_exposure_score_self_tests", run_exposure_score_self_tests),
  .p4_run_test("self_check_cognition_scores", self_check_cognition_scores),
  .p4_run_test(
    "run_cognitive_outcomes_self_tests", run_cognitive_outcomes_self_tests
  ),
  .p4_run_test(
    "run_build_cognitive_outcomes_self_tests",
    run_build_cognitive_outcomes_self_tests
  ),
  .p4_run_test("run_followup_states_self_tests", run_followup_states_self_tests),
  .p4_run_test(
    "run_covariate_harmonization_self_tests",
    run_covariate_harmonization_self_tests
  ),
  .p4_run_test(
    "run_build_exposure_panel_self_tests", run_build_exposure_panel_self_tests
  ),
  .p4_run_test(
    "run_build_cognition_panel_self_tests", run_build_cognition_panel_self_tests
  ),
  .p4_run_test(
    "run_build_followup_tracking_self_tests",
    run_build_followup_tracking_self_tests
  ),
  .p4_run_test(
    "run_build_covariate_panel_self_tests", run_build_covariate_panel_self_tests
  ),
  .p4_run_test("run_cohort_helper_self_tests", run_cohort_helper_self_tests),
  .p4_run_test(
    "run_final_cohort_construction_self_tests",
    run_final_cohort_construction_self_tests
  ),
  .p4_run_test(
    "run_imputation_helpers_self_tests", run_imputation_helpers_self_tests
  ),
  .p4_run_test(
    "run_primary_model_prep_self_tests", run_primary_model_prep_self_tests
  ),
  .p4_run_test("run_ipcw_models_self_tests", run_ipcw_models_self_tests),
  .p4_run_test(
    "run_community_cluster_gate_self_tests",
    .p4_community_cluster_gate_self_tests
  )
))
rownames(synthetic_tests) <- NULL
if (any(synthetic_tests$status != "passed")) {
  .p4_assert_aggregate(synthetic_tests, "synthetic_tests")
  utils::write.csv(
    synthetic_tests, file.path(output_dir, "04_synthetic_tests.csv"),
    row.names = FALSE, na = ""
  )
  stop("A formal synthetic IPCW gate failed; no real data were read.",
       call. = FALSE)
}

required_archives <- unique(unname(archive_paths[c(
  "wave2011_questionnaire", "wave2011_blood", "wave2013",
  "wave2015_questionnaire", "wave2015_blood", "wave2018", "wave2020"
)]))
missing_archives <- required_archives[!file.exists(required_archives)]
if (length(missing_archives)) {
  stop("Required CHARLS archive(s) are absent: ",
       paste(basename(missing_archives), collapse = ", "), call. = FALSE)
}

reader <- function(archive_path, member, columns) {
  charls_read_dta_columns(
    archive = archive_path, member = member, columns = columns,
    strict = TRUE, n_max = Inf
  )
}

build_started <- proc.time()[["elapsed"]]
exposure_sources <- .ep_read_exposure_sources(
  archive_paths = archive_paths,
  archive_members = archive_members,
  wave_maps = exposure_wave_maps,
  archive_reader = reader,
  wave2011_interview_map = c(
    interview_year = "iyear", interview_month = "imonth"
  )
)
exposure_panel <- build_exposure_panel_from_frames(
  wave2011 = exposure_sources$wave2011,
  wave2015 = exposure_sources$wave2015,
  constants = analysis_constants,
  source_join_qc = exposure_sources$join_qc
)
cognition_panel <- build_cognition_panel(
  archive_paths = archive_paths,
  archive_members = archive_members,
  wave_maps = cognition_wave_maps,
  date_maps = cognition_date_maps,
  archive_reader = charls_read_dta_columns,
  scorer = score_charls_cognition,
  multiselect_encoding = "option_code"
)
tracking_panel <- build_followup_tracking_panel(
  archive_paths = archive_paths,
  archive_members = archive_members,
  tracking_maps = followup_tracking_maps,
  archive_reader = charls_read_dta_columns
)
covariate_result <- build_baseline_covariate_panel(
  archive_paths = archive_paths,
  archive_members = archive_members,
  covariate_maps = covariate_wave_maps,
  archive_reader = charls_read_dta_columns
)
covariate_panel <- covariate_result$panel
assessment_age_panel <- build_assessment_age_panel(
  archive_paths = archive_paths,
  archive_members = archive_members,
  age_maps = assessment_age_maps,
  archive_reader = charls_read_dta_columns
)
frozen_cutoff_result <- derive_frozen_2015_cutoffs_from_panels(
  cognition_panel = cognition_panel,
  age_panel = assessment_age_panel,
  covariate_panel = covariate_panel
)
cognitive_outcome_panel <- build_cognitive_outcome_panel(
  cognition_panel = cognition_panel,
  age_panel = assessment_age_panel,
  covariate_panel = covariate_panel,
  cutoffs = frozen_cutoff_result$cutoffs
)
final_cohort_result <- construct_final_cohorts(
  standardized_2011_exposure = exposure_sources$wave2011,
  exposure_panel = exposure_panel,
  cognition_panel = cognition_panel,
  tracking_panel = tracking_panel,
  covariate_panel = covariate_panel,
  cognitive_outcome_panel = cognitive_outcome_panel,
  constants = analysis_constants
)
membership <- final_cohort_result$in_memory_membership
build_seconds <- .p4_elapsed(build_started)

markers <- data.frame(
  marker = c("CHG-WC", "CHG-CVAI"),
  exposure_column = c("chg_wc_twa", "chg_cvai_twa"),
  pilot_seed = analysis_constants$random_seed + c(401L, 402L),
  formal_seed = analysis_constants$random_seed + c(411L, 412L),
  stringsAsFactors = FALSE
)

message("Running aggregate-only two-imputation IPOW pilot gate.")
pilot_results <- vector("list", nrow(markers))
pilot_gate_rows <- vector("list", nrow(markers))
for (j in seq_len(nrow(markers))) {
  marker <- markers$marker[j]
  pilot_started <- proc.time()[["elapsed"]]
  error_message <- ""
  pilot_result <- tryCatch(
    .p4_fit_marker(
      marker = marker,
      exposure_column = markers$exposure_column[j],
      seed = markers$pilot_seed[j],
      m = 2L, maxit = 5L, phase = "pilot",
      membership = membership,
      exposure_panel = exposure_panel,
      cognition_panel = cognition_panel,
      tracking_panel = tracking_panel,
      covariate_panel = covariate_panel
    ),
    error = function(error) {
      error_message <<- conditionMessage(error)
      NULL
    }
  )
  # Assign through single-bracket list replacement so a failed `NULL` result
  # keeps its marker slot instead of deleting the element and shifting indexes.
  pilot_results[j] <- list(pilot_result)
  pilot_gate_rows[[j]] <- data.frame(
    marker = marker,
    gate = "two-imputation, five-iteration B4 IPOW pilot",
    status = if (is.null(pilot_result)) "failed" else "passed",
    elapsed_seconds = .p4_elapsed(pilot_started),
    message = error_message,
    stringsAsFactors = FALSE
  )
}
pilot_gate <- do.call(rbind, pilot_gate_rows)
if (any(pilot_gate$status != "passed")) {
  stale_pilot_paths <- list.files(
    output_dir,
    pattern = "^04_pilot_.*\\.(csv|md)$",
    full.names = TRUE
  )
  if (length(stale_pilot_paths)) {
    # These are driver-owned aggregate pilot artifacts only. Remove them so a
    # newly failed gate cannot coexist with, and be mistaken for, an older
    # successful pilot release.
    unlink(stale_pilot_paths, recursive = FALSE, force = TRUE)
  }
  rm(
    exposure_sources, exposure_panel, cognition_panel, tracking_panel,
    covariate_result, covariate_panel, assessment_age_panel,
    frozen_cutoff_result, cognitive_outcome_panel, final_cohort_result,
    membership, pilot_results
  )
  invisible(gc())
  .p4_assert_aggregate(synthetic_tests, "synthetic_tests")
  .p4_assert_aggregate(pilot_gate, "pilot_gate")
  utils::write.csv(
    synthetic_tests, file.path(output_dir, "04_synthetic_tests.csv"),
    row.names = FALSE, na = ""
  )
  utils::write.csv(
    pilot_gate, file.path(output_dir, "04_pilot_gate.csv"),
    row.names = FALSE, na = ""
  )
  failed_report <- c(
    "# IPOW four-weight pilot gate",
    "",
    "The current pilot failed. Formal m=30 fitting was not started.",
    "All earlier 04 pilot result artifacts were removed as superseded.",
    "",
    paste0("- ", pilot_gate$marker, ": ", pilot_gate$message),
    "",
    "No participant identifiers or participant rows were persisted."
  )
  writeLines(
    failed_report,
    file.path(output_dir, "04_pilot_report.md"),
    useBytes = TRUE
  )
  stop("The real-data IPOW pilot gate failed; formal m=30 fitting stopped.",
       call. = FALSE)
}
pilot_only <- identical(
  Sys.getenv("CHARLS_IPCW_PILOT_ONLY", unset = "0"), "1"
)
if (pilot_only) {
  pilot_outputs <- list(
    synthetic_tests = synthetic_tests,
    pilot_gate = pilot_gate,
    pilot_source_qc = .p4_bind(pilot_results, "source_qc"),
    pilot_pooled_models = .p4_bind(pilot_results, "pooled"),
    pilot_per_imputation = .p4_bind(pilot_results, "per_imputation"),
    pilot_selection_probability_diagnostics =
      .p4_bind(pilot_results, "probability_diagnostics"),
    pilot_ipcw_weight_diagnostics =
      .p4_bind(pilot_results, "weight_diagnostics"),
    pilot_wave_ipcw_weight_diagnostics =
      .p4_bind(pilot_results, "wave_weight_diagnostics"),
    pilot_analysis_weight_diagnostics =
      .p4_bind(pilot_results, "analysis_weight_diagnostics"),
    pilot_fit_diagnostics = .p4_bind(pilot_results, "fit_diagnostics"),
    pilot_cluster_diagnostics =
      .p4_bind(pilot_results, "cluster_diagnostics"),
    pilot_formula_specification =
      .p4_bind(pilot_results, "formula_specification"),
    pilot_runtime = .p4_bind(pilot_results, "runtime")
  )
  for (name in names(pilot_outputs)) {
    .p4_assert_aggregate(pilot_outputs[[name]], name)
  }
  pilot_pooled <- pilot_outputs$pilot_pooled_models
  pilot_weight_label <- unname(c(
    unweighted = "unweighted",
    blood_weight_2015 = "2015 Blood_weight-only",
    ipcw = "IPOW",
    blood_weight_2015_x_ipcw = "2015 Blood_weight x IPOW"
  )[pilot_pooled$weight_specification])
  pilot_report <- c(
    "# IPOW four-weight pilot gate",
    "",
    "Pilot only; formal m=30 fitting was not started.",
    "",
    paste0(
      "- ", pilot_pooled$marker, " / ",
      pilot_weight_label, " / ",
      pilot_pooled$inference_role, ": estimate ",
      formatC(pilot_pooled$estimate, digits = 4, format = "f"),
      ", 95% CI ",
      formatC(pilot_pooled$conf_low, digits = 4, format = "f"), " to ",
      formatC(pilot_pooled$conf_high, digits = 4, format = "f"),
      "; analysis n=", pilot_pooled$analysis_participants_n,
      "; cluster unit=", pilot_pooled$cluster_unit,
      "; complete-data clusters=",
      pilot_pooled$complete_data_clusters_n,
      "; complete-data df=", pilot_pooled$complete_data_df,
      "; excluded for Blood_weight=",
      pilot_pooled$
        excluded_missing_or_nonpositive_blood_weight_participants_n,
      "."
    ),
    "",
    paste(
      "Community/PSU-cluster sandwich inference is primary with",
      "complete-data df Gcommunity-1; participant-cluster inference is",
      "reported only as a sensitivity. Point estimates are identical across",
      "the two inference roles within each marker and weight specification."
    ),
    paste(
      "IPOW denotes visit-specific inverse-probability-of-observation",
      "weighting; machine-readable specification keys retain their locked",
      "legacy names."
    ),
    "",
    "All estimates are pilot diagnostics and are not manuscript results.",
    "No participant identifiers or participant rows are persisted."
  )
  rm(
    exposure_sources, exposure_panel, cognition_panel, tracking_panel,
    covariate_result, covariate_panel, assessment_age_panel,
    frozen_cutoff_result, cognitive_outcome_panel, final_cohort_result,
    membership, pilot_results, pilot_pooled, pilot_weight_label
  )
  invisible(gc())
  pilot_file_map <- c(
    synthetic_tests = "04_synthetic_tests.csv",
    pilot_gate = "04_pilot_gate.csv",
    pilot_source_qc = "04_pilot_source_qc.csv",
    pilot_pooled_models = "04_pilot_pooled_models.csv",
    pilot_per_imputation = "04_pilot_per_imputation.csv",
    pilot_selection_probability_diagnostics =
      "04_pilot_selection_probability_diagnostics.csv",
    pilot_ipcw_weight_diagnostics =
      "04_pilot_ipcw_weight_diagnostics.csv",
    pilot_wave_ipcw_weight_diagnostics =
      "04_pilot_wave_ipcw_weight_diagnostics.csv",
    pilot_analysis_weight_diagnostics =
      "04_pilot_analysis_weight_diagnostics.csv",
    pilot_fit_diagnostics = "04_pilot_fit_diagnostics.csv",
    pilot_cluster_diagnostics = "04_pilot_cluster_diagnostics.csv",
    pilot_formula_specification = "04_pilot_formula_specification.csv",
    pilot_runtime = "04_pilot_runtime.csv"
  )
  for (name in names(pilot_file_map)) {
    utils::write.csv(
      pilot_outputs[[name]],
      file.path(output_dir, pilot_file_map[[name]]),
      row.names = FALSE, na = ""
    )
  }
  pilot_report_path <- file.path(output_dir, "04_pilot_report.md")
  writeLines(pilot_report, pilot_report_path, useBytes = TRUE)
  pilot_written <- c(
    file.path(output_dir, unname(pilot_file_map)), pilot_report_path
  )
  for (path in pilot_written) {
    lines <- readLines(path, warn = FALSE)
    if (any(grepl(
      "(?<![0-9.])[0-9]{12}(?![0-9.])", lines, perl = TRUE
    ))) {
      stop("Pilot privacy scan found an identifier-like value.", call. = FALSE)
    }
    if (grepl("\\.csv$", path, ignore.case = TRUE) && length(lines)) {
      header <- tolower(gsub(
        '^"|"$', "", strsplit(lines[1L], ",", fixed = TRUE)[[1L]]
      ))
      if (any(header %in% c(
        "id", "personid", "participantid", "householdid", "communityid"
      ))) {
        stop("Pilot privacy scan found an identifier column.", call. = FALSE)
      }
    }
  }
  message("Pilot-only gate complete. Formal m=30 fitting was not started.")
  quit(save = "no", status = 0L, runLast = FALSE)
}
rm(pilot_results)
invisible(gc())

message("Pilot gate passed; running formal 30-imputation IPOW sensitivities.")
formal_results <- vector("list", nrow(markers))
for (j in seq_len(nrow(markers))) {
  formal_results[[j]] <- .p4_fit_marker(
    marker = markers$marker[j],
    exposure_column = markers$exposure_column[j],
    seed = markers$formal_seed[j],
    m = 30L, maxit = 20L, phase = "formal",
    membership = membership,
    exposure_panel = exposure_panel,
    cognition_panel = cognition_panel,
    tracking_panel = tracking_panel,
    covariate_panel = covariate_panel
  )
}

formal_postfit_gates <- .p4_formal_postfit_gates(formal_results)

source_qc <- .p4_bind(formal_results, "source_qc")
existing_b4_path <- file.path(output_dir, "01_final_cohort_flow.csv")
if (!file.exists(existing_b4_path)) {
  stop("The existing aggregate 01_final_cohort_flow.csv is required for B4 reconciliation.",
       call. = FALSE)
}
existing_flow <- utils::read.csv(existing_b4_path, stringsAsFactors = FALSE)
existing_b4 <- existing_flow[
  existing_flow$cohort == "Cohort B-continuous" &
    existing_flow$stage_code == "B4",
  c("marker", "remaining_n"), drop = FALSE
]
existing_b4$remaining_n <- .p4_numeric(existing_b4$remaining_n)
source_qc$existing_01_B4_n <- existing_b4$remaining_n[
  match(source_qc$marker, existing_b4$marker)
]
source_qc$reconciles_with_existing_01_B4 <-
  source_qc$B4_source_n == source_qc$existing_01_B4_n
if (anyNA(source_qc$reconciles_with_existing_01_B4) ||
    any(!source_qc$reconciles_with_existing_01_B4)) {
  stop("Current IPCW B4 sources do not reconcile with aggregate 01 outputs.",
       call. = FALSE)
}

analysis_weight_specification <- do.call(rbind, lapply(
  markers$marker, function(marker) {
    data.frame(
      marker = marker,
      weight_specification = c(
        "unweighted", "blood_weight_2015", "ipcw",
        "blood_weight_2015_x_ipcw"
      ),
      released_weight = c(
        "not used", "2015 Blood_weight", "not used", "2015 Blood_weight"
      ),
      released_weight_imputed = FALSE,
      missing_or_nonpositive_policy =
        "exclude only from the corresponding released-weight sensitivity",
      normalization = "mean 1 within observed analysis wave",
      cross_wave_weight_multiplication = FALSE,
      inferential_model_fitted = TRUE,
      estimator = paste(
        "marginal Gaussian GEE with working independence and",
        "primary one-way CHARLS community/PSU-cluster sandwich inference;",
        "participant-cluster sandwich sensitivity"
      ),
      primary_cluster_unit = "CHARLS community/PSU",
      primary_complete_data_df_rule = "G_community - 1",
      sensitivity_cluster_unit = "participant",
      sensitivity_complete_data_df_rule = "N_participant - 1",
      estimand = "exposure-by-actual-time association",
      confirmatory_status = "prespecified sensitivity; not confirmatory",
      stringsAsFactors = FALSE
    )
  }
))

aggregate_outputs <- list(
  synthetic_tests = synthetic_tests,
  pilot_gate = pilot_gate,
  formal_postfit_gates = formal_postfit_gates,
  source_qc = source_qc,
  source_flow = .p4_bind(formal_results, "source_flow"),
  interface_contract = .p4_bind(formal_results, "interface_contract"),
  exposure_standardization = .p4_bind(formal_results, "scaling"),
  imputation_prep_qc = .p4_bind(formal_results, "prep_qc"),
  imputation_auxiliary_dictionary =
    .p4_bind(formal_results, "auxiliary_dictionary"),
  imputation_missingness =
    .p4_bind(formal_results, "imputation_missingness"),
  imputation_diagnostics =
    .p4_bind(formal_results, "imputation_diagnostics"),
  imputation_roles = .p4_bind(formal_results, "imputation_roles"),
  imputation_chain_trace =
    .p4_bind(formal_results, "imputation_chain_trace"),
  imputation_chain_summary =
    .p4_bind(formal_results, "imputation_chain_summary"),
  imputation_distributions =
    .p4_bind(formal_results, "imputation_distributions"),
  predictor_transformations =
    .p4_bind(formal_results, "predictor_transformations"),
  imputation_logged_events =
    .p4_bind(formal_results, "imputation_logged_events"),
  imputation_specification =
    .p4_bind(formal_results, "imputation_specification"),
  selection_probability_diagnostics =
    .p4_bind(formal_results, "probability_diagnostics"),
  weight_diagnostics = .p4_bind(formal_results, "weight_diagnostics"),
  wave_weight_diagnostics =
    .p4_bind(formal_results, "wave_weight_diagnostics"),
  weight_model_specification =
    .p4_bind(formal_results, "weight_model_specification"),
  gee_per_imputation = .p4_bind(formal_results, "per_imputation"),
  gee_fit_diagnostics = .p4_bind(formal_results, "fit_diagnostics"),
  gee_cluster_diagnostics =
    .p4_bind(formal_results, "cluster_diagnostics"),
  gee_formula_specification =
    .p4_bind(formal_results, "formula_specification"),
  pooled_models = .p4_bind(formal_results, "pooled"),
  analysis_weight_diagnostics =
    .p4_bind(formal_results, "analysis_weight_diagnostics"),
  analysis_weight_specification = analysis_weight_specification,
  runtime = rbind(
    data.frame(
      marker = "all", phase = "real-data in-memory build",
      imputations_n = NA_integer_, iterations_n = NA_integer_,
      elapsed_seconds = build_seconds, stringsAsFactors = FALSE
    ),
    .p4_bind(formal_results, "runtime"),
    data.frame(
      marker = "all", phase = "total through aggregation",
      imputations_n = 30L, iterations_n = 20L,
      elapsed_seconds = .p4_elapsed(started_all), stringsAsFactors = FALSE
    )
  )
)

for (name in names(aggregate_outputs)) {
  .p4_assert_aggregate(aggregate_outputs[[name]], name)
}

pooled_report <- aggregate_outputs$pooled_models
pooled_weight_label <- unname(c(
  unweighted = "unweighted",
  blood_weight_2015 = "2015 Blood_weight-only",
  ipcw = "IPOW",
  blood_weight_2015_x_ipcw = "2015 Blood_weight x IPOW"
)[pooled_report$weight_specification])
released_precision <- aggregate_outputs$analysis_weight_diagnostics[
  aggregate_outputs$analysis_weight_diagnostics$weight_specification %in%
    c("blood_weight_2015", "blood_weight_2015_x_ipcw"),
  , drop = FALSE
]
released_weight_max <- max(
  .p4_numeric(released_precision$normalized_weight_max), na.rm = TRUE
)
released_weight_min_ess <- min(
  .p4_numeric(released_precision$effective_sample_size), na.rm = TRUE
)
report_lines <- c(
  "# Formal B4-source IPOW continuous-cognition sensitivity",
  "",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  "",
  "## Status",
  "",
  paste0(
    "- Synthetic gates: ", sum(synthetic_tests$status == "passed"), "/",
    nrow(synthetic_tests), " passed."
  ),
  paste0(
    "- Real-data pilots: ", sum(pilot_gate$status == "passed"), "/",
    nrow(pilot_gate), " passed."
  ),
  "- Formal missing-covariate analysis: m=30, maxit=20, covariates only.",
  paste0(
    "- Formal post-fit gates: ",
    sum(formal_postfit_gates$status == "passed"), "/",
    nrow(formal_postfit_gates), " passed."
  ),
  "- Exposure, cognition, death, eligibility, and identifiers were not imputed.",
  "- B4 source counts reconciled with the existing aggregate 01 flow.",
  "",
  "## Four prespecified marginal GEE weight specifications",
  "",
  paste0(
    "- ", pooled_report$marker, " / ",
    pooled_weight_label, " / ",
    pooled_report$inference_role, " [", pooled_report$cluster_unit, "]: ",
    formatC(pooled_report$estimate, digits = 4, format = "f"),
    " cognition points/year per SD (95% CI ",
    formatC(pooled_report$conf_low, digits = 4, format = "f"), " to ",
    formatC(pooled_report$conf_high, digits = 4, format = "f"),
    "; p=", formatC(pooled_report$p_value, digits = 4, format = "f"),
    "; complete-data clusters=", pooled_report$complete_data_clusters_n,
    "; complete-data df=", pooled_report$complete_data_df, ")."
  ),
  "",
  "These are marginal association sensitivities. Only specifications containing",
  "IPOW use the modeled alive-cognition observation weights. None is a causal",
  "effect, and none replaces the confirmatory mixed model.",
  "",
  "## Four prespecified weight specifications",
  "",
  "Unweighted, 2015 Blood_weight-only, IPOW-only, and 2015 Blood_weight x",
  "IPOW marginal GEEs were fitted and pooled separately. Released-weight",
  "specifications use only the 2015 blood weight, exclude missing/nonpositive",
  "weights only from those specifications, and report the resulting sample",
  "difference. For all four specifications, one-way CHARLS community/PSU-",
  "cluster sandwich inference is primary and uses complete-data df",
  "Gcommunity-1 in Barnard-Rubin pooling. Participant-cluster sandwich",
  "inference is retained only as an explicitly named sensitivity and uses",
  "complete-data df Nparticipant-1. The two roles share exactly the same point",
  "estimate within each marker and weight specification.",
  paste0(
    "The released-weight specifications reached a maximum normalized weight of ",
    formatC(released_weight_max, digits = 2, format = "f"),
    " and a minimum wave-specific effective sample size of ",
    formatC(released_weight_min_ess, digits = 1, format = "f"), "."
  ),
  "These are precision and weight-instability diagnostics; they are not causal",
  "evidence and must not be interpreted as strengthening an association.",
  "",
  "## Privacy",
  "",
  "Only aggregate QC, diagnostics, specifications, and model estimates are",
  "persisted. No participant identifiers or participant rows are written."
)

rm(
  exposure_sources, exposure_panel, cognition_panel, tracking_panel,
  covariate_result, covariate_panel, assessment_age_panel,
  frozen_cutoff_result, cognitive_outcome_panel, final_cohort_result,
  membership, formal_results, existing_flow, existing_b4, pooled_report,
  pooled_weight_label, released_precision, released_weight_max,
  released_weight_min_ess
)
invisible(gc())

file_map <- c(
  synthetic_tests = "04_synthetic_tests.csv",
  pilot_gate = "04_pilot_gate.csv",
  formal_postfit_gates = "04_formal_postfit_gates.csv",
  source_qc = "04_source_qc.csv",
  source_flow = "04_source_flow.csv",
  interface_contract = "04_interface_contract.csv",
  exposure_standardization = "04_exposure_standardization.csv",
  imputation_prep_qc = "04_imputation_prep_qc.csv",
  imputation_auxiliary_dictionary =
    "04_imputation_auxiliary_dictionary.csv",
  imputation_missingness = "04_imputation_missingness.csv",
  imputation_diagnostics = "04_imputation_diagnostics.csv",
  imputation_roles = "04_imputation_roles.csv",
  imputation_chain_trace = "04_imputation_chain_trace.csv",
  imputation_chain_summary = "04_imputation_chain_summary.csv",
  imputation_distributions = "04_imputation_distributions.csv",
  predictor_transformations = "04_predictor_transformations.csv",
  imputation_logged_events = "04_imputation_logged_events.csv",
  imputation_specification = "04_imputation_specification.csv",
  selection_probability_diagnostics =
    "04_selection_probability_diagnostics.csv",
  weight_diagnostics = "04_weight_diagnostics.csv",
  wave_weight_diagnostics = "04_wave_weight_diagnostics.csv",
  weight_model_specification = "04_weight_model_specification.csv",
  gee_per_imputation = "04_gee_per_imputation.csv",
  gee_fit_diagnostics = "04_gee_fit_diagnostics.csv",
  gee_cluster_diagnostics = "04_gee_cluster_diagnostics.csv",
  gee_formula_specification = "04_gee_formula_specification.csv",
  pooled_models = "04_pooled_models.csv",
  analysis_weight_diagnostics = "04_analysis_weight_diagnostics.csv",
  analysis_weight_specification = "04_analysis_weight_specification.csv",
  runtime = "04_runtime.csv"
)
for (name in names(file_map)) {
  utils::write.csv(
    aggregate_outputs[[name]], file.path(output_dir, file_map[[name]]),
    row.names = FALSE, na = ""
  )
}
writeLines(
  report_lines,
  file.path(output_dir, "04_ipcw_continuous_sensitivity_report.md"),
  useBytes = TRUE
)

written_files <- c(
  file.path(output_dir, unname(file_map)),
  file.path(output_dir, "04_ipcw_continuous_sensitivity_report.md")
)
for (path in written_files) {
  lines <- readLines(path, warn = FALSE)
  if (any(grepl(
    "(?<![0-9.])[0-9]{12}(?![0-9.])", lines, perl = TRUE
  ))) {
    stop("Privacy scan found a 12-digit identifier-like value in ",
         basename(path), ".", call. = FALSE)
  }
  if (grepl("\\.csv$", path, ignore.case = TRUE) && length(lines)) {
    header <- strsplit(lines[1L], ",", fixed = TRUE)[[1L]]
    header <- tolower(gsub('^"|"$', "", header))
    if (any(header %in% c(
      "id", "personid", "participantid", "householdid", "communityid"
    ))) {
      stop("Privacy scan found an identifier column in ", basename(path), ".",
           call. = FALSE)
    }
  }
}

message(
  "Formal IPOW sensitivity complete. Aggregate report: ",
  file.path(output_dir, "04_ipcw_continuous_sensitivity_report.md")
)
