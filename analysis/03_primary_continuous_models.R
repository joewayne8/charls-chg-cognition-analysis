# Locked B-continuous CHG-WC confirmatory and CHG-CVAI key-secondary models.
#
# This script independently rebuilds the frozen panels, imputes only the 13
# baseline adjustment covariates, fits participant random-intercept REML models
# with community-clustered CR2 inference, and persists aggregate results only.

options(stringsAsFactors = FALSE)

.p3_script_path <- function() {
  arguments <- commandArgs(trailingOnly = FALSE)
  file_argument <- grep("^--file=", arguments, value = TRUE)
  if (length(file_argument)) {
    return(normalizePath(
      sub("^--file=", "", file_argument[[1L]]),
      winslash = "/", mustWork = TRUE
    ))
  }
  normalizePath(
    file.path(getwd(), "analysis", "03_primary_continuous_models.R"),
    winslash = "/", mustWork = TRUE
  )
}

script_path <- .p3_script_path()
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
  "final_cohort_construction.R", "model_input_construction.R",
  "imputation_helpers.R", "primary_model_prep.R", "continuous_models.R"
)) {
  source(file.path(analysis_dir, "R", module))
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
started_all <- proc.time()[["elapsed"]]

.p3_elapsed <- function(start) unname(proc.time()[["elapsed"]] - start)

.p3_run_test <- function(name, test) {
  started <- proc.time()[["elapsed"]]
  message <- ""
  status <- tryCatch(
    {
      test()
      "passed"
    },
    error = function(error) {
      message <<- conditionMessage(error)
      "failed"
    }
  )
  data.frame(
    test = name, status = status,
    elapsed_seconds = .p3_elapsed(started), message = message,
    stringsAsFactors = FALSE
  )
}

synthetic_tests <- do.call(rbind, list(
  .p3_run_test("run_exposure_score_self_tests", run_exposure_score_self_tests),
  .p3_run_test("self_check_cognition_scores", self_check_cognition_scores),
  .p3_run_test("run_cognitive_outcomes_self_tests",
               run_cognitive_outcomes_self_tests),
  .p3_run_test("run_build_cognitive_outcomes_self_tests",
               run_build_cognitive_outcomes_self_tests),
  .p3_run_test("run_followup_states_self_tests", run_followup_states_self_tests),
  .p3_run_test("run_covariate_harmonization_self_tests",
               run_covariate_harmonization_self_tests),
  .p3_run_test("run_build_exposure_panel_self_tests",
               run_build_exposure_panel_self_tests),
  .p3_run_test("run_build_cognition_panel_self_tests",
               run_build_cognition_panel_self_tests),
  .p3_run_test("run_build_followup_tracking_self_tests",
               run_build_followup_tracking_self_tests),
  .p3_run_test("run_build_covariate_panel_self_tests",
               run_build_covariate_panel_self_tests),
  .p3_run_test("run_cohort_helper_self_tests", run_cohort_helper_self_tests),
  .p3_run_test("run_final_cohort_construction_self_tests",
               run_final_cohort_construction_self_tests),
  .p3_run_test("run_model_input_construction_self_tests",
               run_model_input_construction_self_tests),
  .p3_run_test("run_imputation_helpers_self_tests",
               run_imputation_helpers_self_tests),
  .p3_run_test("run_primary_model_prep_self_tests",
               run_primary_model_prep_self_tests),
  .p3_run_test("run_continuous_models_self_tests",
               run_continuous_models_self_tests)
))
rownames(synthetic_tests) <- NULL
if (any(synthetic_tests$status != "passed")) {
  stop("A formal synthetic test failed; no real-data model was fitted.",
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

.p3_assert_aggregate <- function(data, name) {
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
baseline_marker_panel <- derive_2011_baseline_marker_panel(
  exposure_sources$wave2011, analysis_constants
)
model_input_result <- construct_model_inputs(
  final_cohorts = final_cohort_result,
  baseline_marker_panel = baseline_marker_panel,
  exposure_panel = exposure_panel,
  cognition_panel = cognition_panel,
  cognitive_outcome_panel = cognitive_outcome_panel,
  tracking_panel = tracking_panel,
  covariate_panel = covariate_panel,
  covariate_columns = unique(c(.mi_default_covariates, "communityID"))
)
build_seconds <- .p3_elapsed(build_started)

.p3_factor_contract_table <- function(contract, marker) {
  data.frame(
    marker = marker,
    variable = names(contract$covariate_types),
    model_type = unname(contract$covariate_types),
    frozen_levels = vapply(
      names(contract$covariate_types),
      function(column) {
        level <- contract$factor_levels[[column]]
        if (is.null(level)) NA_character_ else paste(level, collapse = ";")
      },
      character(1L)
    ),
    stringsAsFactors = FALSE
  )
}

.p3_fit_sensitivity_series <- function(
    completed_long, marker, standardization, factor_contract, model_type) {
  if (!model_type %in% c("random_slope", "categorical_wave")) {
    stop("Unsupported continuous-model sensitivity type.", call. = FALSE)
  }
  fits <- vector("list", length(completed_long))
  per_imputation <- vector("list", length(completed_long))
  diagnostics <- vector("list", length(completed_long))
  formulas <- vector("list", length(completed_long))
  for (i in seq_along(completed_long)) {
    fitted <- fit_continuous_lmm(
      data = completed_long[[i]],
      covariates = .ih_locked_covariates,
      id = "ID",
      outcome = "protocol_harmonized_cognition",
      time = "analysis_time_years",
      exposure = "marker_value_for_primary_model",
      wave = "wave", cluster = "communityID",
      model_type = model_type,
      standardization = standardization,
      factor_level_contract = factor_contract,
      missing_covariates = "fail"
    )
    estimand <- fitted$primary_estimand
    per_imputation[[i]] <- data.frame(
      marker = marker, imputation = i, model_type = model_type,
      estimand = estimand$estimand, term = estimand$term,
      units = estimand$units, estimate = estimand$estimate,
      cr2_variance = estimand$cr2_variance,
      cr2_std_error = estimand$cr2_std_error,
      cr2_df = estimand$cr2_df,
      cr2_p_value = estimand$cr2_p_value,
      stringsAsFactors = FALSE
    )
    diagnostics[[i]] <- cbind(
      data.frame(
        marker = marker, imputation = i, stringsAsFactors = FALSE
      ),
      fitted$fit_diagnostics
    )
    formulas[[i]] <- cbind(
      data.frame(
        marker = marker, imputation = i, stringsAsFactors = FALSE
      ),
      fitted$formula_specification
    )
    fitted$fit <- NULL
    fitted$cr2_vcov <- NULL
    fitted$adjusted_predictions <- NULL
    fits[[i]] <- fitted
  }
  per_imputation <- do.call(rbind, per_imputation)
  estimands <- unique(per_imputation$estimand)
  pooled <- do.call(rbind, lapply(estimands, function(estimand) {
    result <- pool_continuous_model_coefficient(
      fits, coefficient = estimand, variance_type = "CR2"
    )
    units <- unique(per_imputation$units[
      per_imputation$estimand == estimand
    ])
    if (length(units) != 1L) {
      stop("Sensitivity estimand units are inconsistent.", call. = FALSE)
    }
    cbind(
      data.frame(
        marker = marker, population = "B-continuous",
        analysis = if (model_type == "random_slope") {
          "30-imputation random-slope sensitivity"
        } else {
          "30-imputation categorical-wave sensitivity"
        },
        confirmatory_status = "mandatory sensitivity",
        model_type = model_type, estimand = estimand, units = units,
        stringsAsFactors = FALSE
      ),
      result
    )
  }))
  list(
    pooled = pooled,
    per_imputation = per_imputation,
    diagnostics = do.call(rbind, diagnostics),
    formula = do.call(rbind, formulas)
  )
}

.p3_fit_marker <- function(marker, exposure_column, seed) {
  membership <- final_cohort_result$in_memory_membership
  standardization <- derive_b_landmark_exposure_standardization(
    membership = membership,
    exposure_panel = exposure_panel,
    marker = marker,
    exposure_column = exposure_column
  )
  long <- model_input_result$b_continuous_long[
    model_input_result$b_continuous_long$marker == marker, , drop = FALSE
  ]
  prepared <- prepare_b_continuous_imputation_frame(
    b_continuous_long = long,
    cognition_panel = cognition_panel,
    tracking_panel = tracking_panel,
    standardization = standardization,
    marker = marker,
    covariates = .ih_locked_covariates,
    cluster = "communityID"
  )
  imputed <- run_locked_covariate_imputation(
    participant_data = prepared$participant_data,
    impute_columns = prepared$impute_columns,
    predictor_columns = prepared$predictor_columns,
    id_column = "ID",
    id_columns = c("ID", "communityID"),
    m = analysis_constants$imputation_count,
    maxit = 20L,
    seed = seed,
    logged_events = "error",
    add_protected_missing_indicators = FALSE,
    standardize_numeric_predictors = TRUE,
    ridge = 1e-4
  )
  completed_long <- lapply(
    imputed$completed,
    function(completed) attach_completed_covariates_to_long(
      b_continuous_long = long,
      completed_participants = completed,
      covariates = .ih_locked_covariates,
      id = "ID", cluster = "communityID"
    )
  )
  factor_contract <- derive_continuous_factor_level_contract(
    completed_long[[1L]], .ih_locked_covariates,
    wave = "wave", time = "analysis_time_years"
  )
  sensitivity_results <- lapply(
    c("random_slope", "categorical_wave"),
    function(model_type) .p3_fit_sensitivity_series(
      completed_long, marker, standardization, factor_contract, model_type
    )
  )
  names(sensitivity_results) <- c("random_slope", "categorical_wave")
  fit_rows <- vector("list", length(completed_long))
  fit_qc <- vector("list", length(completed_long))
  formula_rows <- vector("list", length(completed_long))
  trimmed_fits <- vector("list", length(completed_long))
  for (i in seq_along(completed_long)) {
    fitted <- fit_continuous_lmm(
      data = completed_long[[i]],
      covariates = .ih_locked_covariates,
      id = "ID",
      outcome = "protocol_harmonized_cognition",
      time = "analysis_time_years",
      exposure = "marker_value_for_primary_model",
      wave = "wave", cluster = "communityID",
      model_type = "primary",
      standardization = standardization,
      factor_level_contract = factor_contract,
      missing_covariates = "fail"
    )
    estimand <- fitted$primary_estimand
    fit_rows[[i]] <- data.frame(
      marker = marker, imputation = i,
      estimate = estimand$estimate,
      cr2_variance = estimand$cr2_variance,
      cr2_std_error = estimand$cr2_std_error,
      cr2_df = estimand$cr2_df,
      cr2_p_value = estimand$cr2_p_value,
      model_based_variance = estimand$model_based_variance,
      stringsAsFactors = FALSE
    )
    fit_qc[[i]] <- cbind(
      data.frame(marker = marker, imputation = i, stringsAsFactors = FALSE),
      fitted$fit_diagnostics
    )
    formula_rows[[i]] <- cbind(
      data.frame(marker = marker, imputation = i, stringsAsFactors = FALSE),
      fitted$formula_specification
    )
    fitted$fit <- NULL
    fitted$cr2_vcov <- NULL
    fitted$adjusted_predictions <- NULL
    trimmed_fits[[i]] <- fitted
  }
  per_imputation <- do.call(rbind, fit_rows)
  pooled_cr2 <- pool_continuous_model_coefficient(
    trimmed_fits, coefficient = "exposure_by_time", variance_type = "CR2"
  )
  pooled_model <- pool_continuous_model_coefficient(
    trimmed_fits, coefficient = "exposure_by_time",
    variance_type = "model_based"
  )
  pooled <- rbind(
    cbind(
      data.frame(
        marker = marker, population = "B-continuous",
        analysis = "30-imputation primary",
        confirmatory_status = if (marker == "CHG-WC") {
          "single confirmatory test"
        } else {
          "key-secondary family"
        },
        stringsAsFactors = FALSE
      ),
      pooled_cr2
    ),
    cbind(
      data.frame(
        marker = marker, population = "B-continuous",
        analysis = "30-imputation model-based variance sensitivity",
        confirmatory_status = "variance sensitivity",
        stringsAsFactors = FALSE
      ),
      pooled_model
    )
  )
  pooled$five_year_difference <- pooled$estimate * 5
  pooled$five_year_conf_low <- pooled$conf_low * 5
  pooled$five_year_conf_high <- pooled$conf_high * 5

  complete_case_fit <- fit_continuous_lmm(
    data = long,
    covariates = .ih_locked_covariates,
    id = "ID", outcome = "protocol_harmonized_cognition",
    time = "analysis_time_years",
    exposure = "marker_value_for_primary_model",
    wave = "wave", cluster = "communityID",
    model_type = "primary",
    standardization = standardization,
    factor_level_contract = factor_contract,
    missing_covariates = "complete_case"
  )
  cc <- complete_case_fit$primary_estimand
  complete_case <- data.frame(
    marker = marker,
    population = "B-continuous complete covariates",
    analysis = "complete-case sensitivity",
    confirmatory_status = "named sensitivity",
    coefficient = "exposure_by_time",
    within_imputation_variance_type =
      "community-clustered CR2 with Satterthwaite df",
    imputations_m = 0L,
    estimate = cc$estimate,
    within_variance = cc$cr2_variance,
    between_variance = NA_real_,
    total_variance = cc$cr2_variance,
    std_error = cc$cr2_std_error,
    df = cc$cr2_df,
    rubin_old_df = NA_real_,
    complete_data_df = cc$cr2_df,
    observed_data_df = cc$cr2_df,
    df_method = "single-fit CR2 Satterthwaite df",
    statistic = cc$cr2_statistic,
    p_value = cc$cr2_p_value,
    conf_low = cc$cr2_conf_low,
    conf_high = cc$cr2_conf_high,
    confidence_level = cc$confidence_level,
    relative_increase_in_variance = NA_real_,
    fraction_missing_information = NA_real_,
    monte_carlo_error = NA_real_,
    monte_carlo_error_fraction_of_std_error = NA_real_,
    five_year_difference = cc$estimate * 5,
    five_year_conf_low = cc$cr2_conf_low * 5,
    five_year_conf_high = cc$cr2_conf_high * 5,
    stringsAsFactors = FALSE
  )
  scaling <- data.frame(
    marker = marker,
    exposure_column = exposure_column,
    center = standardization$center,
    scale = standardization$scale,
    reference_n = standardization$reference_n,
    reference_population = standardization$source,
    frozen_before_future_score_selection = TRUE,
    stringsAsFactors = FALSE
  )
  imputation_missingness <- imputed$missingness
  imputation_missingness$marker <- marker
  imputation_diagnostics <- imputed$diagnostics
  imputation_diagnostics$marker <- marker
  imputation_diagnostics$logged_event_policy <- "error"
  imputation_roles <- imputed$roles
  imputation_roles$marker <- marker
  imputation_chain_trace <- imputed$chain_trace
  imputation_chain_trace$marker <- marker
  imputation_chain_summary <- imputed$chain_summary
  imputation_chain_summary$marker <- marker
  imputation_distributions <- imputed$distribution_diagnostics
  imputation_distributions$marker <- marker
  predictor_transformations <- imputed$predictor_transformations
  predictor_transformations$marker <- marker
  auxiliary_dictionary <- prepared$auxiliary_dictionary
  auxiliary_dictionary$marker <- marker
  complete_case_qc <- cbind(
    data.frame(marker = marker, imputation = 0L,
               stringsAsFactors = FALSE),
    complete_case_fit$fit_diagnostics
  )
  complete_case_formula <- cbind(
    data.frame(marker = marker, imputation = 0L,
               stringsAsFactors = FALSE),
    complete_case_fit$formula_specification
  )
  list(
    pooled = pooled,
    complete_case = complete_case,
    per_imputation = per_imputation,
    fit_qc = rbind(do.call(rbind, fit_qc), complete_case_qc),
    formula = rbind(do.call(rbind, formula_rows), complete_case_formula),
    scaling = scaling,
    imputation_missingness = imputation_missingness,
    imputation_diagnostics = imputation_diagnostics,
    imputation_roles = imputation_roles,
    imputation_chain_trace = imputation_chain_trace,
    imputation_chain_summary = imputation_chain_summary,
    imputation_distributions = imputation_distributions,
    predictor_transformations = predictor_transformations,
    auxiliary_dictionary = auxiliary_dictionary,
    imputation_logged_events = {
      events <- imputed$logged_event_summary
      events$marker <- rep(marker, nrow(events))
      events
    },
    factor_contract = .p3_factor_contract_table(factor_contract, marker),
    sensitivity_pooled = do.call(
      rbind, lapply(sensitivity_results, `[[`, "pooled")
    ),
    sensitivity_per_imputation = do.call(
      rbind, lapply(sensitivity_results, `[[`, "per_imputation")
    ),
    sensitivity_fit_diagnostics = do.call(
      rbind, lapply(sensitivity_results, `[[`, "diagnostics")
    ),
    sensitivity_formula = do.call(
      rbind, lapply(sensitivity_results, `[[`, "formula")
    ),
    prep_qc = prepared$aggregate_qc
  )
}

model_started <- proc.time()[["elapsed"]]
marker_results <- list(
  `CHG-WC` = .p3_fit_marker(
    "CHG-WC", "chg_wc_twa", analysis_constants$random_seed
  ),
  `CHG-CVAI` = .p3_fit_marker(
    "CHG-CVAI", "chg_cvai_twa", analysis_constants$random_seed + 1000L
  )
)
model_seconds <- .p3_elapsed(model_started)

.p3_bind <- function(name) do.call(rbind, lapply(marker_results, `[[`, name))
aggregate_outputs <- list(
  synthetic_tests = synthetic_tests,
  exposure_standardization = .p3_bind("scaling"),
  imputation_prep_qc = .p3_bind("prep_qc"),
  imputation_missingness = .p3_bind("imputation_missingness"),
  imputation_diagnostics = .p3_bind("imputation_diagnostics"),
  imputation_roles = .p3_bind("imputation_roles"),
  imputation_chain_trace = .p3_bind("imputation_chain_trace"),
  imputation_chain_summary = .p3_bind("imputation_chain_summary"),
  imputation_distributions = .p3_bind("imputation_distributions"),
  predictor_transformations = .p3_bind("predictor_transformations"),
  auxiliary_dictionary = .p3_bind("auxiliary_dictionary"),
  imputation_logged_events = .p3_bind("imputation_logged_events"),
  factor_level_contract = .p3_bind("factor_contract"),
  primary_pooled_models = rbind(
    .p3_bind("pooled"), .p3_bind("complete_case")
  ),
  primary_per_imputation_qc = .p3_bind("per_imputation"),
  primary_fit_diagnostics = .p3_bind("fit_qc"),
  primary_formula_specification = .p3_bind("formula"),
  continuous_sensitivity_pooled = .p3_bind("sensitivity_pooled"),
  continuous_sensitivity_per_imputation =
    .p3_bind("sensitivity_per_imputation"),
  continuous_sensitivity_fit_diagnostics =
    .p3_bind("sensitivity_fit_diagnostics"),
  continuous_sensitivity_formula = .p3_bind("sensitivity_formula"),
  runtime = data.frame(
    phase = c("rebuild frozen inputs", "fit primary continuous models", "total"),
    elapsed_seconds = c(
      build_seconds, model_seconds, .p3_elapsed(started_all)
    ),
    stringsAsFactors = FALSE
  )
)
for (name in names(aggregate_outputs)) {
  rownames(aggregate_outputs[[name]]) <- NULL
  .p3_assert_aggregate(aggregate_outputs[[name]], name)
}

primary_rows <- aggregate_outputs$primary_pooled_models[
  aggregate_outputs$primary_pooled_models$analysis ==
    "30-imputation primary", , drop = FALSE
]
if (nrow(primary_rows) != 2L ||
    any(primary_rows$imputations_m != analysis_constants$imputation_count) ||
    any(!is.finite(primary_rows$estimate)) ||
    any(!is.finite(primary_rows$total_variance)) ||
    any(aggregate_outputs$imputation_diagnostics$logged_events_n != 0L)) {
  stop("A locked primary-model release invariant failed.", call. = FALSE)
}
assessable_chain <-
  aggregate_outputs$imputation_chain_summary$chain_assessment_available
if (any(
  assessable_chain &
    !aggregate_outputs$imputation_chain_summary$all_chain_statistics_finite
)) {
  stop("An assessable MICE chain has nonfinite diagnostics.", call. = FALSE)
}
sparse_chain_targets <- unique(
  aggregate_outputs$imputation_chain_summary$variable[!assessable_chain]
)
sensitivity_rows <- aggregate_outputs$continuous_sensitivity_pooled
if (nrow(sensitivity_rows) != 6L ||
    any(sensitivity_rows$imputations_m != analysis_constants$imputation_count) ||
    any(!is.finite(sensitivity_rows$estimate)) ||
    any(!is.finite(sensitivity_rows$total_variance)) ||
    any(aggregate_outputs$continuous_sensitivity_fit_diagnostics$warnings_n !=
          0L)) {
  stop("A mandatory continuous sensitivity release invariant failed.",
       call. = FALSE)
}
all_pooled_mc_ratio <- max(c(
  primary_rows$monte_carlo_error_fraction_of_std_error,
  sensitivity_rows$monte_carlo_error_fraction_of_std_error
))

report_lines <- c(
  "# CHARLS Primary Continuous-Model Report",
  "",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  "",
  "## Release boundary",
  "",
  paste(
    "This report contains the prespecified B-continuous random-intercept REML",
    "models. Only baseline adjustment covariates were multiply imputed (m=30);",
    "exposures, observed cognition, eligibility, death, and identifiers were",
    "not imputed. Inference uses community-clustered CR2 variances."
  ),
  "",
  "The CHG-WC exposure-by-time coefficient is the single confirmatory test.",
  "The CHG-CVAI coefficient is key-secondary and will be Holm-adjusted with",
  "the two prespecified event-model tests after those models are complete.",
  "",
  "## Primary estimates",
  "",
  "| Marker | Participants | Center | SD | Points/year per SD | 95% CI | p | 5-year difference |",
  "|---|---:|---:|---:|---:|---:|---:|---:|"
)
for (i in seq_len(nrow(primary_rows))) {
  marker <- primary_rows$marker[i]
  scale_row <- aggregate_outputs$exposure_standardization[
    aggregate_outputs$exposure_standardization$marker == marker, , drop = FALSE
  ]
  prep_row <- aggregate_outputs$imputation_prep_qc[
    aggregate_outputs$imputation_prep_qc$marker == marker, , drop = FALSE
  ]
  report_lines <- c(report_lines, sprintf(
    "| %s | %d | %.4f | %.4f | %.4f | %.4f to %.4f | %s | %.4f |",
    marker, prep_row$participants_n, scale_row$center, scale_row$scale,
    primary_rows$estimate[i], primary_rows$conf_low[i],
    primary_rows$conf_high[i], format.pval(primary_rows$p_value[i], digits = 4,
                                           eps = 0.0001),
    primary_rows$five_year_difference[i]
  ))
}
report_lines <- c(
  report_lines, "", "A negative coefficient denotes faster mean cognitive decline.",
  "These are adjusted associations, not causal effects.", "",
  "## Mandatory continuous sensitivities", "",
  paste(
    "The random-slope coefficient has the same points/year per-SD units as",
    "the primary model. Categorical-wave coefficients are differences in",
    "change from 2015 at the named follow-up wave per 1-SD higher exposure."
  ),
  "",
  "| Marker | Model | Estimand | Estimate | 95% CI | p |",
  "|---|---|---|---:|---:|---:|"
)
for (i in seq_len(nrow(sensitivity_rows))) {
  report_lines <- c(report_lines, sprintf(
    "| %s | %s | %s | %.4f | %.4f to %.4f | %s |",
    sensitivity_rows$marker[i],
    sensitivity_rows$model_type[i],
    sensitivity_rows$estimand[i],
    sensitivity_rows$estimate[i],
    sensitivity_rows$conf_low[i],
    sensitivity_rows$conf_high[i],
    format.pval(sensitivity_rows$p_value[i], digits = 4, eps = 0.0001)
  ))
}
report_lines <- c(
  report_lines, "",
  "## Integrity checks", "",
  paste0("- Formal synthetic tests passed: ", nrow(synthetic_tests), "/",
         nrow(synthetic_tests), "."),
  "- MICE logged events: 0 for both markers.",
  paste0(
    "- Continuous protected auxiliary predictors were centered and scaled ",
    "inside MICE and restored to their original observed values afterward."
  ),
  "- Aggregate chain mean/variance traces and observed-versus-imputed",
  "  distributions are retained for assessable targets; values are suppressed",
  "  for targets with fewer than five missing participants.",
  paste0(
    "- Targets with fewer than five missing values were marked as too sparse ",
    "for chain assessment: ",
    if (length(sparse_chain_targets)) {
      paste(sparse_chain_targets, collapse = ", ")
    } else {
      "none"
    }, "."
  ),
  paste0(
    "- Maximum pooled-estimate Monte Carlo error/SE ratio: ",
    sprintf("%.4f", all_pooled_mc_ratio),
    "."
  ),
  "- Factor levels and the fixed formula were frozen across imputations.",
  "- Complete-case estimates are retained as named sensitivities in the CSV.",
  "- Random-slope and categorical-wave mandatory sensitivities completed with",
  "  no fit warnings and remain separate from the confirmatory coefficient.",
  "- IPCW and B-event models remain prespecified downstream analyses and do",
  "  not redefine this confirmatory model.",
  "", "## Privacy", "",
  "No participant row, score, exposure, or identifier was persisted. Model",
  "objects and all ID-bearing frames were removed before aggregate outputs were written."
)

rm(
  exposure_sources, exposure_panel, cognition_panel, tracking_panel,
  covariate_result, covariate_panel, assessment_age_panel,
  frozen_cutoff_result, cognitive_outcome_panel, final_cohort_result,
  baseline_marker_panel, model_input_result, marker_results, primary_rows
)
invisible(gc())

file_map <- c(
  synthetic_tests = "03_synthetic_tests.csv",
  exposure_standardization = "03_exposure_standardization.csv",
  imputation_prep_qc = "03_imputation_prep_qc.csv",
  imputation_missingness = "03_imputation_missingness.csv",
  imputation_diagnostics = "03_imputation_diagnostics.csv",
  imputation_roles = "03_imputation_roles.csv",
  imputation_chain_trace = "03_imputation_chain_trace.csv",
  imputation_chain_summary = "03_imputation_chain_summary.csv",
  imputation_distributions = "03_imputation_distributions.csv",
  predictor_transformations = "03_predictor_transformations.csv",
  auxiliary_dictionary = "03_imputation_auxiliary_dictionary.csv",
  imputation_logged_events = "03_imputation_logged_events.csv",
  factor_level_contract = "03_factor_level_contract.csv",
  primary_pooled_models = "03_primary_pooled_models.csv",
  primary_per_imputation_qc = "03_primary_per_imputation_qc.csv",
  primary_fit_diagnostics = "03_primary_fit_diagnostics.csv",
  primary_formula_specification = "03_primary_formula_specification.csv",
  continuous_sensitivity_pooled =
    "03_continuous_sensitivity_pooled.csv",
  continuous_sensitivity_per_imputation =
    "03_continuous_sensitivity_per_imputation.csv",
  continuous_sensitivity_fit_diagnostics =
    "03_continuous_sensitivity_fit_diagnostics.csv",
  continuous_sensitivity_formula =
    "03_continuous_sensitivity_formula.csv",
  runtime = "03_runtime.csv"
)
for (name in names(file_map)) {
  utils::write.csv(
    aggregate_outputs[[name]], file.path(output_dir, file_map[[name]]),
    row.names = FALSE, na = ""
  )
}
writeLines(
  report_lines,
  file.path(output_dir, "03_primary_continuous_models_report.md"),
  useBytes = TRUE
)

message(
  "Primary continuous models complete. Aggregate report: ",
  file.path(output_dir, "03_primary_continuous_models_report.md")
)
