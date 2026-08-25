# Aggregate-only descriptive analysis for the frozen CHARLS cohorts.
#
# This script independently rebuilds all in-memory panels from the configured
# archives. It never sources 01_build_cohorts.R, never fits an association
# model, never imputes data, and never writes participant rows or identifiers.

options(stringsAsFactors = FALSE)

.script_path <- function() {
  arguments <- commandArgs(trailingOnly = FALSE)
  file_argument <- grep("^--file=", arguments, value = TRUE)
  if (length(file_argument)) {
    return(normalizePath(
      sub("^--file=", "", file_argument[[1L]]),
      winslash = "/", mustWork = TRUE
    ))
  }
  normalizePath(
    file.path(getwd(), "analysis", "02_descriptive_analysis.R"),
    winslash = "/", mustWork = TRUE
  )
}

script_path <- .script_path()
inferred_project_root <- normalizePath(
  file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE
)
if (!nzchar(Sys.getenv("CHARLS_PROJECT_ROOT", unset = ""))) {
  Sys.setenv(CHARLS_PROJECT_ROOT = inferred_project_root)
}

source(file.path(inferred_project_root, "analysis", "config.R"))
source(file.path(analysis_dir, "R", "archive_io.R"))
source(file.path(analysis_dir, "R", "wave_maps.R"))
source(file.path(analysis_dir, "R", "exposure_scores.R"))
source(file.path(analysis_dir, "R", "cognition_scores.R"))
source(file.path(analysis_dir, "R", "cognitive_outcomes.R"))
source(file.path(analysis_dir, "R", "build_cognitive_outcomes.R"))
source(file.path(analysis_dir, "R", "followup_states.R"))
source(file.path(analysis_dir, "R", "covariate_harmonization.R"))
source(file.path(analysis_dir, "R", "build_exposure_panel.R"))
source(file.path(analysis_dir, "R", "build_cognition_panel.R"))
source(file.path(analysis_dir, "R", "build_followup_tracking.R"))
source(file.path(analysis_dir, "R", "build_covariate_panel.R"))
source(file.path(analysis_dir, "R", "cohort_helpers.R"))
source(file.path(analysis_dir, "R", "final_cohort_construction.R"))
source(file.path(analysis_dir, "R", "model_input_construction.R"))

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

.d_elapsed <- function(start) {
  unname(proc.time()[["elapsed"]] - start)
}

.d_run_test <- function(name, test) {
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
    test = name,
    status = status,
    elapsed_seconds = .d_elapsed(started),
    message = message,
    stringsAsFactors = FALSE
  )
}

synthetic_tests <- do.call(rbind, list(
  .d_run_test("run_exposure_score_self_tests", run_exposure_score_self_tests),
  .d_run_test("self_check_cognition_scores", self_check_cognition_scores),
  .d_run_test(
    "run_cognitive_outcomes_self_tests", run_cognitive_outcomes_self_tests
  ),
  .d_run_test(
    "run_build_cognitive_outcomes_self_tests",
    run_build_cognitive_outcomes_self_tests
  ),
  .d_run_test("run_followup_states_self_tests", run_followup_states_self_tests),
  .d_run_test(
    "run_covariate_harmonization_self_tests",
    run_covariate_harmonization_self_tests
  ),
  .d_run_test(
    "run_build_exposure_panel_self_tests", run_build_exposure_panel_self_tests
  ),
  .d_run_test(
    "run_build_cognition_panel_self_tests", run_build_cognition_panel_self_tests
  ),
  .d_run_test(
    "run_build_followup_tracking_self_tests",
    run_build_followup_tracking_self_tests
  ),
  .d_run_test(
    "run_build_covariate_panel_self_tests",
    run_build_covariate_panel_self_tests
  ),
  .d_run_test("run_cohort_helper_self_tests", run_cohort_helper_self_tests),
  .d_run_test(
    "run_final_cohort_construction_self_tests",
    run_final_cohort_construction_self_tests
  ),
  .d_run_test(
    "run_model_input_construction_self_tests",
    run_model_input_construction_self_tests
  )
))
rownames(synthetic_tests) <- NULL
if (any(synthetic_tests$status != "passed")) {
  stop(
    "A formal synthetic test failed; descriptive construction stopped before ",
    "archive-derived outputs were written.", call. = FALSE
  )
}

required_archives <- unique(unname(archive_paths[c(
  "wave2011_questionnaire", "wave2011_blood", "wave2013",
  "wave2015_questionnaire", "wave2015_blood", "wave2018", "wave2020"
)]))
missing_archives <- required_archives[!file.exists(required_archives)]
if (length(missing_archives)) {
  stop(
    "Required CHARLS archive(s) are absent: ",
    paste(basename(missing_archives), collapse = ", "), call. = FALSE
  )
}

.d_numeric <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  output <- suppressWarnings(as.numeric(x))
  output[!is.finite(output)] <- NA_real_
  output
}

.d_observed <- function(x) {
  output <- !is.na(x)
  if (is.character(x)) output <- output & nzchar(trimws(x))
  output
}

.d_numeric_summary <- function(x) {
  x <- .d_numeric(x)
  observed <- x[is.finite(x)]
  quantiles <- if (length(observed)) {
    stats::quantile(
      observed, probs = c(0, 0.25, 0.5, 0.75, 1),
      na.rm = TRUE, names = FALSE, type = 7
    )
  } else {
    rep(NA_real_, 5L)
  }
  c(
    n = length(observed),
    mean = if (length(observed)) mean(observed) else NA_real_,
    sd = if (length(observed) > 1L) stats::sd(observed) else NA_real_,
    min = quantiles[1L], q25 = quantiles[2L], median = quantiles[3L],
    q75 = quantiles[4L], max = quantiles[5L]
  )
}

.d_assert_aggregate <- function(data, name) {
  if (!is.data.frame(data)) {
    stop("Aggregate output `", name, "` is not a data.frame.", call. = FALSE)
  }
  forbidden <- c(
    "id", "personid", "householdid", "communityid", "participant_row"
  )
  present <- names(data)[tolower(names(data)) %in% forbidden]
  if (length(present)) {
    stop(
      "Aggregate output `", name, "` contains key column(s): ",
      paste(present, collapse = ", "), ".", call. = FALSE
    )
  }
  if (any(vapply(data, is.list, logical(1L)))) {
    stop("Aggregate output `", name, "` contains a list column.",
         call. = FALSE)
  }
  character_columns <- names(data)[vapply(data, is.character, logical(1L))]
  for (column in character_columns) {
    values <- data[[column]]
    if (any(grepl("^[0-9]{12}$", values[!is.na(values)]))) {
      stop(
        "Aggregate output `", name,
        "` contains a 12-digit identifier-like value.", call. = FALSE
      )
    }
  }
  invisible(TRUE)
}

.d_distribution_row <- function(
    cohort_scope, marker, metric, membership_flag, values, population_n) {
  summary <- .d_numeric_summary(values)
  data.frame(
    cohort_scope = cohort_scope,
    marker = marker,
    metric = metric,
    frozen_on_membership_flag = membership_flag,
    population_n = population_n,
    observed_n = as.integer(summary[["n"]]),
    missing_n = population_n - as.integer(summary[["n"]]),
    mean = summary[["mean"]],
    sd = summary[["sd"]],
    min = summary[["min"]],
    q25 = summary[["q25"]],
    median = summary[["median"]],
    q75 = summary[["q75"]],
    max = summary[["max"]],
    stringsAsFactors = FALSE
  )
}

.d_cutpoint_row <- function(distribution) {
  data.frame(
    cohort_scope = distribution$cohort_scope,
    marker = distribution$marker,
    metric = distribution$metric,
    frozen_on_membership_flag = distribution$frozen_on_membership_flag,
    reference_population_n = distribution$population_n,
    reference_observed_n = distribution$observed_n,
    sd_center = distribution$mean,
    sd_scale = distribution$sd,
    quartile_q25 = distribution$q25,
    quartile_q50 = distribution$median,
    quartile_q75 = distribution$q75,
    quartile_boundaries_strict =
      is.finite(distribution$q25) & is.finite(distribution$median) &
      is.finite(distribution$q75) &
      distribution$q25 < distribution$median &
      distribution$median < distribution$q75,
    frozen_before_future_cognition_selection =
      distribution$frozen_on_membership_flag %in%
        c("cohort_a_ipcw_source_eligible", "b_landmark_eligible"),
    stringsAsFactors = FALSE
  )
}

.d_cognition_summary <- function(cohort, marker, wave, score, impairment) {
  summary <- .d_numeric_summary(score)
  data.frame(
    cohort = cohort,
    marker = marker,
    wave = as.integer(wave),
    participants_n = length(score),
    observed_score_n = as.integer(summary[["n"]]),
    mean = summary[["mean"]],
    sd = summary[["sd"]],
    min = summary[["min"]],
    q25 = summary[["q25"]],
    median = summary[["median"]],
    q75 = summary[["q75"]],
    max = summary[["max"]],
    impairment_classified_n = sum(!is.na(impairment)),
    impaired_n = sum(impairment %in% TRUE),
    stringsAsFactors = FALSE
  )
}

.d_as_level <- function(x) {
  if (is.logical(x)) {
    return(ifelse(is.na(x), NA_character_, ifelse(x, "Yes", "No")))
  }
  as.character(x)
}

.d_table1 <- function(data, quartile, covariates) {
  data$exposure_quartile <- quartile
  strata <- c("Overall", "Q1", "Q2", "Q3", "Q4")
  continuous <- intersect(c("age_2011", "cesd10"), covariates)
  rows <- list()
  index <- 0L
  for (variable in covariates) {
    global_levels <- if (!variable %in% continuous) {
      sort(unique(.d_as_level(data[[variable]])[
        !is.na(.d_as_level(data[[variable]]))
      ]))
    } else {
      character()
    }
    for (stratum in strata) {
      selected <- if (stratum == "Overall") {
        rep(TRUE, nrow(data))
      } else {
        data$exposure_quartile == stratum
      }
      selected[is.na(selected)] <- FALSE
      value <- data[[variable]][selected]
      population_n <- sum(selected)
      observed <- .d_observed(value)
      nonmissing_n <- sum(observed)
      missing_n <- population_n - nonmissing_n
      if (variable %in% continuous) {
        numeric_value <- .d_numeric(value)
        mean_value <- if (nonmissing_n) mean(numeric_value, na.rm = TRUE) else NA
        sd_value <- if (nonmissing_n > 1L) {
          stats::sd(numeric_value, na.rm = TRUE)
        } else {
          NA_real_
        }
        index <- index + 1L
        rows[[index]] <- data.frame(
          stratum = stratum,
          stratum_population_n = population_n,
          variable = variable,
          summary_type = "continuous_mean_sd",
          level = NA_character_,
          nonmissing_n = nonmissing_n,
          missing_n = missing_n,
          level_n = NA_integer_,
          percent = NA_real_,
          mean = mean_value,
          sd = sd_value,
          display = if (is.finite(mean_value)) {
            sprintf("%.2f (%.2f)", mean_value, sd_value)
          } else {
            "NA"
          },
          stringsAsFactors = FALSE
        )
      } else {
        level_value <- .d_as_level(value)
        for (level in global_levels) {
          level_n <- sum(level_value == level, na.rm = TRUE)
          percent <- if (nonmissing_n) 100 * level_n / nonmissing_n else NA
          index <- index + 1L
          rows[[index]] <- data.frame(
            stratum = stratum,
            stratum_population_n = population_n,
            variable = variable,
            summary_type = "categorical_n_percent",
            level = level,
            nonmissing_n = nonmissing_n,
            missing_n = missing_n,
            level_n = level_n,
            percent = percent,
            mean = NA_real_,
            sd = NA_real_,
            display = if (is.finite(percent)) {
              sprintf("%d (%.1f%%)", level_n, percent)
            } else {
              "NA"
            },
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  output <- do.call(rbind, rows)
  rownames(output) <- NULL
  output$cohort <- "Cohort B-continuous"
  output$marker <- "CHG-WC"
  output$exposure_metric <- "chg_wc_twa"
  output$quartiles_frozen_on <- "b_landmark_eligible"
  output
}

.d_covariate_missingness <- function(
    membership, covariate_panel, covariates) {
  populations <- c(
    "cohort_a_ipcw_source_eligible", "cohort_a_eligible",
    "b_landmark_eligible", "b_continuous_eligible", "b_event_eligible"
  )
  rows <- list()
  index <- 0L
  for (marker in c("CHG-WC", "CHG-CVAI")) {
    member <- membership[membership$marker == marker, , drop = FALSE]
    for (population in populations) {
      eligible <- as.logical(member[[population]])
      eligible[is.na(eligible)] <- FALSE
      ids <- as.character(member$ID[eligible])
      source_index <- match(ids, as.character(covariate_panel$ID))
      for (variable in covariates) {
        value <- covariate_panel[[variable]][source_index]
        observed_n <- sum(.d_observed(value))
        index <- index + 1L
        rows[[index]] <- data.frame(
          marker = marker,
          population = population,
          variable = variable,
          population_n = length(ids),
          covariate_source_matched_n = sum(!is.na(source_index)),
          observed_n = observed_n,
          missing_n = length(ids) - observed_n,
          missing_percent = if (length(ids)) {
            100 * (length(ids) - observed_n) / length(ids)
          } else {
            NA_real_
          },
          stringsAsFactors = FALSE
        )
      }
    }
  }
  output <- do.call(rbind, rows)
  rownames(output) <- NULL
  output
}

.d_correlation_rows <- function(
    data, variables, cohort_scope, marker, membership_flag) {
  pairs <- utils::combn(variables, 2L, simplify = FALSE)
  output <- lapply(pairs, function(pair) {
    x <- .d_numeric(data[[pair[1L]]])
    y <- .d_numeric(data[[pair[2L]]])
    complete <- is.finite(x) & is.finite(y)
    n <- sum(complete)
    supported <- n >= 3L && stats::sd(x[complete]) > 0 &&
      stats::sd(y[complete]) > 0
    data.frame(
      cohort_scope = cohort_scope,
      marker = marker,
      membership_flag = membership_flag,
      variable_1 = pair[1L],
      variable_2 = pair[2L],
      pairwise_complete_n = n,
      pearson_r = if (supported) {
        stats::cor(x[complete], y[complete], method = "pearson")
      } else {
        NA_real_
      },
      spearman_rho = if (supported) {
        suppressWarnings(stats::cor(
          x[complete], y[complete], method = "spearman"
        ))
      } else {
        NA_real_
      },
      status = if (supported) "supported" else "insufficient_or_zero_variance",
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, output)
}

.d_selection_comparison <- function(data, marker, variables) {
  continuous <- intersect(
    c("marker_twa", "cognition_2015", "age_2011", "cesd10"), variables
  )
  rows <- list()
  index <- 0L
  selected_total <- sum(data$selected_into_b_continuous)
  nonselected_total <- sum(!data$selected_into_b_continuous)
  for (variable in variables) {
    selected_value <- data[[variable]][data$selected_into_b_continuous]
    nonselected_value <- data[[variable]][!data$selected_into_b_continuous]
    if (variable %in% continuous) {
      selected_numeric <- .d_numeric(selected_value)
      nonselected_numeric <- .d_numeric(nonselected_value)
      selected_n <- sum(is.finite(selected_numeric))
      nonselected_n <- sum(is.finite(nonselected_numeric))
      mean_1 <- if (selected_n) mean(selected_numeric, na.rm = TRUE) else NA
      mean_0 <- if (nonselected_n) mean(nonselected_numeric, na.rm = TRUE) else NA
      sd_1 <- if (selected_n > 1L) stats::sd(selected_numeric, na.rm = TRUE) else NA
      sd_0 <- if (nonselected_n > 1L) {
        stats::sd(nonselected_numeric, na.rm = TRUE)
      } else {
        NA_real_
      }
      pooled <- sqrt((sd_1^2 + sd_0^2) / 2)
      smd <- if (is.finite(pooled) && pooled > 0) {
        (mean_1 - mean_0) / pooled
      } else {
        NA_real_
      }
      index <- index + 1L
      rows[[index]] <- data.frame(
        marker = marker,
        source_population = "b_landmark_eligible",
        comparison = "selected_into_b_continuous_vs_not_selected",
        variable = variable,
        summary_type = "continuous_mean_sd",
        level = NA_character_,
        landmark_n = nrow(data),
        selected_total_n = selected_total,
        nonselected_total_n = nonselected_total,
        selected_nonmissing_n = selected_n,
        nonselected_nonmissing_n = nonselected_n,
        selected_mean = mean_1,
        selected_sd = sd_1,
        nonselected_mean = mean_0,
        nonselected_sd = sd_0,
        selected_level_n = NA_integer_,
        nonselected_level_n = NA_integer_,
        selected_percent = NA_real_,
        nonselected_percent = NA_real_,
        standardized_difference = smd,
        stringsAsFactors = FALSE
      )
    } else {
      selected_level <- .d_as_level(selected_value)
      nonselected_level <- .d_as_level(nonselected_value)
      levels <- sort(unique(c(
        selected_level[!is.na(selected_level)],
        nonselected_level[!is.na(nonselected_level)]
      )))
      selected_nonmissing <- sum(!is.na(selected_level))
      nonselected_nonmissing <- sum(!is.na(nonselected_level))
      for (level in levels) {
        n_1 <- sum(selected_level == level, na.rm = TRUE)
        n_0 <- sum(nonselected_level == level, na.rm = TRUE)
        p_1 <- if (selected_nonmissing) n_1 / selected_nonmissing else NA
        p_0 <- if (nonselected_nonmissing) n_0 / nonselected_nonmissing else NA
        pooled_p <- mean(c(p_1, p_0), na.rm = FALSE)
        denominator <- sqrt(pooled_p * (1 - pooled_p))
        smd <- if (is.finite(denominator) && denominator > 0) {
          (p_1 - p_0) / denominator
        } else {
          NA_real_
        }
        index <- index + 1L
        rows[[index]] <- data.frame(
          marker = marker,
          source_population = "b_landmark_eligible",
          comparison = "selected_into_b_continuous_vs_not_selected",
          variable = variable,
          summary_type = "categorical_level_n_percent",
          level = level,
          landmark_n = nrow(data),
          selected_total_n = selected_total,
          nonselected_total_n = nonselected_total,
          selected_nonmissing_n = selected_nonmissing,
          nonselected_nonmissing_n = nonselected_nonmissing,
          selected_mean = NA_real_,
          selected_sd = NA_real_,
          nonselected_mean = NA_real_,
          nonselected_sd = NA_real_,
          selected_level_n = n_1,
          nonselected_level_n = n_0,
          selected_percent = 100 * p_1,
          nonselected_percent = 100 * p_0,
          standardized_difference = smd,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  output <- do.call(rbind, rows)
  rownames(output) <- NULL
  output
}

.d_build_aggregate_outputs <- function() {
  overall_started <- proc.time()[["elapsed"]]
  runtime <- list()

  exposure_archive_reader <- function(archive_path, member, columns) {
    charls_read_dta_columns(
      archive = archive_path, member = member, columns = columns,
      strict = TRUE, n_max = Inf
    )
  }

  started <- proc.time()[["elapsed"]]
  exposure_sources <- .ep_read_exposure_sources(
    archive_paths = archive_paths,
    archive_members = archive_members,
    wave_maps = exposure_wave_maps,
    archive_reader = exposure_archive_reader,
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
  runtime[["exposure"]] <- data.frame(
    phase = "rebuild exposure sources and two-wave panel",
    elapsed_seconds = .d_elapsed(started), stringsAsFactors = FALSE
  )

  started <- proc.time()[["elapsed"]]
  cognition_panel <- build_cognition_panel(
    archive_paths = archive_paths,
    archive_members = archive_members,
    wave_maps = cognition_wave_maps,
    date_maps = cognition_date_maps,
    archive_reader = charls_read_dta_columns,
    scorer = score_charls_cognition,
    multiselect_encoding = "option_code"
  )
  runtime[["cognition"]] <- data.frame(
    phase = "rebuild longitudinal cognition panel",
    elapsed_seconds = .d_elapsed(started), stringsAsFactors = FALSE
  )

  started <- proc.time()[["elapsed"]]
  tracking_panel <- build_followup_tracking_panel(
    archive_paths = archive_paths,
    archive_members = archive_members,
    tracking_maps = followup_tracking_maps,
    archive_reader = charls_read_dta_columns
  )
  tracking_cognition_qc <- followup_tracking_cognition_qc(
    tracking_panel, cognition_panel
  )
  if (any(tracking_cognition_qc$died_with_valid_score_n > 0L)) {
    stop("A valid cognitive score co-occurs with death.", call. = FALSE)
  }
  runtime[["tracking"]] <- data.frame(
    phase = "rebuild follow-up tracking panel",
    elapsed_seconds = .d_elapsed(started), stringsAsFactors = FALSE
  )

  started <- proc.time()[["elapsed"]]
  covariate_result <- build_baseline_covariate_panel(
    archive_paths = archive_paths,
    archive_members = archive_members,
    covariate_maps = covariate_wave_maps,
    archive_reader = charls_read_dta_columns
  )
  covariate_panel <- covariate_result$panel
  runtime[["covariates"]] <- data.frame(
    phase = "rebuild locked baseline covariate panel",
    elapsed_seconds = .d_elapsed(started), stringsAsFactors = FALSE
  )

  started <- proc.time()[["elapsed"]]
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
  frozen_cognitive_cutoffs <- frozen_cutoff_result$cutoffs
  cognitive_outcome_panel <- build_cognitive_outcome_panel(
    cognition_panel = cognition_panel,
    age_panel = assessment_age_panel,
    covariate_panel = covariate_panel,
    cutoffs = frozen_cognitive_cutoffs
  )
  runtime[["cognitive_outcomes"]] <- data.frame(
    phase = "freeze and apply 2015 impairment norms",
    elapsed_seconds = .d_elapsed(started), stringsAsFactors = FALSE
  )

  started <- proc.time()[["elapsed"]]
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
    covariate_columns = .mi_default_covariates
  )
  runtime[["cohorts_and_inputs"]] <- data.frame(
    phase = "construct frozen cohorts and three model inputs",
    elapsed_seconds = .d_elapsed(started), stringsAsFactors = FALSE
  )

  membership <- final_cohort_result$in_memory_membership
  count_flags <- c(
    "cohort_a_ipcw_source_eligible", "cohort_a_eligible",
    "b_landmark_eligible", "b_continuous_ipcw_source_eligible",
    "b_continuous_eligible", "b_event_eligible"
  )
  eligible_counts <- do.call(rbind, lapply(
    c("CHG-WC", "CHG-CVAI"),
    function(marker) {
      member <- membership[membership$marker == marker, , drop = FALSE]
      data.frame(
        marker = marker,
        population = count_flags,
        source_denominator_n = nrow(member),
        eligible_n = vapply(
          count_flags,
          function(flag) sum(member[[flag]] %in% TRUE),
          integer(1L)
        ),
        stringsAsFactors = FALSE
      )
    }
  ))
  rownames(eligible_counts) <- NULL

  distribution_rows <- list()
  cutpoint_rows <- list()
  distribution_index <- 0L
  for (marker in c("CHG-WC", "CHG-CVAI")) {
    specification <- .mi_marker_specs[[marker]]
    member <- membership[membership$marker == marker, , drop = FALSE]

    a_eligible <- member$cohort_a_ipcw_source_eligible %in% TRUE
    a_ids <- as.character(member$ID[a_eligible])
    a_index <- match(a_ids, as.character(baseline_marker_panel$ID))
    a_value <- baseline_marker_panel[[specification[["early"]]]][a_index]
    distribution_index <- distribution_index + 1L
    distribution_rows[[distribution_index]] <- .d_distribution_row(
      "Cohort A selection source", marker, specification[["early"]],
      "cohort_a_ipcw_source_eligible", a_value, length(a_ids)
    )
    cutpoint_rows[[distribution_index]] <- .d_cutpoint_row(
      distribution_rows[[distribution_index]]
    )

    b_eligible <- member$b_landmark_eligible %in% TRUE
    b_ids <- as.character(member$ID[b_eligible])
    b_index <- match(b_ids, as.character(exposure_panel$ID))
    for (role in c("early", "late", "twa", "cumulative", "annual")) {
      metric <- specification[[role]]
      distribution_index <- distribution_index + 1L
      distribution_rows[[distribution_index]] <- .d_distribution_row(
        "Cohort B landmark", marker, metric, "b_landmark_eligible",
        exposure_panel[[metric]][b_index], length(b_ids)
      )
      cutpoint_rows[[distribution_index]] <- .d_cutpoint_row(
        distribution_rows[[distribution_index]]
      )
    }
  }
  exposure_distributions <- do.call(rbind, distribution_rows)
  frozen_exposure_cutpoints <- do.call(rbind, cutpoint_rows)
  rownames(exposure_distributions) <- rownames(frozen_exposure_cutpoints) <- NULL

  cognition_rows <- list()
  cognition_index <- 0L
  for (input in list(
    model_input_result$cohort_a_long,
    model_input_result$b_continuous_long
  )) {
    groups <- split(
      seq_len(nrow(input)),
      paste(input$cohort, input$marker, input$wave, sep = "\r")
    )
    for (rows in groups) {
      cognition_index <- cognition_index + 1L
      cognition_rows[[cognition_index]] <- .d_cognition_summary(
        input[rows[1L], "cohort"], input[rows[1L], "marker"],
        input[rows[1L], "wave"],
        input$protocol_harmonized_cognition[rows],
        input$research_defined_cognitive_impairment[rows]
      )
    }
  }
  event_baseline <- model_input_result$b_event_person_period[
    model_input_result$b_event_person_period$period_index == 1L, , drop = FALSE
  ]
  for (marker in c("CHG-WC", "CHG-CVAI")) {
    rows <- event_baseline$marker == marker
    cognition_index <- cognition_index + 1L
    cognition_rows[[cognition_index]] <- .d_cognition_summary(
      event_baseline[rows, "cohort"][1L], marker, 2015L,
      event_baseline$landmark_protocol_harmonized_cognition[rows],
      event_baseline$baseline_research_defined_cognitive_impairment[rows]
    )
  }
  cognition_summaries <- do.call(rbind, cognition_rows)
  rownames(cognition_summaries) <- NULL

  b_primary_cutpoint <- frozen_exposure_cutpoints[
    frozen_exposure_cutpoints$marker == "CHG-WC" &
      frozen_exposure_cutpoints$metric == "chg_wc_twa" &
      frozen_exposure_cutpoints$frozen_on_membership_flag ==
        "b_landmark_eligible",
    , drop = FALSE
  ]
  if (nrow(b_primary_cutpoint) != 1L ||
      !b_primary_cutpoint$quartile_boundaries_strict ||
      !is.finite(b_primary_cutpoint$sd_scale) ||
      b_primary_cutpoint$sd_scale <= 0) {
    stop("Primary B CHG-WC frozen cutpoints are not usable.", call. = FALSE)
  }
  b_wc_table1_source <- model_input_result$b_continuous_long[
    model_input_result$b_continuous_long$marker == "CHG-WC" &
      model_input_result$b_continuous_long$wave == 2015L,
    , drop = FALSE
  ]
  if (anyDuplicated(b_wc_table1_source$ID)) {
    stop("Primary B-continuous Table 1 source has duplicated IDs.",
         call. = FALSE)
  }
  b_quartile <- cut(
    b_wc_table1_source$marker_twa,
    breaks = c(
      -Inf, b_primary_cutpoint$quartile_q25,
      b_primary_cutpoint$quartile_q50,
      b_primary_cutpoint$quartile_q75, Inf
    ),
    labels = c("Q1", "Q2", "Q3", "Q4"),
    right = TRUE, include.lowest = TRUE
  )
  if (anyNA(b_quartile) || any(table(b_quartile) == 0L)) {
    stop("A frozen primary exposure quartile is empty in B-continuous.",
         call. = FALSE)
  }
  table1 <- .d_table1(
    b_wc_table1_source, b_quartile, .mi_default_covariates
  )

  covariate_missingness <- .d_covariate_missingness(
    membership, covariate_panel, .mi_default_covariates
  )

  correlation_rows <- list()
  correlation_index <- 0L
  for (marker in c("CHG-WC", "CHG-CVAI")) {
    member <- membership[membership$marker == marker, , drop = FALSE]
    a_ids <- as.character(member$ID[
      member$cohort_a_ipcw_source_eligible %in% TRUE
    ])
    a_index <- match(a_ids, as.character(baseline_marker_panel$ID))
    a_variables <- if (marker == "CHG-WC") {
      c("chg_2011", "wc_2011", "chg_wc_2011")
    } else {
      c("chg_2011", "cvai_2011", "chg_cvai_2011")
    }
    correlation_index <- correlation_index + 1L
    correlation_rows[[correlation_index]] <- .d_correlation_rows(
      baseline_marker_panel[a_index, , drop = FALSE], a_variables,
      "Cohort A selection source", marker,
      "cohort_a_ipcw_source_eligible"
    )

    b_ids <- as.character(member$ID[member$b_landmark_eligible %in% TRUE])
    b_index <- match(b_ids, as.character(exposure_panel$ID))
    b_variables <- if (marker == "CHG-WC") {
      c("chg_twa", "wc_twa", "chg_wc_twa")
    } else {
      c("chg_twa", "cvai_twa", "chg_cvai_twa")
    }
    correlation_index <- correlation_index + 1L
    correlation_rows[[correlation_index]] <- .d_correlation_rows(
      exposure_panel[b_index, , drop = FALSE], b_variables,
      "Cohort B landmark", marker, "b_landmark_eligible"
    )
  }
  wc_member <- membership[membership$marker == "CHG-WC", , drop = FALSE]
  cvai_member <- membership[
    membership$marker == "CHG-CVAI", , drop = FALSE
  ]
  cvai_match <- match(wc_member$ID, cvai_member$ID)
  a_common <- wc_member$cohort_a_ipcw_source_eligible %in% TRUE &
    cvai_member$cohort_a_ipcw_source_eligible[cvai_match] %in% TRUE
  a_common_index <- match(
    wc_member$ID[a_common], baseline_marker_panel$ID
  )
  correlation_index <- correlation_index + 1L
  correlation_rows[[correlation_index]] <- .d_correlation_rows(
    baseline_marker_panel[a_common_index, , drop = FALSE],
    c("chg_wc_2011", "chg_cvai_2011"),
    "Cohort A common marker source", "Both markers",
    "both cohort_a_ipcw_source_eligible"
  )
  b_common <- wc_member$b_landmark_eligible %in% TRUE &
    cvai_member$b_landmark_eligible[cvai_match] %in% TRUE
  b_common_index <- match(wc_member$ID[b_common], exposure_panel$ID)
  correlation_index <- correlation_index + 1L
  correlation_rows[[correlation_index]] <- .d_correlation_rows(
    exposure_panel[b_common_index, , drop = FALSE],
    c("chg_wc_twa", "chg_cvai_twa"),
    "Cohort B common landmark", "Both markers",
    "both b_landmark_eligible"
  )
  marker_component_correlations <- do.call(rbind, correlation_rows)
  rownames(marker_component_correlations) <- NULL

  selection_rows <- list()
  selection_index <- 0L
  cognition_2015 <- cognition_panel[cognition_panel$wave == 2015L,
                                    , drop = FALSE]
  for (marker in c("CHG-WC", "CHG-CVAI")) {
    member <- membership[membership$marker == marker, , drop = FALSE]
    landmark <- member$b_landmark_eligible %in% TRUE
    ids <- as.character(member$ID[landmark])
    exposure_index <- match(ids, exposure_panel$ID)
    cognition_match <- match(ids, cognition_2015$ID)
    covariate_index <- match(ids, covariate_panel$ID)
    specification <- .mi_marker_specs[[marker]]
    selection_data <- data.frame(
      selected_into_b_continuous =
        member$b_continuous_eligible[landmark] %in% TRUE,
      marker_twa = exposure_panel[[specification[["twa"]]]][exposure_index],
      cognition_2015 =
        cognition_2015$protocol_harmonized_cognition[cognition_match],
      stringsAsFactors = FALSE
    )
    for (variable in .mi_default_covariates) {
      selection_data[[variable]] <- covariate_panel[[variable]][covariate_index]
    }
    selection_index <- selection_index + 1L
    selection_rows[[selection_index]] <- .d_selection_comparison(
      selection_data, marker,
      c("marker_twa", "cognition_2015", .mi_default_covariates)
    )
  }
  b_selection_comparison <- do.call(rbind, selection_rows)
  rownames(b_selection_comparison) <- NULL

  runtime[["descriptive_summaries"]] <- data.frame(
    phase = "derive aggregate descriptive tables",
    elapsed_seconds = .d_elapsed(started), stringsAsFactors = FALSE
  )
  runtime_table <- do.call(rbind, runtime)
  rownames(runtime_table) <- NULL
  runtime_table <- rbind(
    runtime_table,
    data.frame(
      phase = "total archive rebuild and aggregation",
      elapsed_seconds = .d_elapsed(overall_started),
      stringsAsFactors = FALSE
    )
  )

  flow <- final_cohort_result$flow
  flow_lookup <- function(marker, cohort, stage) {
    rows <- flow$marker == marker & flow$cohort == cohort &
      flow$stage_code == stage
    if (sum(rows) != 1L) return(NA_integer_)
    flow$remaining_n[rows]
  }
  count_lookup <- function(marker, population) {
    rows <- eligible_counts$marker == marker &
      eligible_counts$population == population
    if (sum(rows) != 1L) return(NA_integer_)
    eligible_counts$eligible_n[rows]
  }
  selection_reconciles <- all(vapply(
    c("CHG-WC", "CHG-CVAI"),
    function(marker) {
      rows <- b_selection_comparison$marker == marker
      selected <- unique(b_selection_comparison$selected_total_n[rows])
      nonselected <- unique(b_selection_comparison$nonselected_total_n[rows])
      landmark <- unique(b_selection_comparison$landmark_n[rows])
      length(selected) == 1L && length(nonselected) == 1L &&
        length(landmark) == 1L && selected + nonselected == landmark &&
        selected == count_lookup(marker, "b_continuous_eligible") &&
        landmark == count_lookup(marker, "b_landmark_eligible")
    },
    logical(1L)
  ))
  checks <- c(
    all_synthetic_tests_passed = all(synthetic_tests$status == "passed"),
    final_cohort_assertions_passed =
      all(final_cohort_result$integration_assertions$passed),
    model_input_invariants_passed = all(model_input_result$invariants$passed),
    cohort_a_counts_reconcile = all(vapply(
      c("CHG-WC", "CHG-CVAI"),
      function(marker) {
        count_lookup(marker, "cohort_a_eligible") ==
          flow_lookup(marker, "Cohort A", "A6")
      }, logical(1L)
    )),
    b_landmark_counts_reconcile = all(vapply(
      c("CHG-WC", "CHG-CVAI"),
      function(marker) {
        count_lookup(marker, "b_landmark_eligible") ==
          flow_lookup(marker, "Cohort B-continuous", "B4")
      }, logical(1L)
    )),
    b_continuous_counts_reconcile = all(vapply(
      c("CHG-WC", "CHG-CVAI"),
      function(marker) {
        count_lookup(marker, "b_continuous_eligible") ==
          flow_lookup(marker, "Cohort B-continuous", "B-C1")
      }, logical(1L)
    )),
    b_event_counts_reconcile = all(vapply(
      c("CHG-WC", "CHG-CVAI"),
      function(marker) {
        count_lookup(marker, "b_event_eligible") ==
          flow_lookup(marker, "Cohort B-event", "B-E2")
      }, logical(1L)
    )),
    exposure_cutpoints_frozen_before_future_selection = all(
      frozen_exposure_cutpoints$frozen_before_future_cognition_selection
    ),
    primary_b_table1_uses_landmark_frozen_quartiles = all(
      table1$quartiles_frozen_on == "b_landmark_eligible"
    ),
    primary_b_table1_population_reconciles =
      unique(table1$stratum_population_n[table1$stratum == "Overall"])[1L] ==
        count_lookup("CHG-WC", "b_continuous_eligible"),
    b_selection_comparison_reconciles = selection_reconciles,
    no_models_or_imputation_performed = TRUE
  )
  descriptive_assertions <- data.frame(
    assertion = names(checks), passed = unname(checks),
    stringsAsFactors = FALSE
  )
  if (any(!descriptive_assertions$passed)) {
    stop("A descriptive-analysis reconciliation assertion failed.",
         call. = FALSE)
  }

  outputs <- list(
    synthetic_tests = synthetic_tests,
    eligible_counts = eligible_counts,
    cohort_flow = flow,
    exposure_distributions = exposure_distributions,
    frozen_exposure_cutpoints = frozen_exposure_cutpoints,
    cognition_summaries = cognition_summaries,
    table1_b_continuous_chg_wc = table1,
    covariate_missingness = covariate_missingness,
    marker_component_correlations = marker_component_correlations,
    b_selection_comparison = b_selection_comparison,
    descriptive_assertions = descriptive_assertions,
    runtime = runtime_table
  )
  for (name in names(outputs)) .d_assert_aggregate(outputs[[name]], name)

  # Explicitly destroy the primary ID-bearing objects before returning to the
  # write phase. Remaining temporary vectors live only in this local function
  # environment and are destroyed when it returns.
  rm(
    exposure_sources, exposure_panel, cognition_panel, tracking_panel,
    covariate_result, covariate_panel, assessment_age_panel,
    frozen_cutoff_result, frozen_cognitive_cutoffs, cognitive_outcome_panel,
    final_cohort_result, baseline_marker_panel, model_input_result,
    membership, b_wc_table1_source, event_baseline, cognition_2015
  )
  invisible(gc())
  outputs
}

# All participant-level objects are scoped inside this call and are gone before
# the returned aggregate tables are written.
outputs <- .d_build_aggregate_outputs()
for (name in names(outputs)) .d_assert_aggregate(outputs[[name]], name)

output_files <- stats::setNames(
  file.path(output_dir, paste0("02_", names(outputs), ".csv")),
  names(outputs)
)
for (name in names(outputs)) {
  utils::write.csv(
    outputs[[name]], output_files[[name]], row.names = FALSE, na = ""
  )
}

.d_markdown_table <- function(data, max_rows = 40L) {
  data <- utils::head(data, max_rows)
  format_value <- function(x) {
    if (is.numeric(x)) {
      ifelse(is.na(x), "", format(round(x, 4), trim = TRUE, scientific = FALSE))
    } else {
      value <- ifelse(is.na(x), "", as.character(x))
      gsub("|", "\\|", value, fixed = TRUE)
    }
  }
  formatted <- as.data.frame(lapply(data, format_value), stringsAsFactors = FALSE)
  header <- paste0("| ", paste(names(formatted), collapse = " | "), " |")
  separator <- paste0(
    "| ", paste(rep("---", ncol(formatted)), collapse = " | "), " |"
  )
  rows <- if (nrow(formatted)) {
    apply(formatted, 1L, function(row) {
      paste0("| ", paste(row, collapse = " | "), " |")
    })
  } else {
    character()
  }
  c(header, separator, rows)
}

primary_cutpoints <- outputs$frozen_exposure_cutpoints[
  (outputs$frozen_exposure_cutpoints$cohort_scope ==
     "Cohort A selection source" &
     outputs$frozen_exposure_cutpoints$metric %in%
       c("chg_wc_2011", "chg_cvai_2011")) |
    (outputs$frozen_exposure_cutpoints$cohort_scope ==
       "Cohort B landmark" &
       outputs$frozen_exposure_cutpoints$metric %in%
         c("chg_wc_twa", "chg_cvai_twa")),
  , drop = FALSE
]
cvai_primary_distributions <- outputs$exposure_distributions[
  outputs$exposure_distributions$marker == "CHG-CVAI" &
    outputs$exposure_distributions$metric %in%
      c("chg_cvai_2011", "chg_cvai_twa"),
  , drop = FALSE
]
cvai_tail_flag <- any(
  pmax(
    abs(cvai_primary_distributions$min),
    abs(cvai_primary_distributions$max)
  ) > 100 * pmax(
    abs(cvai_primary_distributions$q25),
    abs(cvai_primary_distributions$q75),
    1
  )
)
cvai_caveat <- if (cvai_tail_flag) {
  c(
    "",
    "## Secondary-marker release caveat",
    "",
    paste(
      "CHG-CVAI has extreme raw tails relative to its interquartile range;",
      "the frozen raw SD is therefore dominated by a small number of extreme",
      "values. Quartile boundaries are reported, but per-raw-SD association",
      "models must not be released until the upstream anthropometry and",
      "outlier provenance are audited and a prespecified robust sensitivity",
      "is frozen. No outlier was silently deleted in this descriptive step."
    )
  )
} else {
  character()
}
report_lines <- c(
  "# CHARLS Aggregate Descriptive Analysis Report",
  "",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  "",
  "## Analysis boundary",
  "",
  paste(
    "All panels, frozen cohorts, and model inputs were independently rebuilt",
    "from the configured CHARLS archives. No association model, imputation,",
    "participant row, or identifier was written."
  ),
  "",
  paste(
    "Cohort A exposure constants were frozen in the A IPCW source population",
    "before requiring future cognition. Cohort B exposure constants and",
    "quartiles were frozen in the B landmark population before the",
    "B-continuous future-score selection."
  ),
  "",
  "## Formal checks",
  "",
  paste0(
    "Synthetic tests passed: ",
    sum(outputs$synthetic_tests$status == "passed"), "/",
    nrow(outputs$synthetic_tests), ". Descriptive assertions passed: ",
    sum(outputs$descriptive_assertions$passed), "/",
    nrow(outputs$descriptive_assertions), "."
  ),
  "",
  "## Marker-specific eligible counts",
  "",
  .d_markdown_table(outputs$eligible_counts),
  "",
  "## Frozen primary exposure constants",
  "",
  .d_markdown_table(primary_cutpoints),
  cvai_caveat,
  "",
  "## Cognition summaries",
  "",
  .d_markdown_table(outputs$cognition_summaries),
  "",
  "## Primary Table 1",
  "",
  paste(
    "The primary Table 1 describes B-continuous CHG-WC participants overall",
    "and by CHG-WC TWA quartiles frozen in the broader B landmark population.",
    "The complete long-format table is in",
    "`02_table1_b_continuous_chg_wc.csv`."
  ),
  "",
  "## Selection comparison",
  "",
  paste(
    "`02_b_selection_comparison.csv` compares B-landmark participants retained",
    "in B-continuous with those lacking a later valid cognitive score, including",
    "standardized descriptive differences."
  ),
  "",
  "## Aggregate output files",
  "",
  paste0("- `", basename(output_files), "`")
)
report_path <- file.path(output_dir, "02_descriptive_analysis_report.md")
writeLines(report_lines, report_path, useBytes = TRUE)

message(
  "Aggregate descriptive analysis complete. Report: ", report_path,
  ". No participant rows or identifiers were written."
)
