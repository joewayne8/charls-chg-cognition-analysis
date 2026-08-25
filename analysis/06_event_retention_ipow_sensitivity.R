# Pilot-only B-event retention inverse-probability-of-observation weighting.
#
# This driver is intentionally independent of 05_event_models.R. It rebuilds
# the locked in-memory CHARLS panels, performs covariate-only MI with m=2 and
# maxit=5, and fits the full-risk-set N/I/D retention-IPOW sensitivity for both
# CHG-WC and CHG-CVAI. Only aggregate 06_pilot_* artifacts are persisted.
# There is deliberately no formal m=30 execution branch in this file.

options(stringsAsFactors = FALSE)

.p6_script_path <- function() {
  arguments <- commandArgs(trailingOnly = FALSE)
  file_argument <- grep("^--file=", arguments, value = TRUE)
  if (length(file_argument)) {
    return(normalizePath(
      sub("^--file=", "", file_argument[[1L]]),
      winslash = "/", mustWork = TRUE
    ))
  }
  normalizePath(
    file.path(getwd(), "analysis", "06_event_retention_ipow_sensitivity.R"),
    winslash = "/", mustWork = TRUE
  )
}

.p6_resolve_project_root <- function(script_path, configured_root = "") {
  if (length(script_path) != 1L || is.na(script_path) ||
      !nzchar(script_path)) {
    stop("The pilot driver script path is invalid.", call. = FALSE)
  }
  normalized_script <- tryCatch(
    normalizePath(script_path, winslash = "/", mustWork = TRUE),
    error = function(...) {
      stop("The pilot driver script path cannot be normalized.",
           call. = FALSE)
    }
  )
  script_root <- normalizePath(
    file.path(dirname(normalized_script), ".."),
    winslash = "/", mustWork = TRUE
  )
  if (length(configured_root) != 1L || is.na(configured_root)) {
    stop("`CHARLS_PROJECT_ROOT` must be one non-missing path.",
         call. = FALSE)
  }
  if (nzchar(configured_root)) {
    configured_normalized <- tryCatch(
      normalizePath(configured_root, winslash = "/", mustWork = TRUE),
      error = function(...) {
        stop("`CHARLS_PROJECT_ROOT` cannot be normalized.", call. = FALSE)
      }
    )
    if (!identical(configured_normalized, script_root)) {
      stop(
        "`CHARLS_PROJECT_ROOT` does not exactly match the script-derived root.",
        call. = FALSE
      )
    }
  }
  script_root
}

.p6_assert_project_layout <- function(
    script_root, configured_root, analysis_path, output_path) {
  normalize_declared <- function(path) {
    normalizePath(path, winslash = "/", mustWork = FALSE)
  }
  expected <- c(
    project_root = normalize_declared(script_root),
    analysis_dir = normalize_declared(file.path(script_root, "analysis")),
    output_dir = normalize_declared(
      file.path(script_root, "analysis", "output")
    )
  )
  observed <- c(
    project_root = normalize_declared(configured_root),
    analysis_dir = normalize_declared(analysis_path),
    output_dir = normalize_declared(output_path)
  )
  if (!identical(observed, expected)) {
    stop(
      "Configured project, analysis, and output paths do not share the locked root.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

script_path <- .p6_script_path()
script_project_root <- .p6_resolve_project_root(
  script_path, Sys.getenv("CHARLS_PROJECT_ROOT", unset = "")
)
Sys.setenv(CHARLS_PROJECT_ROOT = script_project_root)

source(file.path(script_project_root, "analysis", "config.R"))
.p6_assert_project_layout(
  script_project_root, project_root, analysis_dir, output_dir
)
for (module in c(
  "archive_io.R", "wave_maps.R", "exposure_scores.R",
  "cognition_scores.R", "cognitive_outcomes.R",
  "build_cognitive_outcomes.R", "followup_states.R",
  "covariate_harmonization.R", "build_exposure_panel.R",
  "build_cognition_panel.R", "build_followup_tracking.R",
  "build_covariate_panel.R", "cohort_helpers.R",
  "final_cohort_construction.R", "model_input_construction.R",
  "imputation_helpers.R", "primary_model_prep.R"
)) {
  source(file.path(analysis_dir, "R", module))
}

# build_exposure_panel.R and event_model_prep.R share the private .ep_ prefix.
# Keep event preparation in a chained environment so neither namespace mutates
# the other. The retention module has its own .erw_ namespace and is similarly
# enclosed so only its documented public API is exported here.
.p6_event_prep_env <- new.env(parent = globalenv())
sys.source(
  file.path(analysis_dir, "R", "event_model_prep.R"),
  envir = .p6_event_prep_env
)
.p6_retention_env <- new.env(parent = .p6_event_prep_env)
sys.source(
  file.path(analysis_dir, "R", "event_retention_ipow.R"),
  envir = .p6_retention_env
)
for (api in c(
  "prepare_b_event_imputation_frame",
  "attach_event_covariate_imputations",
  "run_event_model_prep_self_tests"
)) {
  assign(api, get(api, envir = .p6_event_prep_env, inherits = FALSE),
         envir = globalenv())
}
for (api in c(
  "prepare_event_retention_ipow",
  "estimate_event_retention_ipow",
  "fit_event_retention_ipow_multinomial",
  "pool_event_retention_ipow_beta_I",
  "run_event_retention_ipow_self_tests"
)) {
  assign(api, get(api, envir = .p6_retention_env, inherits = FALSE),
         envir = globalenv())
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
started_all <- proc.time()[["elapsed"]]

.p6_elapsed <- function(start) unname(proc.time()[["elapsed"]] - start)

.p6_binary_flag <- function(name, default = "0") {
  value <- Sys.getenv(name, unset = default)
  if (!value %in% c("0", "1")) {
    stop("`", name, "` must be exactly 0 or 1.", call. = FALSE)
  }
  identical(value, "1")
}

# Hard release lock: the driver cannot run a formal analysis even if requested.
if (.p6_binary_flag("CHARLS_EVENT_RETENTION_FORMAL", default = "0")) {
  stop(
    "Formal event-retention IPOW is hard-disabled in the pilot driver.",
    call. = FALSE
  )
}
if (!.p6_binary_flag("CHARLS_EVENT_RETENTION_PILOT_ONLY", default = "1")) {
  stop(
    "This driver requires pilot-only mode; formal execution is unavailable.",
    call. = FALSE
  )
}

.p6_formal_artifacts <- function() {
  files <- list.files(output_dir, all.files = FALSE, full.names = FALSE)
  files[grepl("^06_(?!pilot_)", files, perl = TRUE)]
}

formal_artifacts_before <- .p6_formal_artifacts()
if (length(formal_artifacts_before)) {
  stop(
    "Pre-existing non-pilot 06 output artifacts violate the formal lock.",
    call. = FALSE
  )
}

.p6_numeric <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  suppressWarnings(as.numeric(x))
}

.p6_logical <- function(x, label, allow_missing = TRUE) {
  if (is.logical(x)) {
    output <- x
  } else if (is.numeric(x) || is.integer(x)) {
    if (any(!is.na(x) & !x %in% c(0, 1))) {
      stop("`", label, "` is not binary.", call. = FALSE)
    }
    output <- as.logical(x)
  } else {
    text <- toupper(trimws(as.character(x)))
    output <- ifelse(
      is.na(x) | !nzchar(text), NA,
      ifelse(text %in% c("TRUE", "T", "YES", "Y", "1"), TRUE,
             ifelse(text %in% c("FALSE", "F", "NO", "N", "0"),
                    FALSE, NA))
    )
    invalid <- !is.na(x) & nzchar(text) & is.na(output)
    if (any(invalid)) {
      stop("`", label, "` contains an unsupported binary code.",
           call. = FALSE)
    }
  }
  if (!allow_missing && anyNA(output)) {
    stop("`", label, "` cannot contain missing values.", call. = FALSE)
  }
  as.logical(output)
}

.p6_require_columns <- function(data, columns, label) {
  if (!is.data.frame(data)) {
    stop("`", label, "` must be a data.frame.", call. = FALSE)
  }
  missing <- setdiff(columns, names(data))
  if (length(missing)) {
    stop(
      "`", label, "` lacks required fields: ",
      paste(missing, collapse = ", "), ".", call. = FALSE
    )
  }
  invisible(TRUE)
}

.p6_key <- function(id, period = NULL) {
  id <- as.character(id)
  if (is.null(period)) return(paste0(nchar(id), ":", id))
  paste0(nchar(id), ":", id, ":", as.integer(period))
}

.p6_assert_unique <- function(data, columns, label) {
  .p6_require_columns(data, columns, label)
  parts <- lapply(data[columns], as.character)
  invalid <- any(vapply(parts, function(x) {
    anyNA(x) || any(!nzchar(x))
  }, logical(1L)))
  key <- do.call(paste, c(parts, sep = "\r"))
  if (invalid || anyDuplicated(key)) {
    stop("`", label, "` has invalid or duplicated keys.", call. = FALSE)
  }
  invisible(TRUE)
}

.p6_wave_source <- function(panel, wave, columns, label) {
  .p6_require_columns(panel, unique(c("ID", "wave", columns)), label)
  source <- panel[.p6_numeric(panel$wave) == wave, , drop = FALSE]
  .p6_assert_unique(source, c("ID", "wave"), paste0(label, " wave ", wave))
  source
}

.p6_lookup <- function(source, ids, column) {
  source[[column]][match(as.character(ids), as.character(source$ID))]
}

.p6_add_metadata <- function(data, marker = NULL, imputation = NULL) {
  if (!is.data.frame(data)) stop("Aggregate output must be a data.frame.",
                                 call. = FALSE)
  output <- data
  rows_n <- nrow(output)
  if (!is.null(imputation) && !"imputation" %in% names(output)) {
    output$imputation <- rep(as.integer(imputation), rows_n)
  }
  if (!is.null(marker) && !"marker" %in% names(output)) {
    output$marker <- rep(marker, rows_n)
  }
  if (!"phase" %in% names(output)) {
    output$phase <- rep("pilot", rows_n)
  }
  front <- intersect(c("phase", "marker", "imputation"), names(output))
  output <- output[, c(front, setdiff(names(output), front)), drop = FALSE]
  rownames(output) <- NULL
  output
}

.p6_bind <- function(results, name) {
  values <- lapply(results, `[[`, name)
  values <- values[vapply(values, function(x) {
    is.data.frame(x) && ncol(x) > 0L
  }, logical(1L))]
  if (!length(values)) return(data.frame())
  output <- do.call(rbind, values)
  rownames(output) <- NULL
  output
}

.p6_run_test <- function(name, fun, coverage) {
  started <- proc.time()[["elapsed"]]
  message_text <- ""
  passed <- tryCatch({
    printed <- capture.output(suppressWarnings(fun()))
    if (length(printed)) {
      stop("Synthetic test emitted unexpected console output.", call. = FALSE)
    }
    TRUE
  }, error = function(error) {
    message_text <<- conditionMessage(error)
    FALSE
  })
  data.frame(
    test = name,
    coverage = coverage,
    status = if (passed) "passed" else "failed",
    elapsed_seconds = .p6_elapsed(started),
    message = message_text,
    stringsAsFactors = FALSE
  )
}

.p6_gate <- function(gate, passed, observed, expected) {
  data.frame(
    phase = "pilot", gate = gate,
    status = if (isTRUE(passed)) "passed" else "failed",
    observed = as.character(observed), expected = as.character(expected),
    stringsAsFactors = FALSE
  )
}

# Match the strict split-state MI design used by the event pipeline. The raw
# event trajectory remains in the protected frame but is not a strict-MI
# predictor; C and M are collapsed only in the two marginal MI auxiliaries.
.p6_event_mi_design <- function(preparation, marker) {
  trajectory_name <- "event_state_history_trajectory"
  first_name <- "event_state_2018_auxiliary"
  final_name <- "event_state_2020_or_absorbed_auxiliary"
  required <- c(
    trajectory_name, "exposure_z", "landmark_cognition_2015",
    "visit_time_years_2018", "visit_time_years_2020"
  )
  if (!inherits(preparation, "charls_event_imputation_prep") ||
      !all(required %in% names(preparation$participant_data))) {
    stop("The event MI preparation lacks its locked trajectory fields.",
         call. = FALSE)
  }
  trajectory <- as.character(preparation$participant_data[[trajectory_name]])
  first <- sub("^2018_([NIDCMU]).*$", "\\1", trajectory)
  final <- ifelse(
    grepl("__absorbed$", trajectory), first,
    sub("^.*__2020_([NIDCMU])$", "\\1", trajectory)
  )
  raw_levels <- c("N", "I", "D", "C", "M", "U")
  if (anyNA(trajectory) || any(!first %in% raw_levels) ||
      any(!final %in% raw_levels)) {
    stop("The locked event trajectory cannot be split.", call. = FALSE)
  }
  mi_levels <- c("N", "I", "D", "Mstar", "U")
  collapse_state <- function(x) ifelse(x %in% c("C", "M"), "Mstar", x)
  participant_data <- preparation$participant_data
  participant_data[[first_name]] <- factor(
    collapse_state(first), levels = mi_levels
  )
  participant_data[[final_name]] <- factor(
    collapse_state(final), levels = mi_levels
  )
  predictor_columns <- c(
    "exposure_z", "landmark_cognition_2015", first_name, final_name,
    "visit_time_years_2018", "visit_time_years_2020"
  )
  contract <- data.frame(
    marker = marker,
    design_version = "split_marginal_state_auxiliaries_mstar_v2",
    original_joint_trajectory_used_in_strict_MI = FALSE,
    C_and_M_collapsed_for_MI_only = TRUE,
    raw_C_M_U_preserved_in_event_spine = TRUE,
    covariate_or_exposure_values_used_to_choose_split = FALSE,
    future_information_added_beyond_locked_event_state = FALSE,
    participant_rows_persisted = FALSE,
    stringsAsFactors = FALSE
  )
  list(
    participant_data = participant_data,
    predictor_columns = predictor_columns,
    trajectory_name = trajectory_name,
    contract = contract
  )
}

# Construct the seven exact, strictly prior history columns consumed by the
# period-2 observation model. Only wave-2015 and wave-2018 panel fields are
# accessed; no 2020 score, process, tracking, or outcome field is consulted.
.p6_build_prior_history <- function(
    b_event_person_period, cognition_panel, tracking_panel, marker) {
  selected <- b_event_person_period[
    !is.na(b_event_person_period$marker) &
      as.character(b_event_person_period$marker) == marker,
    , drop = FALSE
  ]
  .p6_require_columns(
    selected,
    c(
      "ID", "period_index", "wave_state",
      "landmark_protocol_harmonized_cognition"
    ), "marker-specific B-event data"
  )
  .p6_assert_unique(selected, c("ID", "period_index"),
                    "marker-specific B-event spine")
  first <- selected[selected$period_index == 1L, , drop = FALSE]
  second <- selected[selected$period_index == 2L, , drop = FALSE]
  .p6_assert_unique(first, "ID", "period-1 B-event rows")
  .p6_assert_unique(second, "ID", "period-2 B-event rows")
  ids <- as.character(first$ID)
  if (!setequal(as.character(second$ID),
                as.character(first$ID[!as.character(first$wave_state) %in%
                                      c("incident_impairment",
                                        "competing_death")]))) {
    stop("The history spine disagrees with absorbing event chronology.",
         call. = FALSE)
  }

  cognition_columns <- c(
    "protocol_harmonized_cognition", "protocol_score_available",
    "date_valid", "interview_month_index", "cognition_source_any_response",
    "proxy_excluded", "process_issue"
  )
  c2015 <- .p6_wave_source(
    cognition_panel, 2015L, cognition_columns, "cognition_panel"
  )
  c2018 <- .p6_wave_source(
    cognition_panel, 2018L, cognition_columns, "cognition_panel"
  )
  t2018 <- .p6_wave_source(
    tracking_panel, 2018L,
    c("interview_year", "interview_month"), "tracking_panel"
  )
  score_2015 <- .p6_numeric(.p6_lookup(
    c2015, ids, "protocol_harmonized_cognition"
  ))
  month_2015 <- .p6_numeric(.p6_lookup(
    c2015, ids, "interview_month_index"
  ))
  available_2015 <- .p6_logical(
    .p6_lookup(c2015, ids, "protocol_score_available"),
    "2015 protocol_score_available"
  )
  date_2015 <- .p6_logical(
    .p6_lookup(c2015, ids, "date_valid"), "2015 date_valid"
  )
  valid_2015 <- !is.na(available_2015) & available_2015 &
    !is.na(date_2015) & date_2015 & is.finite(score_2015) &
    score_2015 >= 0 & score_2015 <= 21 & is.finite(month_2015)
  landmark_score <- .p6_numeric(
    first$landmark_protocol_harmonized_cognition
  )
  if (any(!valid_2015) || any(!is.finite(landmark_score)) ||
      !isTRUE(all.equal(
        score_2015, landmark_score, tolerance = 0,
        check.attributes = FALSE
      ))) {
    stop("The exact 2015 landmark cognition contract is not reproduced.",
         call. = FALSE)
  }

  score_2018 <- .p6_numeric(.p6_lookup(
    c2018, ids, "protocol_harmonized_cognition"
  ))
  month_2018 <- .p6_numeric(.p6_lookup(
    c2018, ids, "interview_month_index"
  ))
  available_2018 <- .p6_logical(
    .p6_lookup(c2018, ids, "protocol_score_available"),
    "2018 protocol_score_available"
  )
  date_2018 <- .p6_logical(
    .p6_lookup(c2018, ids, "date_valid"), "2018 date_valid"
  )
  valid_2018 <- !is.na(available_2018) & available_2018 &
    !is.na(date_2018) & date_2018 & is.finite(score_2018) &
    score_2018 >= 0 & score_2018 <= 21 & is.finite(month_2018)
  source_2018 <- .p6_logical(
    .p6_lookup(c2018, ids, "cognition_source_any_response"),
    "2018 cognition_source_any_response"
  )
  proxy_2018 <- .p6_logical(
    .p6_lookup(c2018, ids, "proxy_excluded"), "2018 proxy_excluded"
  )
  process_2018 <- .p6_logical(
    .p6_lookup(c2018, ids, "process_issue"), "2018 process_issue"
  )
  tracking_year <- .p6_numeric(.p6_lookup(
    t2018, ids, "interview_year"
  ))
  tracking_month <- .p6_numeric(.p6_lookup(
    t2018, ids, "interview_month"
  ))
  tracking_valid <- is.finite(tracking_year) &
    is.finite(tracking_month) & tracking_month %in% 1:12
  tracking_month_index <- rep(NA_real_, length(ids))
  tracking_month_index[tracking_valid] <-
    tracking_year[tracking_valid] * 12 + tracking_month[tracking_valid] - 1
  best_2018_month <- month_2018
  month_source <- rep("cognition_2018", length(ids))
  use_tracking <- !valid_2018 & is.finite(tracking_month_index)
  best_2018_month[use_tracking] <- tracking_month_index[use_tracking]
  month_source[use_tracking] <- "tracking_2018"
  use_landmark <- !is.finite(best_2018_month)
  best_2018_month[use_landmark] <- month_2015[use_landmark]
  month_source[use_landmark] <- "landmark_fallback_for_unknown_visit"
  prior_years <- (best_2018_month - month_2015) / 12
  if (any(!is.finite(prior_years) | prior_years < 0)) {
    stop("A strictly prior 2018 history month is invalid.", call. = FALSE)
  }
  prior_score <- score_2018
  prior_score[!valid_2018] <- score_2015[!valid_2018]
  prior_missing <- !valid_2018
  expected_process <- ifelse(is.na(source_2018), NA, prior_missing)
  process_match <- (is.na(process_2018) & is.na(expected_process)) |
    (!is.na(process_2018) & !is.na(expected_process) &
       process_2018 == expected_process)
  if (any(!process_match)) {
    stop(
      "The 2018 process composite is not exactly redundant with the locked ",
      "score/source history coding.", call. = FALSE
    )
  }

  sidecar <- data.frame(
    ID = as.character(selected$ID),
    period_index = as.integer(selected$period_index),
    prior_visit_state = "observed_nonimpaired",
    prior_cognition_filled = .p6_numeric(
      selected$landmark_protocol_harmonized_cognition
    ),
    prior_cognition_missing = FALSE,
    prior_visit_month_years = 0,
    prior_source_any_response = TRUE,
    prior_proxy_excluded = FALSE,
    prior_process_issue = FALSE,
    stringsAsFactors = FALSE
  )
  second_rows <- sidecar$period_index == 2L
  second_index <- match(sidecar$ID[second_rows], ids)
  first_state <- setNames(as.character(first$wave_state), as.character(first$ID))
  sidecar$prior_visit_state[second_rows] <-
    unname(first_state[sidecar$ID[second_rows]])
  sidecar$prior_cognition_filled[second_rows] <- prior_score[second_index]
  sidecar$prior_cognition_missing[second_rows] <- prior_missing[second_index]
  sidecar$prior_visit_month_years[second_rows] <- prior_years[second_index]
  sidecar$prior_source_any_response[second_rows] <- source_2018[second_index]
  sidecar$prior_proxy_excluded[second_rows] <- proxy_2018[second_index]
  sidecar$prior_process_issue[second_rows] <- process_2018[second_index]
  .p6_assert_unique(sidecar, c("ID", "period_index"), "history sidecar")

  state_counts <- as.data.frame(table(
    prior_visit_state = factor(
      sidecar$prior_visit_state[second_rows],
      levels = c(
        "observed_nonimpaired", "incident_impairment", "competing_death",
        "alive_score_observed_outcome_unclassifiable",
        "alive_cognition_unobserved", "unknown_or_lost"
      )
    )
  ), stringsAsFactors = FALSE, responseName = "rows_n")
  state_counts$marker <- marker
  state_counts$period_index <- 2L
  state_counts$history_source_wave <- 2018L
  state_counts <- state_counts[, c(
    "marker", "period_index", "history_source_wave",
    "prior_visit_state", "rows_n"
  ), drop = FALSE]
  tri_count <- function(x, prefix) {
    value <- ifelse(is.na(x), "unknown", ifelse(x, "yes", "no"))
    counts <- table(factor(value, levels = c("no", "yes", "unknown")))
    stats::setNames(as.list(as.integer(counts)), paste0(prefix, c(
      "_no_n", "_yes_n", "_unknown_n"
    )))
  }
  qc_values <- c(
    list(
      marker = marker,
      B_event_participants_n = length(ids),
      B_event_person_period_rows_n = nrow(selected),
      period_2_history_rows_n = nrow(second),
      prior_cognition_observed_n = sum(valid_2018[second_index]),
      prior_cognition_missing_n = sum(!valid_2018[second_index]),
      month_from_cognition_n = sum(
        month_source[second_index] == "cognition_2018"
      ),
      month_from_tracking_n = sum(
        month_source[second_index] == "tracking_2018"
      ),
      month_landmark_fallback_n = sum(
        month_source[second_index] == "landmark_fallback_for_unknown_visit"
      ),
      process_redundancy_mismatch_n = sum(!process_match[second_index]),
      latest_history_source_wave = 2018L,
      current_or_future_predictors_used = FALSE
    ),
    tri_count(source_2018[second_index], "prior_source_response"),
    tri_count(proxy_2018[second_index], "prior_proxy_excluded"),
    tri_count(process_2018[second_index], "prior_process_issue")
  )
  qc <- as.data.frame(qc_values, stringsAsFactors = FALSE)
  list(sidecar = sidecar, qc = qc, state_counts = state_counts)
}

.p6_history_contract <- function() {
  data.frame(
    history_field = c(
      "prior_visit_state", "prior_cognition_filled",
      "prior_cognition_missing", "prior_visit_month_years",
      "prior_source_any_response", "prior_proxy_excluded",
      "prior_process_issue"
    ),
    period_2_definition = c(
      "exact modeled 2018 N/C/M/U state",
      "exact valid 2018 score; otherwise exact 2015 landmark score",
      "indicator that valid direct 2018 cognition is unavailable",
      "2018 visit month from cognition then tracking; landmark fallback for U",
      "2018 cognition-module source-response status",
      "2018 cognition proxy-exclusion status",
      "2018 cognition process composite; audited then excluded as redundant"
    ),
    predictor_role = c(
      "collapsed unknown-or-lost component", "included", "included",
      "included", "included", "included",
      "excluded after exact redundancy audit"
    ),
    strictly_prior = TRUE,
    latest_source_wave = 2018L,
    persisted_at_participant_level = FALSE,
    stringsAsFactors = FALSE
  )
}

.p6_factor_contract <- function(contract, marker) {
  variables <- names(contract$covariate_types)
  data.frame(
    marker = marker,
    variable = variables,
    storage_type = unname(contract$covariate_types[variables]),
    frozen_levels = vapply(variables, function(variable) {
      levels <- contract$factor_levels[[variable]]
      if (is.null(levels)) "" else paste(levels, collapse = "|")
    }, character(1L)),
    stringsAsFactors = FALSE
  )
}

.p6_fit_marker <- function(
    marker, exposure_column, seed, membership, exposure_panel,
    cognition_panel, tracking_panel, b_event_person_period) {
  marker_started <- proc.time()[["elapsed"]]
  standardization <- derive_b_landmark_exposure_standardization(
    membership = membership,
    exposure_panel = exposure_panel,
    marker = marker,
    exposure_column = exposure_column
  )
  preparation <- prepare_b_event_imputation_frame(
    b_event_person_period = b_event_person_period,
    standardization = standardization,
    marker = marker
  )
  mi_design <- .p6_event_mi_design(preparation, marker)
  imputed <- suppressWarnings(run_locked_covariate_imputation(
    participant_data = mi_design$participant_data,
    impute_columns = preparation$impute_columns,
    predictor_columns = mi_design$predictor_columns,
    id_column = preparation$id_column,
    id_columns = preparation$id_columns,
    m = 2L,
    maxit = 5L,
    seed = seed,
    logged_events = "report",
    add_protected_missing_indicators =
      preparation$imputation_options$add_protected_missing_indicators,
    standardize_numeric_predictors =
      preparation$imputation_options$standardize_numeric_predictors,
    ridge = 1e-4
  ))
  original_trajectory <- preparation$participant_data[, c(
    preparation$id_column, mi_design$trajectory_name
  ), drop = FALSE]
  for (i in seq_along(imputed$completed)) {
    completed_id <- as.character(
      imputed$completed[[i]][[preparation$id_column]]
    )
    original_id <- as.character(
      original_trajectory[[preparation$id_column]]
    )
    index <- match(completed_id, original_id)
    if (anyNA(index) || anyDuplicated(completed_id) ||
        length(index) != nrow(original_trajectory)) {
      stop("Completed MI rows do not reproduce the event participant key set.",
           call. = FALSE)
    }
    imputed$completed[[i]][[mi_design$trajectory_name]] <-
      original_trajectory[[mi_design$trajectory_name]][index]
  }
  completed <- attach_event_covariate_imputations(
    b_event_person_period, imputed, preparation
  )
  history <- .p6_build_prior_history(
    b_event_person_period, cognition_panel, tracking_panel, marker
  )
  fits <- vector("list", length(completed))
  prepared_objects <- vector("list", length(completed))
  weighted_objects <- vector("list", length(completed))
  for (i in seq_along(completed)) {
    prepared_objects[[i]] <- prepare_event_retention_ipow(
      data = completed[[i]],
      standardization = standardization,
      history_data = history$sidecar,
      marker_value = marker
    )
    weighted_objects[[i]] <- estimate_event_retention_ipow(
      prepared_objects[[i]], truncate = c(0.01, 0.99)
    )
    fits[[i]] <- fit_event_retention_ipow_multinomial(
      weighted_objects[[i]], participant_sensitivity = TRUE
    )
  }
  pooled <- pool_event_retention_ipow_beta_I(
    fits, include_participant_sensitivity = TRUE
  )
  per_imputation_beta <- do.call(rbind, lapply(seq_along(fits), function(i) {
    output <- rbind(
      fits[[i]]$primary_community_cluster_beta_I,
      fits[[i]]$participant_cluster_beta_I_sensitivity
    )
    .p6_add_metadata(output, marker, i)
  }))
  probability <- do.call(rbind, lapply(seq_along(fits), function(i) {
    .p6_add_metadata(fits[[i]]$probability_diagnostics, marker, i)
  }))
  classified_probability <- do.call(rbind, lapply(
    seq_along(weighted_objects), function(i) {
      protected <- weighted_objects[[i]]$protected_analysis_data
      rows <- lapply(1:2, function(visit) {
        selected <- protected$.erw_period == visit &
          protected$.erw_state %in% c("N", "I")
        probability_value <- protected$.erw_denominator_p[selected]
        if (!length(probability_value) ||
            any(!is.finite(probability_value) | probability_value <= 0 |
                  probability_value >= 1)) {
          stop("A classified N/I row has an invalid observation probability.",
               call. = FALSE)
        }
        quantile_value <- stats::quantile(
          probability_value, c(0, 0.01, 0.05, 0.5, 0.95, 0.99, 1),
          names = FALSE, type = 7
        )
        data.frame(
          period_index = visit,
          scheduled_end_wave = ifelse(visit == 1L, 2018L, 2020L),
          classified_N_I_rows_n = length(probability_value),
          probability_min = quantile_value[1L],
          probability_p01 = quantile_value[2L],
          probability_p05 = quantile_value[3L],
          probability_median = quantile_value[4L],
          probability_p95 = quantile_value[5L],
          probability_p99 = quantile_value[6L],
          probability_max = quantile_value[7L],
          probability_below_0_01_n = sum(probability_value < 0.01),
          probability_above_0_99_n = sum(probability_value > 0.99),
          stringsAsFactors = FALSE
        )
      })
      .p6_add_metadata(do.call(rbind, rows), marker, i)
    }
  ))
  wave_weights <- do.call(rbind, lapply(seq_along(fits), function(i) {
    .p6_add_metadata(fits[[i]]$wave_weight_diagnostics, marker, i)
  }))
  weights <- do.call(rbind, lapply(seq_along(fits), function(i) {
    .p6_add_metadata(fits[[i]]$weight_diagnostics, marker, i)
  }))
  fit_diagnostics <- do.call(rbind, lapply(seq_along(fits), function(i) {
    .p6_add_metadata(fits[[i]]$fit_diagnostics, marker, i)
  }))
  model_specification <- do.call(rbind, lapply(seq_along(fits), function(i) {
    .p6_add_metadata(fits[[i]]$model_specification, marker, i)
  }))
  structural_history <- do.call(rbind, lapply(
    seq_along(prepared_objects), function(i) {
      .p6_add_metadata(
        prepared_objects[[i]]$structural_history_diagnostics, marker, i
      )
    }
  ))
  formula_specification <- do.call(rbind, lapply(seq_along(fits), function(i) {
    data.frame(
      phase = "pilot", marker = marker, imputation = i,
      outcome_model = "weighted multinomial N/I/D; N reference",
      formula = fits[[i]]$mi_core_contract$formula,
      target = fits[[i]]$mi_core_contract$target,
      primary_cluster = "communityID",
      primary_cluster_method =
        fits[[i]]$mi_core_contract$primary_cluster_method,
      participant_sensitivity_method =
        fits[[i]]$mi_core_contract$participant_sensitivity_method,
      complete_data_df_rule = "cluster count minus 1",
      stringsAsFactors = FALSE
    )
  }))
  analysis_mapping_hashes <- vapply(
    fits,
    function(x) x$mi_core_contract$participant_community_mapping_sha256,
    character(1L)
  )
  source_mapping_hashes <- vapply(
    prepared_objects,
    function(x) x$input_contract$participant_community_mapping_sha256,
    character(1L)
  )
  mapping_contract <- data.frame(
    phase = "pilot", marker = marker, imputations_m = length(fits),
    full_source_mapping_constant_within_each_mi = TRUE,
    full_source_mapping_stable_across_mi =
      length(unique(source_mapping_hashes)) == 1L,
    full_source_participants_n =
      prepared_objects[[1L]]$input_contract$participants_n,
    full_source_communities_n =
      prepared_objects[[1L]]$input_contract$communities_n,
    full_source_participants_per_community_min_n =
      prepared_objects[[1L]]$input_contract$participants_per_community_min_n,
    full_source_participants_per_community_max_n =
      prepared_objects[[1L]]$input_contract$participants_per_community_max_n,
    fitted_analysis_mapping_constant_within_each_mi = TRUE,
    fitted_analysis_mapping_stable_across_mi =
      length(unique(analysis_mapping_hashes)) == 1L,
    fitted_communities_n = fits[[1L]]$mi_core_contract$fitted_communities_n,
    participants_per_community_min_n =
      fits[[1L]]$mi_core_contract$participants_per_community_min_n,
    participants_per_community_max_n =
      fits[[1L]]$mi_core_contract$participants_per_community_max_n,
    community_labels_persisted = FALSE,
    mapping_hash_persisted = FALSE,
    stringsAsFactors = FALSE
  )
  retention_contract <- data.frame(
    phase = "pilot", marker = marker,
    source_population = "full marker-specific Cohort B-event risk set",
    observation_model_states = "N|I|C|M|U",
    classified_states = "N|I",
    alive_unclassified_states = "C|M",
    vital_status_unresolved_states = "U",
    unclassified_or_vital_status_unresolved_states = "C|M|U",
    death_excluded_from_observation_model = TRUE,
    death_retained_in_multinomial = TRUE,
    death_weight_fixed_at_one = TRUE,
    visit_specific_weight = TRUE,
    prior_visit_ratio_multiplied = FALSE,
    normalize_and_truncate_scope = "within visit among N/I",
    truncation_probabilities = "0.01|0.99",
    numerator_intercept_only = TRUE,
    current_or_future_predictors_used = FALSE,
    primary_inference = "community-cluster HC1",
    participant_cluster_inference = "sensitivity",
    included_in_holm_family = FALSE,
    risk_bootstrap_performed = FALSE,
    formal_execution_available = FALSE,
    stringsAsFactors = FALSE
  )
  source_qc <- cbind(
    preparation$aggregate_qc,
    history$qc[setdiff(names(history$qc), "marker")],
    stringsAsFactors = FALSE
  )
  source_qc <- .p6_add_metadata(source_qc, marker)
  state_mapping <- prepared_objects[[1L]]$state_mapping_qc
  state_mapping <- .p6_add_metadata(state_mapping, marker)
  pooled <- .p6_add_metadata(pooled, marker)
  imputation_diagnostics <- .p6_add_metadata(
    imputed$diagnostics, marker
  )
  imputation_missingness <- .p6_add_metadata(imputed$missingness, marker)
  imputation_chain_summary <- .p6_add_metadata(
    imputed$chain_summary, marker
  )
  imputation_chain_trace <- .p6_add_metadata(imputed$chain_trace, marker)
  imputation_logged_events <- .p6_add_metadata(
    imputed$logged_event_summary, marker
  )
  factor_contract <- .p6_add_metadata(
    .p6_factor_contract(preparation$factor_level_contract, marker), marker
  )
  runtime <- data.frame(
    phase = "pilot", marker = marker, imputations_m = 2L,
    iterations_n = 5L, elapsed_seconds = .p6_elapsed(marker_started),
    formal_started = FALSE, stringsAsFactors = FALSE
  )
  history$sidecar <- NULL
  rm(completed, prepared_objects, weighted_objects, original_trajectory)
  invisible(gc())
  list(
    source_qc = source_qc,
    history_state_counts = .p6_add_metadata(history$state_counts, marker),
    state_mapping = state_mapping,
    observation_probabilities = probability,
    classified_observation_probabilities = classified_probability,
    wave_weight_diagnostics = wave_weights,
    weight_diagnostics = weights,
    per_imputation_beta = per_imputation_beta,
    pooled_beta = pooled,
    fit_diagnostics = fit_diagnostics,
    model_specification = model_specification,
    formula_specification = formula_specification,
    structural_history_diagnostics = structural_history,
    mapping_contract = mapping_contract,
    retention_contract = retention_contract,
    mi_design_contract = .p6_add_metadata(mi_design$contract, marker),
    factor_level_contract = factor_contract,
    imputation_diagnostics = imputation_diagnostics,
    imputation_missingness = imputation_missingness,
    imputation_chain_summary = imputation_chain_summary,
    imputation_chain_trace = imputation_chain_trace,
    imputation_logged_events = imputation_logged_events,
    runtime = runtime,
    internal = list(
      mapping_stable =
        mapping_contract$full_source_mapping_stable_across_mi &&
        mapping_contract$fitted_analysis_mapping_stable_across_mi,
      logged_events_n = imputed$diagnostics$logged_events_n,
      completed_without_missing_targets =
        imputed$diagnostics$completed_without_missing_targets,
      all_death_weights_one = all(wave_weights$all_death_weights_equal_one),
      no_path_product = all(!weights$prior_visit_ratio_multiplied) &&
        all(!model_specification$prior_visit_ratio_multiplied),
      no_future_predictors =
        all(!model_specification$current_or_future_predictors_used) &&
        all(model_specification$only_previsit_information),
      all_fits_converged = all(fit_diagnostics$convergence_code == 0L) &&
        all(fit_diagnostics$warnings_n == 0L),
      structural_redundancy_verified =
        all(structural_history$redundancy_verified) &&
        all(structural_history$mismatch_n == 0L)
    )
  )
}

.p6_sha256 <- function(path) {
  if (!requireNamespace("digest", quietly = TRUE)) {
    stop("Package `digest` is required for code provenance.", call. = FALSE)
  }
  digest::digest(file = path, algo = "sha256", serialize = FALSE)
}

.p6_normalize_header <- function(value) {
  value <- gsub(
    "([[:lower:][:digit:]])([[:upper:]])", "\\1_\\2",
    as.character(value), perl = TRUE
  )
  value <- tolower(gsub("[^[:alnum:]]+", "_", value, perl = TRUE))
  gsub("^_+|_+$", "", value, perl = TRUE)
}

.p6_safe_aggregate_identifier_headers <- function() {
  c(
    "participant_rows_written", "participant_ids_written",
    "participant_scores_written", "community_labels_written",
    "community_labels_persisted", "community_labels_returned",
    "participant_ids_returned", "participant_scores_returned",
    "participant_rows_returned"
  )
}

.p6_unsafe_identifier_header <- function(value, allow_safe = TRUE) {
  normalized <- .p6_normalize_header(value)
  compact <- gsub("_", "", normalized, fixed = TRUE)
  entity <- grepl(
    "(^|_)(participant|person|respondent|household|community|cluster|psu)($|_)",
    normalized, perl = TRUE
  )
  identifier <- grepl(
    "(^|_)(ids?|identifiers?|keys?|codes?|labels?)($|_)",
    normalized, perl = TRUE
  )
  concatenated <- grepl(
    paste0(
      "(participant|person|respondent|household|community|cluster|psu)",
      "(id|identifier|key|code|label)"
    ), compact, perl = TRUE
  ) || grepl(
    paste0(
      "(id|identifier|key|code|label)",
      "(participant|person|respondent|household|community|cluster|psu)"
    ), compact, perl = TRUE
  )
  standalone <- normalized %in% c("id", "identifier", "key", "code", "label")
  unsafe <- (entity && identifier) || concatenated || standalone
  if (allow_safe && normalized %in% .p6_safe_aggregate_identifier_headers()) {
    unsafe <- FALSE
  }
  unsafe
}

.p6_assert_aggregate <- function(
    data, name, protected_ids = character(), communities = character()) {
  if (!is.data.frame(data)) {
    stop("Output `", name, "` is not a data.frame.", call. = FALSE)
  }
  normalized_headers <- .p6_normalize_header(names(data))
  if (anyDuplicated(normalized_headers)) {
    stop(
      "Output `", name,
      "` has duplicated case/punctuation-insensitive normalized headers.",
      call. = FALSE
    )
  }
  unsafe_headers <- vapply(
    names(data), .p6_unsafe_identifier_header, logical(1L)
  )
  if (any(unsafe_headers)) {
    stop("Output `", name, "` exposes an identifier-pattern header.",
         call. = FALSE)
  }
  safe_headers <- intersect(
    .p6_safe_aggregate_identifier_headers(),
    normalized_headers
  )
  for (safe_header in safe_headers) {
    column <- names(data)[match(safe_header, normalized_headers)]
    value <- data[[column]]
    if (!is.logical(value) || anyNA(value) || any(value)) {
      stop(
        "Output `", name,
        "` misuses an allowlisted aggregate identifier flag.",
        call. = FALSE
      )
    }
  }
  field_name_columns <- intersect(
    c("variable", "field", "field_name", "history_field", "term"),
    names(data)
  )
  for (column in field_name_columns) {
    value <- as.character(data[[column]])
    unsafe_value <- vapply(
      value[!is.na(value)], .p6_unsafe_identifier_header,
      logical(1L), allow_safe = FALSE
    )
    if (any(unsafe_value)) {
      stop("Output `", name, "` assigns an identifier field role.",
           call. = FALSE)
    }
  }
  role_columns <- names(data)[grepl("role", names(data), ignore.case = TRUE)]
  for (column in role_columns) {
    role <- tolower(as.character(data[[column]]))
    forbidden_role <- grepl(
      paste(
        "identifier_or_cluster_key|participant[ _-]*(identifier|id)|",
        "community[ _-]*(identifier|id|label|key)|",
        "household[ _-]*(identifier|id|key)", sep = ""
      ), role, perl = TRUE
    )
    if (any(!is.na(role) & forbidden_role)) {
      stop("Output `", name, "` exposes an identifier-bearing field role.",
           call. = FALSE)
    }
  }
  if ("sha256" %in% names(data)) {
    sha256_value <- data[["sha256"]]
    if (!is.character(sha256_value) && !is.factor(sha256_value)) {
      stop(
        "Output `", name, "` has a non-text sha256 field.",
        call. = FALSE
      )
    }
    if (anyNA(sha256_value)) {
      stop(
        "Output `", name, "` contains a missing sha256 value.",
        call. = FALSE
      )
    }
    sha256_value <- as.character(sha256_value)
    if (any(!grepl("^[[:xdigit:]]{64}$", sha256_value, perl = TRUE))) {
      stop(
        "Output `", name,
        "` contains a non-64-hex value in the sha256 field.",
        call. = FALSE
      )
    }
  }
  text_columns <- names(data)[vapply(
    data, function(x) is.character(x) || is.factor(x), logical(1L)
  )]
  for (column in text_columns) {
    value <- as.character(data[[column]])
    value <- value[!is.na(value)]
    if (any(value %in% protected_ids) || any(value %in% communities)) {
      stop("Output `", name, "` exposes a protected label.", call. = FALSE)
    }
    participant_like_token <- grepl(
      "(^|[^0-9])[0-9]{12}([^0-9]|$)", value, perl = TRUE
    )
    if (identical(column, "sha256")) {
      exact_sha256_digest <- grepl(
        "^[[:xdigit:]]{64}$", value, perl = TRUE
      )
      if (any(!exact_sha256_digest)) {
        stop(
          "Output `", name,
          "` contains a non-64-hex value in the sha256 field.",
          call. = FALSE
        )
      }
      participant_like_token <-
        participant_like_token & !exact_sha256_digest
    }
    if (any(participant_like_token)) {
      stop("Output `", name, "` contains a 12-digit participant-like token.",
           call. = FALSE)
    }
  }
  invisible(TRUE)
}

.p6_run_privacy_header_tests <- function() {
  rejects <- function(data) {
    inherits(try(
      .p6_assert_aggregate(data, "synthetic_privacy"), silent = TRUE
    ), "try-error")
  }
  cases <- list(
    participant_key = data.frame(participant_key = 1),
    person_identifier = data.frame(person_identifier = 1),
    respondent_code = data.frame(respondent_code = 1),
    household_key = data.frame(household_key = 1),
    community_code = data.frame(community_code = 1),
    cluster_label = data.frame(cluster_label = 1),
    psu_id = data.frame(psu_id = 1)
  )
  rejection <- do.call(rbind, lapply(names(cases), function(name) {
    data.frame(
      test = paste0("privacy_rejects_", name),
      coverage = "identifier-pattern numeric header rejection",
      status = if (rejects(cases[[name]])) "passed" else "failed",
      elapsed_seconds = 0,
      message = "",
      stringsAsFactors = FALSE
    )
  }))
  acceptance <- data.frame(
    test = "privacy_allows_explicit_aggregate_identifier_flag",
    coverage = "explicit safe aggregate header allowlist",
    status = if (!rejects(data.frame(participant_ids_written = FALSE))) {
      "passed"
    } else "failed",
    elapsed_seconds = 0,
    message = "",
    stringsAsFactors = FALSE
  )
  misuse <- data.frame(
    test = "privacy_rejects_allowlisted_flag_value_misuse",
    coverage = "safe aggregate allowlist is boolean-false only",
    status = if (rejects(data.frame(
      participant_ids_written = 123456789012
    ))) "passed" else "failed",
    elapsed_seconds = 0, message = "", stringsAsFactors = FALSE
  )
  duplicated_safe_aliases <- data.frame(
    participant_ids_written = FALSE,
    ParticipantIDsWritten = 123456789012,
    check.names = FALSE
  )
  duplicate_alias <- data.frame(
    test = "privacy_rejects_duplicated_normalized_safe_header_alias",
    coverage = paste(
      "participant_ids_written plus numeric ParticipantIDsWritten",
      "duplicate-normalized alias rejection"
    ),
    status = if (
      anyDuplicated(.p6_normalize_header(names(duplicated_safe_aliases))) > 0L &&
        rejects(duplicated_safe_aliases)
    ) "passed" else "failed",
    elapsed_seconds = 0, message = "", stringsAsFactors = FALSE
  )
  true_sha256_digest <- paste0(
    "0caf56b00743efab36e31a9775dcfe99",
    "34fc0e9666a3c927e5ce661336300211"
  )
  digest_acceptance <- data.frame(
    test = "privacy_allows_exact_sha256_digest_with_12_digit_run",
    coverage = "exact sha256 field plus exact 64-hex digest exception",
    status = if (
      nchar(true_sha256_digest) == 64L &&
        grepl("^[[:xdigit:]]{64}$", true_sha256_digest, perl = TRUE) &&
        !rejects(data.frame(sha256 = true_sha256_digest))
    ) "passed" else "failed",
    elapsed_seconds = 0, message = "", stringsAsFactors = FALSE
  )
  digest_wrong_field <- data.frame(
    test = "privacy_rejects_sha256_shaped_digest_in_other_text_field",
    coverage = "no SHA exception outside the exact sha256 field",
    status = if (rejects(data.frame(
      aggregate_value = true_sha256_digest
    ))) "passed" else "failed",
    elapsed_seconds = 0, message = "", stringsAsFactors = FALSE
  )
  digest_malformed <- data.frame(
    test = "privacy_rejects_malformed_sha256_with_12_digit_run",
    coverage = "non-64-hex sha256 retains 12-digit-token rejection",
    status = if (rejects(data.frame(
      sha256 = paste0(true_sha256_digest, "g")
    ))) "passed" else "failed",
    elapsed_seconds = 0, message = "", stringsAsFactors = FALSE
  )
  digest_manifest_sentinel <- data.frame(
    test = "privacy_rejects_manifest_self_hash_sentinel_in_output_validator",
    coverage = "manifest self-hash sentinel is not an output exception",
    status = if (rejects(data.frame(
      sha256 = "self_hash_not_applicable"
    ))) "passed" else "failed",
    elapsed_seconds = 0, message = "", stringsAsFactors = FALSE
  )
  digest_numeric <- data.frame(
    test = "privacy_rejects_numeric_sha256_field",
    coverage = "sha256 must be text containing 64 hexadecimal characters",
    status = if (rejects(data.frame(
      sha256 = 123456789012
    ))) "passed" else "failed",
    elapsed_seconds = 0, message = "", stringsAsFactors = FALSE
  )
  digest_na_only <- data.frame(
    test = "privacy_rejects_na_only_sha256_field",
    coverage = "missing sha256 is not an exact 64-hex digest",
    status = if (rejects(data.frame(
      sha256 = NA_character_
    ))) "passed" else "failed",
    elapsed_seconds = 0, message = "", stringsAsFactors = FALSE
  )
  digest_valid_plus_na <- data.frame(
    test = "privacy_rejects_valid_sha256_plus_na",
    coverage = "every sha256 value must be nonmissing and exactly 64-hex",
    status = if (rejects(data.frame(
      sha256 = c(true_sha256_digest, NA_character_)
    ))) "passed" else "failed",
    elapsed_seconds = 0, message = "", stringsAsFactors = FALSE
  )
  rbind(
    rejection, acceptance, misuse, duplicate_alias,
    digest_acceptance, digest_wrong_field, digest_malformed,
    digest_manifest_sentinel, digest_numeric, digest_na_only,
    digest_valid_plus_na
  )
}

.p6_run_project_root_tests <- function() {
  parent <- tempfile(pattern = "p6_project_root_test_")
  root <- file.path(parent, "project")
  other_root <- file.path(parent, "other_project")
  dir.create(
    file.path(root, "analysis", "output"),
    recursive = TRUE, showWarnings = FALSE
  )
  dir.create(other_root, recursive = TRUE, showWarnings = FALSE)
  script <- file.path(
    root, "analysis", "06_event_retention_ipow_sensitivity.R"
  )
  created <- file.create(script)
  root_normalized <- normalizePath(root, winslash = "/", mustWork = TRUE)
  identity <- try(
    .p6_resolve_project_root(script, file.path(root, ".")),
    silent = TRUE
  )
  layout <- if (inherits(identity, "try-error")) {
    identity
  } else {
    try(.p6_assert_project_layout(
      identity, identity, file.path(identity, "analysis"),
      file.path(identity, "analysis", "output")
    ), silent = TRUE)
  }
  mismatch <- try(
    .p6_resolve_project_root(script, other_root), silent = TRUE
  )
  unlink(parent, recursive = TRUE, force = FALSE)
  data.frame(
    test = c(
      "project_root_normalized_identity_is_accepted",
      "project_root_normalized_mismatch_is_rejected"
    ),
    coverage = c(
      "normalized temp-root identity and exact layout",
      "normalized temp-root mismatch rejection before config loading"
    ),
    status = c(
      if (isTRUE(created) && !inherits(identity, "try-error") &&
          identical(identity, root_normalized) &&
          !inherits(layout, "try-error")) "passed" else "failed",
      if (inherits(mismatch, "try-error")) "passed" else "failed"
    ),
    elapsed_seconds = 0, message = "", stringsAsFactors = FALSE
  )
}

.p6_write_outputs <- function(outputs, report_lines) {
  written <- character()
  for (name in names(outputs)) {
    path <- file.path(output_dir, paste0("06_pilot_", name, ".csv"))
    utils::write.csv(outputs[[name]], path, row.names = FALSE, na = "")
    written <- c(written, path)
  }
  report_path <- file.path(output_dir, "06_pilot_report.md")
  writeLines(report_lines, report_path, useBytes = TRUE)
  c(written, report_path)
}

synthetic_tests <- rbind(
  .p6_run_test(
    "event_retention_ipow_module",
    run_event_retention_ipow_self_tests,
    paste(
      "state mapping; no future leakage; no path product; D weight=1;",
      "N/I/D unit-weight equivalence; community mapping drift rejection;",
      "Rubin pooling; aggregate-only public payload"
    )
  ),
  .p6_run_test(
    "event_model_prep_module",
    run_event_model_prep_self_tests,
    "event chronology; protected spine; covariate-only attachment"
  ),
  .p6_run_test(
    "imputation_helpers_module",
    run_imputation_helpers_self_tests,
    "covariate-only MI; observed-value preservation; identifier exclusion"
  ),
  .p6_run_privacy_header_tests(),
  .p6_run_project_root_tests()
)
synthetic_tests <- .p6_add_metadata(synthetic_tests)
if (any(synthetic_tests$status != "passed")) {
  stop("At least one synthetic module test failed; real pilot not started.",
       call. = FALSE)
}

required_archives <- unique(unname(archive_paths[c(
  "wave2011_questionnaire", "wave2011_blood", "wave2013",
  "wave2015_questionnaire", "wave2015_blood", "wave2018", "wave2020"
)]))
missing_archives <- required_archives[!file.exists(required_archives)]
if (length(missing_archives)) {
  stop("A required CHARLS release archive is absent.", call. = FALSE)
}

reader <- function(archive_path, member, columns) {
  charls_read_dta_columns(
    archive = archive_path, member = member, columns = columns,
    strict = TRUE, n_max = Inf
  )
}

message(
  "Building locked in-memory panels for aggregate-only retention-IPOW pilot."
)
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
membership <- final_cohort_result$in_memory_membership
b_event_person_period <- model_input_result$b_event_person_period
model_input_invariants <- model_input_result$invariants
build_seconds <- .p6_elapsed(build_started)
if (any(!model_input_invariants$passed)) {
  stop("Current rebuilt model inputs fail a locked invariant.", call. = FALSE)
}

protected_ids <- unique(as.character(b_event_person_period$ID))
communities <- unique(as.character(b_event_person_period$communityID))
if (anyNA(protected_ids) || anyNA(communities)) {
  stop("Protected event keys or community mappings are incomplete.",
       call. = FALSE)
}

existing_flow_path <- file.path(output_dir, "01_final_cohort_flow.csv")
if (!file.exists(existing_flow_path)) {
  stop("The aggregate 01 final cohort flow is required.", call. = FALSE)
}
existing_flow <- utils::read.csv(existing_flow_path, stringsAsFactors = FALSE)
markers <- data.frame(
  marker = c("CHG-WC", "CHG-CVAI"),
  exposure_column = c("chg_wc_twa", "chg_cvai_twa"),
  imputation_seed = analysis_constants$random_seed + c(601L, 602L),
  stringsAsFactors = FALSE
)
reconciliation <- do.call(rbind, lapply(markers$marker, function(marker) {
  current <- b_event_person_period[
    as.character(b_event_person_period$marker) == marker, , drop = FALSE
  ]
  expected <- existing_flow[
    existing_flow$marker == marker &
      existing_flow$cohort == "Cohort B-event" &
      existing_flow$stage_code == "B-E2", , drop = FALSE
  ]
  current_n <- length(unique(as.character(current$ID)))
  expected_n <- if (nrow(expected) == 1L) .p6_numeric(expected$remaining_n) else NA
  data.frame(
    phase = "pilot", marker = marker,
    current_B_event_participants_n = current_n,
    existing_01_B_E2_participants_n = expected_n,
    person_period_rows_n = nrow(current),
    period_keys_unique = !anyDuplicated(.p6_key(
      current$ID, current$period_index
    )),
    reconciles_with_existing_01 = is.finite(expected_n) && current_n == expected_n,
    stringsAsFactors = FALSE
  )
}))
if (any(!reconciliation$period_keys_unique) ||
    any(!reconciliation$reconciles_with_existing_01)) {
  stop("The rebuilt B-event sources do not reconcile with 01.", call. = FALSE)
}

message("Running real pilot only: m=2, maxit=5, both markers; no bootstrap.")
marker_results <- vector("list", nrow(markers))
for (j in seq_len(nrow(markers))) {
  message("Running aggregate-only retention-IPOW pilot for ",
          markers$marker[j], ".")
  marker_results[[j]] <- .p6_fit_marker(
    marker = markers$marker[j],
    exposure_column = markers$exposure_column[j],
    seed = markers$imputation_seed[j],
    membership = membership,
    exposure_panel = exposure_panel,
    cognition_panel = cognition_panel,
    tracking_panel = tracking_panel,
    b_event_person_period = b_event_person_period
  )
}

outputs <- list(
  synthetic_tests = synthetic_tests,
  source_reconciliation = reconciliation,
  source_qc = .p6_bind(marker_results, "source_qc"),
  history_state_counts = .p6_bind(marker_results, "history_state_counts"),
  state_mapping = .p6_bind(marker_results, "state_mapping"),
  observation_probabilities =
    .p6_bind(marker_results, "observation_probabilities"),
  classified_observation_probabilities =
    .p6_bind(marker_results, "classified_observation_probabilities"),
  wave_weight_diagnostics =
    .p6_bind(marker_results, "wave_weight_diagnostics"),
  weight_diagnostics = .p6_bind(marker_results, "weight_diagnostics"),
  per_imputation_beta = .p6_bind(marker_results, "per_imputation_beta"),
  pooled_beta = .p6_bind(marker_results, "pooled_beta"),
  fit_diagnostics = .p6_bind(marker_results, "fit_diagnostics"),
  model_specification = .p6_bind(marker_results, "model_specification"),
  formula_specification = .p6_bind(marker_results, "formula_specification"),
  structural_history_diagnostics =
    .p6_bind(marker_results, "structural_history_diagnostics"),
  history_contract = .p6_add_metadata(.p6_history_contract()),
  community_mapping_contract = .p6_bind(marker_results, "mapping_contract"),
  retention_contract = .p6_bind(marker_results, "retention_contract"),
  mi_design_contract = .p6_bind(marker_results, "mi_design_contract"),
  factor_level_contract = .p6_bind(marker_results, "factor_level_contract"),
  imputation_diagnostics =
    .p6_bind(marker_results, "imputation_diagnostics"),
  imputation_missingness =
    .p6_bind(marker_results, "imputation_missingness"),
  imputation_chain_summary =
    .p6_bind(marker_results, "imputation_chain_summary"),
  imputation_chain_trace =
    .p6_bind(marker_results, "imputation_chain_trace"),
  imputation_logged_events =
    .p6_bind(marker_results, "imputation_logged_events")
)

code_provenance <- data.frame(
  phase = "pilot",
  relative_file = c(
    "analysis/06_event_retention_ipow_sensitivity.R",
    "analysis/R/event_retention_ipow.R",
    "analysis/R/event_model_prep.R",
    "analysis/R/imputation_helpers.R"
  ),
  sha256 = vapply(c(
    script_path,
    file.path(analysis_dir, "R", "event_retention_ipow.R"),
    file.path(analysis_dir, "R", "event_model_prep.R"),
    file.path(analysis_dir, "R", "imputation_helpers.R")
  ), .p6_sha256, character(1L)),
  stringsAsFactors = FALSE
)
api_contract <- data.frame(
  phase = "pilot",
  function_name = c(
    "prepare_event_retention_ipow",
    "estimate_event_retention_ipow",
    "fit_event_retention_ipow_multinomial",
    "pool_event_retention_ipow_beta_I",
    "run_event_retention_ipow_self_tests"
  ),
  driver_role = c(
    "validate full B-event spine and attach exact prior history",
    "fit visit-specific observation models and construct weights",
    "fit weighted N/I/D model with two cluster inferences",
    "Rubin/Barnard-Rubin pool beta_I across MI",
    "run aggregate-only synthetic contract tests"
  ),
  helper_modified_by_driver = FALSE,
  stringsAsFactors = FALSE
)
outputs$code_provenance <- code_provenance
outputs$api_contract <- api_contract

internal <- lapply(marker_results, `[[`, "internal")
gate <- do.call(rbind, list(
  .p6_gate(
    "all synthetic tests passed",
    all(synthetic_tests$status == "passed"),
    sum(synthetic_tests$status == "passed"), nrow(synthetic_tests)
  ),
  .p6_gate(
    "both full B-event sources reconcile with 01",
    all(reconciliation$reconciles_with_existing_01),
    sum(reconciliation$reconciles_with_existing_01), 2L
  ),
  .p6_gate(
    "strict MI has zero logged events",
    all(vapply(internal, `[[`, numeric(1L), "logged_events_n") == 0),
    sum(vapply(internal, `[[`, numeric(1L), "logged_events_n")), 0L
  ),
  .p6_gate(
    "all MI targets completed",
    all(vapply(internal, `[[`, logical(1L),
               "completed_without_missing_targets")),
    sum(vapply(internal, `[[`, logical(1L),
               "completed_without_missing_targets")), 2L
  ),
  .p6_gate(
    "no current or future predictor leakage",
    all(vapply(internal, `[[`, logical(1L), "no_future_predictors")),
    sum(vapply(internal, `[[`, logical(1L), "no_future_predictors")), 2L
  ),
  .p6_gate(
    "no path-product weights",
    all(vapply(internal, `[[`, logical(1L), "no_path_product")),
    sum(vapply(internal, `[[`, logical(1L), "no_path_product")), 2L
  ),
  .p6_gate(
    "all competing-death weights equal one",
    all(vapply(internal, `[[`, logical(1L), "all_death_weights_one")),
    sum(vapply(internal, `[[`, logical(1L), "all_death_weights_one")), 2L
  ),
  .p6_gate(
    "community mapping is stable across MI",
    all(vapply(internal, `[[`, logical(1L), "mapping_stable")),
    sum(vapply(internal, `[[`, logical(1L), "mapping_stable")), 2L
  ),
  .p6_gate(
    "all weighted multinomial fits converged without warnings",
    all(vapply(internal, `[[`, logical(1L), "all_fits_converged")),
    sum(vapply(internal, `[[`, logical(1L), "all_fits_converged")), 2L
  ),
  .p6_gate(
    "process history redundancy verified",
    all(vapply(internal, `[[`, logical(1L),
               "structural_redundancy_verified")),
    sum(vapply(internal, `[[`, logical(1L),
               "structural_redundancy_verified")), 2L
  ),
  .p6_gate(
    "community and participant inference both returned",
    nrow(outputs$per_imputation_beta) == 8L &&
      setequal(outputs$per_imputation_beta$cluster_level,
               c("community", "participant")),
    nrow(outputs$per_imputation_beta), 8L
  ),
  .p6_gate(
    "both beta_I variants pooled for both markers",
    nrow(outputs$pooled_beta) == 4L &&
      setequal(outputs$pooled_beta$cluster_level,
               c("community", "participant")),
    nrow(outputs$pooled_beta), 4L
  ),
  .p6_gate(
    "formal execution remains hard-disabled",
    !.p6_binary_flag("CHARLS_EVENT_RETENTION_FORMAL", "0"),
    "disabled", "disabled"
  )
))

privacy_contract <- data.frame(
  phase = "pilot",
  output_prefix = "06_pilot_",
  participant_rows_written = FALSE,
  participant_ids_written = FALSE,
  participant_scores_written = FALSE,
  community_labels_written = FALSE,
  mapping_hash_written = FALSE,
  aggregate_outputs_only = TRUE,
  text_field_twelve_digit_token_scan_passed = TRUE,
  numeric_field_identifier_header_scan_passed = TRUE,
  numeric_field_role_scan_passed = TRUE,
  protected_value_scan_passed = TRUE,
  formal_artifacts_before_n = length(formal_artifacts_before),
  stringsAsFactors = FALSE
)
outputs$privacy_contract <- privacy_contract
outputs$gate <- gate

runtime <- rbind(
  data.frame(
    phase = "real-data in-memory build", marker = "all",
    imputations_m = NA_integer_, iterations_n = NA_integer_,
    elapsed_seconds = build_seconds, formal_started = FALSE,
    stringsAsFactors = FALSE
  ),
  .p6_bind(marker_results, "runtime"),
  data.frame(
    phase = "pilot total through aggregation", marker = "all",
    imputations_m = 2L, iterations_n = 5L,
    elapsed_seconds = .p6_elapsed(started_all), formal_started = FALSE,
    stringsAsFactors = FALSE
  )
)
outputs$runtime <- runtime

for (name in names(outputs)) {
  .p6_assert_aggregate(outputs[[name]], name, protected_ids, communities)
}
if (any(gate$status != "passed")) {
  failed <- gate$gate[gate$status != "passed"]
  stop(
    "Pilot gates failed before persistence: ",
    paste(failed, collapse = " | "), call. = FALSE
  )
}

formal_artifacts_after_analysis <- .p6_formal_artifacts()
if (length(formal_artifacts_after_analysis)) {
  stop("A non-pilot 06 artifact appeared before persistence.", call. = FALSE)
}

report_lines <- c(
  "# Pilot B-event retention-IPOW sensitivity",
  "",
  paste0("- Mode: pilot only (m=2, maxit=5); formal m=30 is hard-disabled."),
  paste0(
    "- Sources: full marker-specific B-event risk sets; ",
    paste(
      reconciliation$marker,
      reconciliation$current_B_event_participants_n,
      sep = " n=", collapse = "; "
    ), "."
  ),
  paste0(
    "- Retention model: N/I classified; C/M known-alive unclassified; ",
    "U unknown-or-lost with vital status unresolved; D excluded from ",
    "observation models and retained with weight 1."
  ),
  paste0(
    "- Weights: visit-specific stabilized ratios, normalized and 1st/99th ",
    "percentile truncated within visit among N/I; no path product."
  ),
  paste0(
    "- Inference: community-cluster HC1 primary within each imputation; ",
    "participant-cluster HC1 sensitivity; Rubin/Barnard-Rubin pooling."
  ),
  paste0(
    "- Pilot pooled beta_I rows: ", nrow(outputs$pooled_beta),
    "; all aggregate gates passed: ", all(gate$status == "passed"), "."
  ),
  "- No participant identifiers, participant rows, scores, community labels, or mapping hashes were persisted.",
  "- These are pilot sensitivity results and are not formal manuscript estimates."
)
if (any(vapply(protected_ids, function(value) {
  any(grepl(value, report_lines, fixed = TRUE))
}, logical(1L))) || any(vapply(communities, function(value) {
  any(grepl(value, report_lines, fixed = TRUE))
}, logical(1L))) || any(grepl(
  "(^|[^0-9])[0-9]{12}([^0-9]|$)", report_lines, perl = TRUE
))) {
  stop("The pilot report failed its protected-token scan.", call. = FALSE)
}

rm(
  exposure_sources, exposure_panel, cognition_panel, tracking_panel,
  covariate_result, covariate_panel, assessment_age_panel,
  frozen_cutoff_result, cognitive_outcome_panel, final_cohort_result,
  baseline_marker_panel, model_input_result, membership,
  b_event_person_period, existing_flow, marker_results,
  protected_ids, communities
)
invisible(gc())
written <- .p6_write_outputs(outputs, report_lines)
formal_artifacts_after_write <- .p6_formal_artifacts()
if (length(formal_artifacts_after_write)) {
  stop("A non-pilot 06 artifact was written despite the formal lock.",
       call. = FALSE)
}
message(
  "Pilot-only event-retention IPOW complete. Aggregate files written: ",
  length(written), "; formal artifacts written: 0."
)
