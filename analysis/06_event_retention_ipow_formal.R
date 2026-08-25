# Formal B-event retention-IPOW driver with fail-closed synthetic preflight.
#
# Default execution is synthetic-only and reads no CHARLS release archive.
# Real m=30/maxit=20 execution requires BOTH:
#   CHARLS_EVENT_RETENTION_FORMAL=1
#   CHARLS_EVENT_RETENTION_FORMAL_SYNTHETIC_ONLY=0
# The real branch writes only after every locked post-fit gate and aggregate
# privacy/manifest check passes. There is no bootstrap and no Holm-family role.

options(stringsAsFactors = FALSE)

.f6_script_path <- function() {
  arguments <- commandArgs(trailingOnly = FALSE)
  file_argument <- grep("^--file=", arguments, value = TRUE)
  if (length(file_argument)) {
    return(normalizePath(
      sub("^--file=", "", file_argument[[1L]]),
      winslash = "/", mustWork = TRUE
    ))
  }
  normalizePath(
    file.path(getwd(), "analysis", "06_event_retention_ipow_formal.R"),
    winslash = "/", mustWork = TRUE
  )
}

.f6_resolve_project_root <- function(script_path, configured_root = "") {
  if (length(script_path) != 1L || is.na(script_path) ||
      !nzchar(script_path)) {
    stop("The formal driver script path is invalid.", call. = FALSE)
  }
  normalized_script <- tryCatch(
    normalizePath(script_path, winslash = "/", mustWork = TRUE),
    error = function(...) {
      stop("The formal driver script path cannot be normalized.",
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

.f6_assert_project_layout <- function(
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

.f6_assert_project_paths <- function(
    script_root, paths, relative_files, must_work = TRUE) {
  if (!length(relative_files) || length(paths) != length(relative_files) ||
      anyNA(relative_files) || any(!nzchar(relative_files)) ||
      any(grepl("^([[:alpha:]]:|[/\\\\]{1,2})", relative_files,
                perl = TRUE)) ||
      any(grepl("(^|[/\\\\])\\.\\.($|[/\\\\])", relative_files,
                perl = TRUE))) {
    stop("Project-relative provenance paths are invalid.", call. = FALSE)
  }
  normalize_one <- function(path) {
    normalizePath(path, winslash = "/", mustWork = must_work)
  }
  root <- normalizePath(script_root, winslash = "/", mustWork = TRUE)
  observed <- unname(vapply(paths, normalize_one, character(1L)))
  expected <- unname(vapply(
    file.path(root, relative_files), normalize_one, character(1L)
  ))
  inside_root <- startsWith(observed, paste0(root, "/"))
  if (!identical(observed, expected) || any(!inside_root)) {
    stop(
      "A provenance, reconciliation, module, or output path escapes the locked root.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.f6_binary_flag <- function(name, default) {
  value <- Sys.getenv(name, unset = default)
  if (!value %in% c("0", "1")) {
    stop("`", name, "` must be exactly 0 or 1.", call. = FALSE)
  }
  identical(value, "1")
}

.f6_gate <- function(gate, passed, observed, expected, role = "hard_gate") {
  data.frame(
    phase = "formal", gate = gate,
    role = role,
    status = if (isTRUE(passed)) "passed" else "failed",
    observed = as.character(observed),
    expected = as.character(expected),
    stringsAsFactors = FALSE
  )
}

.f6_locked_postfit_gate_names <- function() {
  c(
    "exactly 60 marker-imputation fits",
    "locked formal MI is m=30 and maxit=20",
    "MICE logged events equal zero",
    "residual target missingness equals zero",
    "observed covariate values unchanged",
    "all assessable MI chain statistics finite",
    "01/02 source reconciliation, exposure scaling, and period keys",
    "community mapping stable within and across MI",
    "state and strictly prior history row accounting",
    "no current or future predictor leakage",
    "prior-process redundancy verified",
    "visit-specific weights are not path products",
    "all competing-death weights equal one",
    "C/M versus U state semantics are exact",
    "observation GLMs full-rank, converged, finite, warning-free",
    "classified N/I probabilities below 0.01 equal zero",
    "unclassified and unresolved extremes disclosed separately",
    "final classified weight maximum at most 10",
    "visit-specific classified ESS fraction at least 0.50",
    "60 community and 60 participant beta rows share points",
    "all weighted multinomial fits finite and warning-free",
    "independent Rubin components reproduce pooled output",
    "retention sensitivity excluded from Holm and bootstrap",
    "aggregate privacy contract",
    "exact output manifest contract"
  )
}

.f6_postfit_failure_message <- function(gates) {
  locked <- .f6_locked_postfit_gate_names()
  valid_registry <- is.data.frame(gates) &&
    all(c("gate", "status") %in% names(gates)) &&
    nrow(gates) == length(locked) &&
    !anyNA(gates[c("gate", "status")]) &&
    !anyDuplicated(as.character(gates$gate)) &&
    setequal(as.character(gates$gate), locked) &&
    all(as.character(gates$status) %in% c("passed", "failed"))
  if (!isTRUE(valid_registry)) {
    stop("Post-fit diagnostic gate registry is invalid.", call. = FALSE)
  }
  failed <- locked[locked %in% as.character(
    gates$gate[as.character(gates$status) == "failed"]
  )]
  if (!length(failed)) return(NULL)
  paste0(
    "Locked formal post-fit gate failure count=", length(failed),
    "; failed gates=", paste(failed, collapse = " | "), "."
  )
}

.f6_normalize_header <- function(value) {
  value <- gsub(
    "([[:lower:][:digit:]])([[:upper:]])", "\\1_\\2",
    as.character(value), perl = TRUE
  )
  value <- tolower(gsub("[^[:alnum:]]+", "_", value, perl = TRUE))
  gsub("^_+|_+$", "", value, perl = TRUE)
}

.f6_safe_aggregate_identifier_headers <- function() {
  c(
    "participant_rows_written", "participant_ids_written",
    "participant_scores_written", "community_labels_written",
    "community_labels_persisted", "community_labels_returned",
    "participant_ids_returned", "participant_scores_returned",
    "participant_rows_returned"
  )
}

.f6_unsafe_identifier_header <- function(value, allow_safe = TRUE) {
  normalized <- .f6_normalize_header(value)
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
  if (allow_safe && normalized %in% .f6_safe_aggregate_identifier_headers()) {
    unsafe <- FALSE
  }
  unsafe
}

.f6_assert_aggregate_privacy <- function(
    data, name, protected_ids = character(), communities = character()) {
  if (!is.data.frame(data)) {
    stop("Output `", name, "` is not a data.frame.", call. = FALSE)
  }
  normalized_headers <- .f6_normalize_header(names(data))
  if (anyDuplicated(normalized_headers)) {
    stop(
      "Output `", name,
      "` has duplicated case/punctuation-insensitive normalized headers.",
      call. = FALSE
    )
  }
  unsafe_headers <- vapply(
    names(data), .f6_unsafe_identifier_header, logical(1L)
  )
  if (any(unsafe_headers)) {
    stop("Output `", name, "` exposes an identifier-pattern header.",
         call. = FALSE)
  }
  safe_headers <- intersect(
    .f6_safe_aggregate_identifier_headers(),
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
      value[!is.na(value)], .f6_unsafe_identifier_header,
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
      stop(
        "Output `", name,
        "` contains a 12-digit participant-like token in a text field.",
        call. = FALSE
      )
    }
  }
  invisible(TRUE)
}

.f6_markers <- function() c("CHG-WC", "CHG-CVAI")

.f6_add_metadata <- function(data, marker = NULL, imputation = NULL) {
  if (!is.data.frame(data)) {
    stop("Formal metadata can be attached only to a data.frame.",
         call. = FALSE)
  }
  data$phase <- rep("formal", nrow(data))
  if (!is.null(marker)) data$marker <- rep(as.character(marker), nrow(data))
  if (!is.null(imputation)) {
    data$imputation <- rep(as.integer(imputation), nrow(data))
  }
  front <- intersect(c("phase", "marker", "imputation"), names(data))
  data[c(front, setdiff(names(data), front))]
}

.f6_locked_prior_visit_state_domain <- function() {
  c(
    "observed_nonimpaired", "incident_impairment", "competing_death",
    "alive_score_observed_outcome_unclassifiable",
    "alive_cognition_unobserved", "unknown_or_lost"
  )
}

.f6_complete_history_state_counts <- function(data, marker) {
  required_columns <- c(
    "marker", "period_index", "history_source_wave",
    "prior_visit_state", "rows_n"
  )
  domain <- .f6_locked_prior_visit_state_domain()
  absorbing_states <- c("incident_impairment", "competing_death")
  required_observed_states <- setdiff(domain, absorbing_states)
  valid_marker <- length(marker) == 1L && !is.na(marker) &&
    as.character(marker) %in% .f6_markers()
  valid_schema <- is.data.frame(data) &&
    identical(sort(names(data)), sort(required_columns)) &&
    nrow(data) >= length(required_observed_states) &&
    nrow(data) <= length(domain)
  if (!isTRUE(valid_marker) || !isTRUE(valid_schema)) {
    stop("Formal history-state count input schema is invalid.",
         call. = FALSE)
  }
  if (anyNA(data[required_columns]) ||
      (!is.character(data$marker) && !is.factor(data$marker)) ||
      (!is.character(data$prior_visit_state) &&
         !is.factor(data$prior_visit_state)) ||
      !is.numeric(data$period_index) ||
      !is.numeric(data$history_source_wave) ||
      !is.numeric(data$rows_n)) {
    stop("Formal history-state count values are invalid.", call. = FALSE)
  }
  marker_value <- as.character(data$marker)
  period_value <- as.numeric(data$period_index)
  wave_value <- as.numeric(data$history_source_wave)
  state_value <- as.character(data$prior_visit_state)
  count_value <- as.numeric(data$rows_n)
  key <- paste(
    marker_value, period_value, wave_value, state_value, sep = "\r"
  )
  valid_keys <- all(marker_value == as.character(marker)) &&
    all(period_value == 2) && all(wave_value == 2018) &&
    all(state_value %in% domain) && !anyDuplicated(key) &&
    all(required_observed_states %in% state_value)
  valid_counts <- all(is.finite(count_value)) &&
    all(count_value >= 0) && all(count_value == floor(count_value)) &&
    all(count_value[state_value %in% absorbing_states] == 0)
  if (!isTRUE(valid_keys) || !isTRUE(valid_counts)) {
    stop("Formal history-state count keys or counts are invalid.",
         call. = FALSE)
  }
  input_total <- sum(count_value)
  completed <- data.frame(
    marker = rep(as.character(marker), length(domain)),
    period_index = rep(2L, length(domain)),
    history_source_wave = rep(2018L, length(domain)),
    prior_visit_state = domain,
    rows_n = rep(0, length(domain)),
    stringsAsFactors = FALSE
  )
  completed_index <- match(state_value, completed$prior_visit_state)
  completed$rows_n[completed_index] <- count_value
  preserved <- !anyNA(completed_index) && all(
    completed$rows_n[completed_index] == count_value
  )
  missing_states <- setdiff(domain, state_value)
  zero_fill_exact <- all(missing_states %in% absorbing_states) && all(
    completed$rows_n[completed$prior_visit_state %in% missing_states] == 0
  )
  total_unchanged <- isTRUE(all.equal(
    sum(completed$rows_n), input_total,
    tolerance = 0, check.attributes = FALSE
  ))
  output_exact <- nrow(completed) == length(domain) &&
    identical(as.character(completed$prior_visit_state), domain) &&
    !anyDuplicated(paste(
      completed$marker, completed$period_index,
      completed$history_source_wave, completed$prior_visit_state,
      sep = "\r"
    )) && all(completed$period_index == 2L) &&
    all(completed$history_source_wave == 2018L)
  if (!preserved || !zero_fill_exact || !total_unchanged || !output_exact) {
    stop("Formal history-state zero-fill contract failed.", call. = FALSE)
  }
  completed
}

.f6_imputation_variables <- function() {
  c(
    "adl_any_limitation", "age_2011", "alcohol", "cesd10", "diabetes",
    "education_group", "heart_problems", "hypertension", "partnered",
    "sex", "smoking", "stroke", "urban_residence"
  )
}

.f6_dependency_relative_files <- function() {
  c(
    "analysis/06_event_retention_ipow_formal.R",
    "analysis/06_event_retention_ipow_sensitivity.R",
    "analysis/config.R",
    paste0("analysis/R/", c(
      "archive_io.R", "wave_maps.R", "exposure_scores.R",
      "cognition_scores.R", "cognitive_outcomes.R",
      "build_cognitive_outcomes.R", "followup_states.R",
      "covariate_harmonization.R", "build_exposure_panel.R",
      "build_cognition_panel.R", "build_followup_tracking.R",
      "build_covariate_panel.R", "cohort_helpers.R",
      "final_cohort_construction.R", "model_input_construction.R",
      "imputation_helpers.R", "primary_model_prep.R",
      "event_model_prep.R", "event_retention_ipow.R"
    ))
  )
}

.f6_reconciliation_relative_files <- function() {
  c(
    "analysis/output/01_final_cohort_flow.csv",
    "analysis/output/02_frozen_exposure_cutpoints.csv"
  )
}

.f6_sha256 <- function(path) {
  if (!requireNamespace("digest", quietly = TRUE)) {
    stop("Package `digest` is required for formal provenance.",
         call. = FALSE)
  }
  digest::digest(file = path, algo = "sha256", serialize = FALSE)
}

.f6_reconcile_exposure_standardization <- function(
    standardization, frozen_cutpoints, marker, exposure_column) {
  required <- c(
    "cohort_scope", "marker", "metric", "frozen_on_membership_flag",
    "reference_population_n", "reference_observed_n", "sd_center",
    "sd_scale"
  )
  if (!is.list(standardization) ||
      !all(c("center", "scale", "reference_n", "source_column") %in%
             names(standardization)) ||
      !.f6_has_columns(frozen_cutpoints, required)) {
    stop("Exposure-standardization reconciliation inputs are incomplete.",
         call. = FALSE)
  }
  frozen <- frozen_cutpoints[
    frozen_cutpoints$cohort_scope == "Cohort B landmark" &
      frozen_cutpoints$marker == marker &
      frozen_cutpoints$metric == exposure_column &
      frozen_cutpoints$frozen_on_membership_flag == "b_landmark_eligible",
    , drop = FALSE
  ]
  if (nrow(frozen) != 1L ||
      !identical(as.character(standardization$source_column), exposure_column)) {
    stop("The exact 02 exposure-standardization row is not unique.",
         call. = FALSE)
  }
  tolerance <- 1e-10
  center_difference <- abs(
    as.numeric(standardization$center) - as.numeric(frozen$sd_center)
  )
  sd_difference <- abs(
    as.numeric(standardization$scale) - as.numeric(frozen$sd_scale)
  )
  reference_match <-
    as.integer(standardization$reference_n) ==
      as.integer(frozen$reference_population_n) &&
    as.integer(standardization$reference_n) ==
      as.integer(frozen$reference_observed_n)
  center_match <- is.finite(center_difference) &&
    center_difference <= tolerance
  sd_match <- is.finite(sd_difference) && sd_difference <= tolerance
  data.frame(
    marker = marker, exposure_column = exposure_column,
    reference_population = as.character(frozen$cohort_scope),
    membership_flag = as.character(frozen$frozen_on_membership_flag),
    rederived_reference_n = as.integer(standardization$reference_n),
    frozen_reference_population_n =
      as.integer(frozen$reference_population_n),
    frozen_reference_observed_n = as.integer(frozen$reference_observed_n),
    rederived_center = as.numeric(standardization$center),
    frozen_center = as.numeric(frozen$sd_center),
    center_abs_difference = center_difference,
    rederived_sd = as.numeric(standardization$scale),
    frozen_sd = as.numeric(frozen$sd_scale),
    sd_abs_difference = sd_difference,
    numeric_tolerance = tolerance,
    reference_n_matches = reference_match,
    center_matches = center_match, sd_matches = sd_match,
    reconciles_with_existing_02 =
      reference_match && center_match && sd_match,
    stringsAsFactors = FALSE
  )
}

.f6_key <- function(data, columns) {
  if (!is.data.frame(data) || !length(columns) ||
      !all(columns %in% names(data))) return(character())
  values <- lapply(data[columns], function(value) {
    if (is.factor(value)) value <- as.character(value)
    as.character(value)
  })
  if (!nrow(data)) return(character())
  do.call(paste, c(values, sep = "\r"))
}

.f6_has_columns <- function(data, columns) {
  is.data.frame(data) && all(columns %in% names(data))
}

.f6_nonempty_unique <- function(data, key_columns, required_columns = character()) {
  required <- unique(c(key_columns, required_columns))
  if (!.f6_has_columns(data, required) || nrow(data) < 1L) return(FALSE)
  key <- .f6_key(data, key_columns)
  length(key) == nrow(data) && !anyNA(data[key_columns]) && !anyDuplicated(key)
}

.f6_exact_grid <- function(data, key_columns, expected) {
  if (!is.data.frame(expected) ||
      !.f6_nonempty_unique(expected, key_columns) ||
      !.f6_nonempty_unique(data, key_columns) ||
      nrow(data) != nrow(expected)) return(FALSE)
  setequal(.f6_key(data, key_columns), .f6_key(expected, key_columns))
}

.f6_same_keys <- function(left, right, key_columns) {
  .f6_nonempty_unique(left, key_columns) &&
    .f6_nonempty_unique(right, key_columns) &&
    nrow(left) == nrow(right) &&
    setequal(.f6_key(left, key_columns), .f6_key(right, key_columns))
}

.f6_all_true <- function(value) {
  length(value) > 0L && !anyNA(value) && all(value %in% TRUE)
}

.f6_all_false <- function(value) {
  length(value) > 0L && !anyNA(value) && all(value %in% FALSE)
}

.f6_period_wave_exact <- function(data) {
  .f6_has_columns(data, c("period_index", "scheduled_end_wave")) &&
    nrow(data) > 0L && !anyNA(data[c("period_index", "scheduled_end_wave")]) &&
    all(as.integer(data$scheduled_end_wave) == ifelse(
      as.integer(data$period_index) == 1L, 2018L, 2020L
    ))
}

.f6_release_directory_name <- function() "06_formal_completed"

.f6_assert_empty_release_namespace <- function(release_root) {
  if (!dir.exists(release_root)) {
    stop("Formal release root does not exist.", call. = FALSE)
  }
  release_name <- .f6_release_directory_name()
  entries <- list.files(
    release_root, all.files = TRUE, no.. = TRUE, full.names = FALSE
  )
  forbidden <- entries[
    grepl("^06_formal_", entries) |
      grepl(paste0("^\\.", release_name, "\\."), entries)
  ]
  if (length(forbidden)) {
    stop(
      "The formal release namespace contains a completed, flat, locked, ",
      "staged, or rollback entry.", call. = FALSE
    )
  }
  invisible(TRUE)
}

.f6_expected_output_keys <- function() {
  c(
    "synthetic_gate_tests", "source_reconciliation",
    "exposure_standardization", "source_qc", "history_state_counts",
    "state_mapping", "observation_probabilities",
    "classified_observation_probabilities",
    "unclassified_observation_probabilities", "wave_weight_diagnostics",
    "weight_diagnostics", "per_imputation_beta", "pooled_beta",
    "rubin_recalculation", "fit_diagnostics", "model_specification",
    "formula_specification", "structural_history_diagnostics",
    "history_contract", "community_mapping_contract",
    "retention_contract", "mi_design_contract", "factor_level_contract",
    "imputation_diagnostics", "imputation_missingness",
    "imputation_chain_summary", "imputation_chain_trace",
    "imputation_logged_events", "code_provenance", "api_contract",
    "privacy_contract", "manifest_contract", "gate", "runtime"
  )
}

.f6_transactional_directory_release <- function(
    release_root, release_name, build_stage, verify_release,
    fault = c("none", "before_commit", "after_commit")) {
  fault <- match.arg(fault)
  if (!is.function(build_stage) || !is.function(verify_release) ||
      length(release_name) != 1L || is.na(release_name) ||
      !grepl("^[A-Za-z0-9_.-]+$", release_name)) {
    stop("Transactional release arguments are invalid.", call. = FALSE)
  }
  if (!dir.exists(release_root)) {
    stop("Transactional release root does not exist.", call. = FALSE)
  }
  root <- normalizePath(release_root, winslash = "/", mustWork = TRUE)
  if (startsWith(root, "//")) {
    stop("Formal transactional release requires a local same-volume root.",
         call. = FALSE)
  }
  final <- file.path(root, release_name)
  lock <- file.path(root, paste0(".", release_name, ".namespace.lock"))
  stale_pattern <- paste0(
    "^\\.", release_name, "\\.(stage|rollback)_"
  )
  stale <- list.files(
    root, pattern = stale_pattern, all.files = TRUE, no.. = TRUE
  )
  if (length(stale)) {
    stop("A stale formal staging or rollback directory requires audit.",
         call. = FALSE)
  }
  if (file.exists(final) || dir.exists(final)) {
    stop("A completed formal release already exists.", call. = FALSE)
  }
  if (!dir.create(lock, recursive = FALSE, showWarnings = FALSE)) {
    stop("The formal release namespace is locked by another process.",
         call. = FALSE)
  }
  on.exit(unlink(lock, recursive = TRUE, force = FALSE), add = TRUE)
  if (file.exists(final) || dir.exists(final)) {
    stop("A completed formal release appeared after lock acquisition.",
         call. = FALSE)
  }
  stage <- tempfile(
    pattern = paste0(".", release_name, ".stage_"), tmpdir = root
  )
  if (!dir.create(stage, recursive = FALSE, showWarnings = FALSE)) {
    stop("Cannot create the same-volume formal staging directory.",
         call. = FALSE)
  }
  stage <- normalizePath(stage, winslash = "/", mustWork = TRUE)
  if (!startsWith(paste0(stage, "/"), paste0(root, "/"))) {
    stop("Formal staging escaped the release root.", call. = FALSE)
  }
  committed_and_verified <- FALSE
  on.exit({
    if (dir.exists(stage)) unlink(stage, recursive = TRUE, force = FALSE)
    if (!committed_and_verified && dir.exists(final)) {
      rollback <- tempfile(
        pattern = paste0(".", release_name, ".rollback_"), tmpdir = root
      )
      if (file.rename(final, rollback)) {
        unlink(rollback, recursive = TRUE, force = FALSE)
      } else {
        unlink(final, recursive = TRUE, force = FALSE)
      }
    }
  }, add = TRUE)
  build_stage(stage)
  verify_release(stage)
  if (fault == "before_commit") {
    stop("Injected pre-commit failure.", call. = FALSE)
  }
  if (!file.rename(stage, final)) {
    stop("Single-directory formal release commit failed.", call. = FALSE)
  }
  if (fault == "after_commit") {
    stop("Injected post-commit verification failure.", call. = FALSE)
  }
  verify_release(final)
  committed_and_verified <- TRUE
  normalizePath(final, winslash = "/", mustWork = TRUE)
}

.f6_rubin_recalculation <- function(per_imputation_beta, pooled_beta) {
  required_per <- c(
    "marker", "cluster_level", "imputation", "estimate", "variance"
  )
  required_pool <- c(
    "marker", "cluster_level", "imputations_m", "estimate",
    "within_variance", "between_variance", "total_variance"
  )
  if (!is.data.frame(per_imputation_beta) ||
      !all(required_per %in% names(per_imputation_beta)) ||
      !is.data.frame(pooled_beta) ||
      !all(required_pool %in% names(pooled_beta))) {
    stop("Rubin recalculation inputs lack required aggregate fields.",
         call. = FALSE)
  }
  group <- interaction(
    per_imputation_beta$marker,
    per_imputation_beta$cluster_level,
    drop = TRUE, lex.order = TRUE
  )
  manual <- do.call(rbind, lapply(split(per_imputation_beta, group), function(x) {
    m <- nrow(x)
    estimates <- as.numeric(x$estimate)
    variances <- as.numeric(x$variance)
    between <- stats::var(estimates)
    within <- mean(variances)
    data.frame(
      marker = as.character(x$marker[1L]),
      cluster_level = as.character(x$cluster_level[1L]),
      imputations_m_manual = m,
      estimate_manual = mean(estimates),
      within_variance_manual = within,
      between_variance_manual = between,
      total_variance_manual = within + (1 + 1 / m) * between,
      stringsAsFactors = FALSE
    )
  }))
  index <- match(
    paste(manual$marker, manual$cluster_level, sep = "\r"),
    paste(pooled_beta$marker, pooled_beta$cluster_level, sep = "\r")
  )
  if (anyNA(index) || anyDuplicated(index)) {
    stop("Pooled beta rows do not map one-to-one to manual Rubin groups.",
         call. = FALSE)
  }
  pooled <- pooled_beta[index, , drop = FALSE]
  output <- data.frame(
    phase = "formal",
    marker = manual$marker,
    cluster_level = manual$cluster_level,
    imputations_m_manual = manual$imputations_m_manual,
    imputations_m_reported = as.integer(pooled$imputations_m),
    estimate_abs_difference = abs(
      manual$estimate_manual - as.numeric(pooled$estimate)
    ),
    within_variance_abs_difference = abs(
      manual$within_variance_manual - as.numeric(pooled$within_variance)
    ),
    between_variance_abs_difference = abs(
      manual$between_variance_manual - as.numeric(pooled$between_variance)
    ),
    total_variance_abs_difference = abs(
      manual$total_variance_manual - as.numeric(pooled$total_variance)
    ),
    tolerance = 1e-10,
    stringsAsFactors = FALSE
  )
  output$all_components_match <-
    output$imputations_m_manual == output$imputations_m_reported &
    output$estimate_abs_difference <= output$tolerance &
    output$within_variance_abs_difference <= output$tolerance &
    output$between_variance_abs_difference <= output$tolerance &
    output$total_variance_abs_difference <= output$tolerance
  output
}

.f6_postfit_gates <- function(evidence) {
  required <- c(
    "fit_diagnostics", "imputation_diagnostics",
    "imputation_missingness", "imputation_logged_events",
    "imputation_chain_summary", "imputation_chain_trace",
    "source_reconciliation", "exposure_standardization",
    "community_mapping_contract", "source_qc",
    "state_mapping", "history_state_counts", "history_contract",
    "model_specification", "formula_specification",
    "structural_history_diagnostics", "observation_probabilities",
    "classified_observation_probabilities",
    "unclassified_observation_probabilities", "wave_weight_diagnostics",
    "weight_diagnostics", "per_imputation_beta", "pooled_beta",
    "rubin_recalculation", "retention_contract", "mi_design_contract",
    "factor_level_contract", "code_provenance", "api_contract",
    "privacy_contract", "manifest_contract", "runtime"
  )
  if (!is.list(evidence) || !all(required %in% names(evidence)) ||
      any(!vapply(evidence[required], is.data.frame, logical(1L)))) {
    stop("Formal post-fit evidence bundle is incomplete.", call. = FALSE)
  }
  x <- evidence
  markers <- .f6_markers()
  marker_grid <- data.frame(marker = markers, stringsAsFactors = FALSE)
  mi_grid <- expand.grid(
    marker = markers, imputation = seq_len(30L),
    stringsAsFactors = FALSE
  )
  period_grid <- merge(
    mi_grid, data.frame(period_index = 1:2, stringsAsFactors = FALSE),
    by = NULL
  )
  observation_grid <- merge(
    period_grid,
    data.frame(
      probability_model = c("denominator", "numerator"),
      stringsAsFactors = FALSE
    ), by = NULL
  )
  model_grid <- observation_grid
  names(model_grid)[names(model_grid) == "probability_model"] <- "model"
  beta_grid <- merge(
    mi_grid,
    data.frame(
      cluster_level = c("community", "participant"),
      stringsAsFactors = FALSE
    ), by = NULL
  )
  pooled_grid <- merge(
    marker_grid,
    data.frame(
      cluster_level = c("community", "participant"),
      stringsAsFactors = FALSE
    ), by = NULL
  )
  state_grid <- merge(
    merge(
      marker_grid, data.frame(period_index = 1:2), by = NULL
    ),
    data.frame(state = c("N", "I", "D", "C", "M", "U")), by = NULL
  )
  history_grid <- merge(
    data.frame(marker = markers, period_index = 2L),
    data.frame(prior_visit_state = c(
      "observed_nonimpaired", "incident_impairment", "competing_death",
      "alive_score_observed_outcome_unclassifiable",
      "alive_cognition_unobserved", "unknown_or_lost"
    )), by = NULL
  )
  imputation_grid <- merge(
    marker_grid,
    data.frame(variable = .f6_imputation_variables()), by = NULL
  )

  fit_shape <- .f6_exact_grid(
    x$fit_diagnostics, c("marker", "imputation"), mi_grid
  )
  imputation_shape <- .f6_exact_grid(
    x$imputation_diagnostics, "marker", marker_grid
  )
  missingness_shape <- .f6_exact_grid(
    x$imputation_missingness, c("marker", "variable"), imputation_grid
  )
  factor_shape <- .f6_exact_grid(
    x$factor_level_contract, c("marker", "variable"), imputation_grid
  )
  mi_design_shape <- .f6_exact_grid(
    x$mi_design_contract, "marker", marker_grid
  )
  model_shape <- .f6_exact_grid(
    x$model_specification,
    c("marker", "imputation", "period_index", "model"), model_grid
  )
  formula_shape <- .f6_exact_grid(
    x$formula_specification, c("marker", "imputation"), mi_grid
  )
  structural_shape <- .f6_exact_grid(
    x$structural_history_diagnostics,
    c("marker", "imputation"), mi_grid
  )
  observation_shape <- .f6_exact_grid(
    x$observation_probabilities,
    c("marker", "imputation", "period_index", "probability_model"),
    observation_grid
  )
  classified_shape <- .f6_exact_grid(
    x$classified_observation_probabilities,
    c("marker", "imputation", "period_index"), period_grid
  )
  unclassified_shape <- .f6_exact_grid(
    x$unclassified_observation_probabilities,
    c("marker", "imputation", "period_index"), period_grid
  )
  wave_weight_shape <- .f6_exact_grid(
    x$wave_weight_diagnostics,
    c("marker", "imputation", "period_index"), period_grid
  )
  weight_shape <- .f6_exact_grid(
    x$weight_diagnostics, c("marker", "imputation"), mi_grid
  )
  beta_shape <- .f6_exact_grid(
    x$per_imputation_beta,
    c("marker", "imputation", "cluster_level"), beta_grid
  )
  pooled_shape <- .f6_exact_grid(
    x$pooled_beta, c("marker", "cluster_level"), pooled_grid
  )
  rubin_shape <- .f6_exact_grid(
    x$rubin_recalculation, c("marker", "cluster_level"), pooled_grid
  )
  source_shape <- .f6_exact_grid(x$source_qc, "marker", marker_grid)
  reconciliation_shape <- .f6_exact_grid(
    x$source_reconciliation, "marker", marker_grid
  )
  standardization_shape <- .f6_exact_grid(
    x$exposure_standardization, "marker", marker_grid
  )
  mapping_shape <- .f6_exact_grid(
    x$community_mapping_contract, "marker", marker_grid
  )
  state_shape <- .f6_exact_grid(
    x$state_mapping, c("marker", "period_index", "state"), state_grid
  )
  history_shape <- .f6_exact_grid(
    x$history_state_counts,
    c("marker", "period_index", "prior_visit_state"), history_grid
  )
  retention_shape <- .f6_exact_grid(
    x$retention_contract, "marker", marker_grid
  )

  fit_count_pass <- fit_shape
  target_counts_match <- FALSE
  if (imputation_shape && missingness_shape &&
      .f6_has_columns(
        x$imputation_diagnostics, c("targets_n", "active_targets_n")
      ) && .f6_has_columns(x$imputation_missingness, "missing_before_n")) {
    target_n <- vapply(markers, function(marker) {
      sum(x$imputation_missingness$marker == marker)
    }, integer(1L))
    active_n <- vapply(markers, function(marker) {
      sum(
        x$imputation_missingness$marker == marker &
          as.numeric(x$imputation_missingness$missing_before_n) > 0
      )
    }, integer(1L))
    index <- match(markers, x$imputation_diagnostics$marker)
    target_counts_match <-
      all(as.integer(x$imputation_diagnostics$targets_n[index]) == target_n) &&
      all(as.integer(
        x$imputation_diagnostics$active_targets_n[index]
      ) == active_n)
  }
  mi_spec_pass <- imputation_shape && missingness_shape && factor_shape &&
    mi_design_shape && target_counts_match &&
    all(as.integer(x$imputation_diagnostics$imputations_n) == 30L) &&
    all(as.integer(x$imputation_diagnostics$iterations_n) == 20L)
  logged_event_schema <- .f6_has_columns(
    x$imputation_logged_events,
    c("marker", "target_variable", "method", "affected_variable", "n")
  )
  zero_events_pass <- imputation_shape && logged_event_schema &&
    all(as.integer(x$imputation_diagnostics$logged_events_n) == 0L) &&
    nrow(x$imputation_logged_events) == 0L
  completed_pass <- imputation_shape && .f6_all_true(
    x$imputation_diagnostics$completed_without_missing_targets %in% TRUE
  ) && all(as.numeric(
    x$imputation_diagnostics$residual_missing_target_cells_n
  ) == 0)
  observed_pass <- imputation_shape && .f6_all_true(
    x$imputation_diagnostics$observed_values_unchanged %in% TRUE
  )
  chain_pass <- FALSE
  active_missingness <- data.frame()
  if (missingness_shape && .f6_has_columns(
    x$imputation_missingness, c("missing_before_n", "variable")
  )) {
    active_missingness <- x$imputation_missingness[
      as.numeric(x$imputation_missingness$missing_before_n) > 0,
      c("marker", "variable", "missing_before_n"), drop = FALSE
    ]
  }
  chain_summary_shape <- .f6_nonempty_unique(
    x$imputation_chain_summary, c("marker", "variable"),
    c(
      "iterations_n", "chains_n", "missing_before_n",
      "chain_assessment_available", "all_chain_statistics_finite"
    )
  ) && nrow(active_missingness) > 0L &&
    .f6_same_keys(
      x$imputation_chain_summary, active_missingness,
      c("marker", "variable")
    )
  if (chain_summary_shape) {
    active_index <- match(
      .f6_key(x$imputation_chain_summary, c("marker", "variable")),
      .f6_key(active_missingness, c("marker", "variable"))
    )
    trace_grid <- merge(
      x$imputation_chain_summary[c("marker", "variable")],
      expand.grid(iteration = seq_len(20L), chain = seq_len(30L)),
      by = NULL
    )
    trace_shape <- .f6_exact_grid(
      x$imputation_chain_trace,
      c("marker", "variable", "iteration", "chain"), trace_grid
    ) && .f6_has_columns(
      x$imputation_chain_trace, c("chain_mean", "chain_variance")
    )
    assessable <- x$imputation_chain_summary$chain_assessment_available %in% TRUE
    assessable_by_marker <- vapply(markers, function(marker) {
      any(
        x$imputation_chain_summary$marker == marker & assessable
      )
    }, logical(1L))
    trace_assessable <- assessable[match(
      .f6_key(x$imputation_chain_trace, c("marker", "variable")),
      .f6_key(x$imputation_chain_summary, c("marker", "variable"))
    )]
    trace_finite <- trace_shape && all(
      !trace_assessable |
        (is.finite(as.numeric(x$imputation_chain_trace$chain_mean)) &
           is.finite(as.numeric(x$imputation_chain_trace$chain_variance)))
    )
    chain_pass <- trace_shape && all(assessable_by_marker) &&
      all(as.integer(x$imputation_chain_summary$iterations_n) == 20L) &&
      all(as.integer(x$imputation_chain_summary$chains_n) == 30L) &&
      all(as.numeric(x$imputation_chain_summary$missing_before_n) ==
            as.numeric(active_missingness$missing_before_n[active_index])) &&
      all(
        !assessable |
          x$imputation_chain_summary$all_chain_statistics_finite %in% TRUE
      ) && trace_finite
  }
  standardization_numeric_pass <- standardization_shape &&
    .f6_has_columns(
      x$exposure_standardization,
      c(
        "rederived_reference_n", "frozen_reference_population_n",
        "frozen_reference_observed_n", "rederived_center",
        "frozen_center", "center_abs_difference", "rederived_sd",
        "frozen_sd", "sd_abs_difference", "numeric_tolerance"
      )
    ) && all(is.finite(as.numeric(
      x$exposure_standardization$numeric_tolerance
    )) & as.numeric(x$exposure_standardization$numeric_tolerance) > 0) &&
    all(
      as.integer(x$exposure_standardization$rederived_reference_n) ==
        as.integer(
          x$exposure_standardization$frozen_reference_population_n
        )
    ) && all(
      as.integer(x$exposure_standardization$rederived_reference_n) ==
        as.integer(x$exposure_standardization$frozen_reference_observed_n)
    ) && all(
      abs(
        as.numeric(x$exposure_standardization$rederived_center) -
          as.numeric(x$exposure_standardization$frozen_center)
      ) == as.numeric(
        x$exposure_standardization$center_abs_difference
      )
    ) && all(
      abs(
        as.numeric(x$exposure_standardization$rederived_sd) -
          as.numeric(x$exposure_standardization$frozen_sd)
      ) == as.numeric(x$exposure_standardization$sd_abs_difference)
    ) && all(
      as.numeric(x$exposure_standardization$center_abs_difference) <=
        as.numeric(x$exposure_standardization$numeric_tolerance)
    ) && all(
      as.numeric(x$exposure_standardization$sd_abs_difference) <=
        as.numeric(x$exposure_standardization$numeric_tolerance)
    )
  source_reconciliation_counts_pass <- FALSE
  if (reconciliation_shape && source_shape && .f6_has_columns(
      x$source_reconciliation,
      c("current_B_event_participants_n", "person_period_rows_n")
    ) && .f6_has_columns(
      x$source_qc,
      c("B_event_participants_n", "B_event_person_period_rows_n")
    )) {
    source_index <- match(
      x$source_reconciliation$marker, x$source_qc$marker
    )
    source_reconciliation_counts_pass <- !anyNA(source_index) && all(
      as.numeric(
        x$source_reconciliation$current_B_event_participants_n
      ) == as.numeric(x$source_qc$B_event_participants_n[source_index])
    ) && all(
      as.numeric(x$source_reconciliation$person_period_rows_n) ==
        as.numeric(
          x$source_qc$B_event_person_period_rows_n[source_index]
        )
    )
  }
  reconciliation_pass <- reconciliation_shape && source_shape &&
    source_reconciliation_counts_pass &&
    standardization_numeric_pass &&
    all(x$source_reconciliation$period_keys_unique %in% TRUE) &&
    all(x$source_reconciliation$reconciles_with_existing_01 %in% TRUE) &&
    .f6_all_true(
      x$exposure_standardization$reference_n_matches %in% TRUE
    ) && .f6_all_true(
      x$exposure_standardization$center_matches %in% TRUE
    ) && .f6_all_true(
      x$exposure_standardization$sd_matches %in% TRUE
    ) && .f6_all_true(
      x$exposure_standardization$reconciles_with_existing_02 %in% TRUE
    )
  mapping_pass <- mapping_shape &&
    all(as.integer(x$community_mapping_contract$imputations_m) == 30L) &&
    all(x$community_mapping_contract$
          full_source_mapping_constant_within_each_mi %in% TRUE) &&
    all(x$community_mapping_contract$
          full_source_mapping_stable_across_mi %in% TRUE) &&
    all(x$community_mapping_contract$
          fitted_analysis_mapping_constant_within_each_mi %in% TRUE) &&
    all(x$community_mapping_contract$
          fitted_analysis_mapping_stable_across_mi %in% TRUE)
  if (mapping_pass && fit_shape && .f6_has_columns(
      x$fit_diagnostics, "fitted_communities_n"
    ) && .f6_has_columns(
      x$community_mapping_contract, "fitted_communities_n"
    )) {
    mapping_index <- match(
      x$fit_diagnostics$marker,
      x$community_mapping_contract$marker
    )
    mapping_pass <- !anyNA(mapping_index) && all(
      as.integer(x$fit_diagnostics$fitted_communities_n) ==
        as.integer(
          x$community_mapping_contract$fitted_communities_n[mapping_index]
        )
    )
  } else {
    mapping_pass <- FALSE
  }
  history_fields <- c(
    "prior_visit_state", "prior_cognition_filled",
    "prior_cognition_missing", "prior_source_any_response",
    "prior_proxy_excluded", "prior_process_issue",
    "prior_visit_month_years"
  )
  history_contract_shape <- .f6_exact_grid(
    x$history_contract, "history_field",
    data.frame(history_field = history_fields, stringsAsFactors = FALSE)
  )
  state_history_pass <- FALSE
  if (source_shape && state_shape && history_shape &&
      history_contract_shape &&
      .f6_has_columns(
        x$source_qc,
        c(
          "person_period_rows_n", "period_2018_rows_n",
          "period_2020_rows_n", "period_2_history_rows_n",
          "latest_history_source_wave", paste0(
            "state_", c("N", "I", "D", "C", "M", "U"), "_rows_n"
          )
        )
      ) && .f6_has_columns(
        x$state_mapping,
        c(
          "rows_n", "observation_model_eligible",
          "classification_observed", "multinomial_eligible"
        )
      ) &&
      .f6_has_columns(x$history_state_counts, "rows_n") &&
      .f6_has_columns(
        x$history_contract,
        c(
          "strictly_prior", "latest_source_wave",
          "persisted_at_participant_level"
        )
      )) {
    source_index <- match(markers, x$source_qc$marker)
    state_by_marker <- aggregate(
      as.numeric(x$state_mapping$rows_n),
      list(marker = x$state_mapping$marker), sum
    )
    state_by_period <- aggregate(
      as.numeric(x$state_mapping$rows_n),
      list(
        marker = x$state_mapping$marker,
        period_index = x$state_mapping$period_index
      ), sum
    )
    state_by_code <- aggregate(
      as.numeric(x$state_mapping$rows_n),
      list(marker = x$state_mapping$marker, state = x$state_mapping$state),
      sum
    )
    history_by_marker <- aggregate(
      as.numeric(x$history_state_counts$rows_n),
      list(marker = x$history_state_counts$marker), sum
    )
    state_marker_index <- match(markers, state_by_marker$marker)
    history_marker_index <- match(markers, history_by_marker$marker)
    period_1_index <- match(
      paste(markers, 1L, sep = "\r"),
      paste(state_by_period$marker, state_by_period$period_index, sep = "\r")
    )
    period_2_index <- match(
      paste(markers, 2L, sep = "\r"),
      paste(state_by_period$marker, state_by_period$period_index, sep = "\r")
    )
    state_code_reconciles <- all(vapply(
      c("N", "I", "D", "C", "M", "U"), function(state_value) {
        index <- match(
          paste(markers, state_value, sep = "\r"),
          paste(state_by_code$marker, state_by_code$state, sep = "\r")
        )
        all(!is.na(index)) && all(
          state_by_code$x[index] == as.numeric(
            x$source_qc[[paste0("state_", state_value, "_rows_n")]][
              source_index
            ]
          )
        )
      }, logical(1L)
    ))
    state_flags_exact <-
      all(x$state_mapping$observation_model_eligible ==
            (x$state_mapping$state != "D")) &&
      all(x$state_mapping$classification_observed ==
            (x$state_mapping$state %in% c("N", "I"))) &&
      all(x$state_mapping$multinomial_eligible ==
            (x$state_mapping$state %in% c("N", "I", "D")))
    state_history_pass <-
      !anyNA(c(
        source_index, state_marker_index, history_marker_index,
        period_1_index, period_2_index
      )) && all(is.finite(as.numeric(x$state_mapping$rows_n))) &&
      all(as.numeric(x$state_mapping$rows_n) >= 0) &&
      all(is.finite(as.numeric(x$history_state_counts$rows_n))) &&
      all(as.numeric(x$history_state_counts$rows_n) >= 0) &&
      state_code_reconciles && state_flags_exact &&
      all(
        as.numeric(x$source_qc$person_period_rows_n[source_index]) ==
          state_by_marker$x[state_marker_index]
      ) && all(
        as.numeric(x$source_qc$period_2018_rows_n[source_index]) ==
          state_by_period$x[period_1_index]
      ) && all(
        as.numeric(x$source_qc$period_2020_rows_n[source_index]) ==
          state_by_period$x[period_2_index]
      ) && all(
        as.numeric(x$source_qc$period_2_history_rows_n[source_index]) ==
          history_by_marker$x[history_marker_index]
      ) && all(
        as.integer(x$source_qc$latest_history_source_wave) == 2018L
      ) && .f6_all_true(x$history_contract$strictly_prior %in% TRUE) &&
      all(as.integer(x$history_contract$latest_source_wave) <= 2018L) &&
      .f6_all_false(x$history_contract$persisted_at_participant_level)
  }
  no_future_pass <- source_shape && model_shape && retention_shape &&
    all(!x$source_qc$current_or_future_predictors_used) &&
    all(!x$model_specification$current_or_future_predictors_used) &&
    all(x$model_specification$only_previsit_information) &&
    all(!x$retention_contract$current_or_future_predictors_used)
  redundancy_pass <- structural_shape &&
    all(as.integer(x$structural_history_diagnostics$period_index) == 2L) &&
    all(x$structural_history_diagnostics$redundancy_verified) &&
    all(as.numeric(x$structural_history_diagnostics$mismatch_n) == 0)
  weight_count_reconciles <- FALSE
  if (weight_shape && wave_weight_shape && .f6_has_columns(
      x$weight_diagnostics,
      c(
        "classified_N_I_rows_n", "competing_death_rows_n",
        "analysis_rows_n"
      )
    ) && .f6_has_columns(
      x$wave_weight_diagnostics,
      c("classified_N_I_rows_n", "competing_death_rows_n")
    )) {
    wave_sum <- aggregate(
      cbind(
        classified_N_I_rows_n = as.numeric(
          x$wave_weight_diagnostics$classified_N_I_rows_n
        ),
        competing_death_rows_n = as.numeric(
          x$wave_weight_diagnostics$competing_death_rows_n
        )
      ),
      list(
        marker = x$wave_weight_diagnostics$marker,
        imputation = x$wave_weight_diagnostics$imputation
      ), sum
    )
    weight_index <- match(
      .f6_key(wave_sum, c("marker", "imputation")),
      .f6_key(x$weight_diagnostics, c("marker", "imputation"))
    )
    weight_count_reconciles <- !anyNA(weight_index) && all(
      wave_sum$classified_N_I_rows_n == as.numeric(
        x$weight_diagnostics$classified_N_I_rows_n[weight_index]
      )
    ) && all(
      wave_sum$competing_death_rows_n == as.numeric(
        x$weight_diagnostics$competing_death_rows_n[weight_index]
      )
    ) && all(
      as.numeric(x$weight_diagnostics$analysis_rows_n[weight_index]) ==
        wave_sum$classified_N_I_rows_n + wave_sum$competing_death_rows_n
    )
  }
  no_path_pass <- model_shape && weight_shape && retention_shape &&
    weight_count_reconciles &&
    all(!x$model_specification$prior_visit_ratio_multiplied) &&
    all(!x$weight_diagnostics$prior_visit_ratio_multiplied) &&
    .f6_all_true(x$retention_contract$visit_specific_weight) &&
    .f6_all_false(x$retention_contract$prior_visit_ratio_multiplied)
  death_pass <- wave_weight_shape && retention_shape && .f6_all_true(
    x$wave_weight_diagnostics$all_death_weights_equal_one %in% TRUE
  ) && all(
    as.numeric(x$wave_weight_diagnostics$death_weight_fixed_value) == 1
  ) && .f6_all_true(
    x$retention_contract$death_excluded_from_observation_model
  ) && .f6_all_true(
    x$retention_contract$death_retained_in_multinomial
  ) && .f6_all_true(x$retention_contract$death_weight_fixed_at_one)
  semantic_pass <- retention_shape &&
    all(x$retention_contract$observation_model_states == "N|I|C|M|U") &&
    all(x$retention_contract$classified_states == "N|I") &&
    all(x$retention_contract$alive_unclassified_states == "C|M") &&
    all(x$retention_contract$vital_status_unresolved_states == "U") &&
    all(x$retention_contract$
          unclassified_or_vital_status_unresolved_states == "C|M|U")
  classified_count_reconciles <- FALSE
  unclassified_count_reconciles <- FALSE
  if (observation_shape && classified_shape && unclassified_shape &&
      wave_weight_shape && .f6_has_columns(
        x$observation_probabilities, c("risk_set_n", "classified_n")
      ) && .f6_has_columns(
        x$classified_observation_probabilities,
        "classified_N_I_rows_n"
      ) && .f6_has_columns(
        x$unclassified_observation_probabilities, "rows_n"
      ) && .f6_has_columns(
        x$wave_weight_diagnostics, "classified_N_I_rows_n"
      )) {
    denominator <- x$observation_probabilities[
      x$observation_probabilities$probability_model == "denominator",
      , drop = FALSE
    ]
    key_columns <- c("marker", "imputation", "period_index")
    classified_index <- match(
      .f6_key(denominator, key_columns),
      .f6_key(x$classified_observation_probabilities, key_columns)
    )
    unclassified_index <- match(
      .f6_key(denominator, key_columns),
      .f6_key(x$unclassified_observation_probabilities, key_columns)
    )
    wave_index <- match(
      .f6_key(denominator, key_columns),
      .f6_key(x$wave_weight_diagnostics, key_columns)
    )
    classified_count_reconciles <-
      !anyNA(c(classified_index, wave_index)) && all(
        as.numeric(denominator$classified_n) == as.numeric(
          x$classified_observation_probabilities$
            classified_N_I_rows_n[classified_index]
        )
      ) && all(
        as.numeric(denominator$classified_n) == as.numeric(
          x$wave_weight_diagnostics$classified_N_I_rows_n[wave_index]
        )
      )
    unclassified_count_reconciles <- !anyNA(unclassified_index) && all(
      as.numeric(denominator$risk_set_n) -
        as.numeric(denominator$classified_n) == as.numeric(
          x$unclassified_observation_probabilities$rows_n[
            unclassified_index
          ]
        )
    )
  }
  probability_pass <- observation_shape && model_shape && formula_shape &&
    .f6_period_wave_exact(x$observation_probabilities) &&
    .f6_period_wave_exact(x$model_specification) &&
    all(x$observation_probabilities$converged %in% TRUE) &&
    all(as.numeric(x$observation_probabilities$warnings_n) == 0) &&
    all(as.numeric(x$observation_probabilities$design_rank) ==
          as.numeric(x$observation_probabilities$fitted_coefficients_n)) &&
    all(as.numeric(x$observation_probabilities$probability_min) > 0) &&
    all(as.numeric(x$observation_probabilities$probability_max) < 1)
  classified_table_pass <- classified_shape && wave_weight_shape &&
    classified_count_reconciles &&
    .f6_period_wave_exact(x$classified_observation_probabilities) &&
    .f6_period_wave_exact(x$wave_weight_diagnostics) &&
    .f6_same_keys(
      x$classified_observation_probabilities,
      x$wave_weight_diagnostics,
      c("marker", "imputation", "period_index")
    ) &&
    all(as.numeric(
      x$classified_observation_probabilities$probability_below_0_01_n
    ) == 0) &&
    all(as.numeric(
      x$classified_observation_probabilities$probability_min
    ) > 0) &&
    all(as.numeric(
      x$classified_observation_probabilities$probability_max
    ) < 1)
  unclassified_disclosure_pass <- unclassified_shape &&
    unclassified_count_reconciles &&
    .f6_period_wave_exact(x$unclassified_observation_probabilities) &&
    .f6_all_true(
      x$unclassified_observation_probabilities$disclosure_only %in% TRUE
    ) && all(
      as.numeric(
        x$unclassified_observation_probabilities$
          alive_unclassified_C_M_rows_n
      ) + as.numeric(
        x$unclassified_observation_probabilities$
          vital_status_unresolved_U_rows_n
      ) == as.numeric(
        x$unclassified_observation_probabilities$rows_n
      )
    ) && all(is.finite(as.numeric(
      x$unclassified_observation_probabilities$probability_min
    ))) && all(is.finite(as.numeric(
      x$unclassified_observation_probabilities$probability_max
    )))
  weight_max_pass <- wave_weight_shape && all(
    as.numeric(x$wave_weight_diagnostics$final_classified_weight_max) <= 10
  )
  ess_ratio <- as.numeric(
    x$wave_weight_diagnostics$final_effective_sample_size
  ) / as.numeric(x$wave_weight_diagnostics$classified_N_I_rows_n)
  ess_pass <- wave_weight_shape && length(ess_ratio) == 120L &&
    all(is.finite(ess_ratio) & ess_ratio >= 0.50)
  beta <- x$per_imputation_beta
  community_beta <- beta[beta$cluster_level == "community", , drop = FALSE]
  participant_beta <- beta[
    beta$cluster_level == "participant", , drop = FALSE
  ]
  participant_index <- match(
    paste(community_beta$marker, community_beta$imputation, sep = "\r"),
    paste(participant_beta$marker, participant_beta$imputation, sep = "\r")
  )
  beta_pass <- beta_shape &&
    nrow(community_beta) == 60L && nrow(participant_beta) == 60L &&
    !anyNA(participant_index) &&
    all(is.finite(as.numeric(beta$estimate))) &&
    all(is.finite(as.numeric(beta$variance)) & as.numeric(beta$variance) > 0) &&
    all(abs(
      as.numeric(community_beta$estimate) -
        as.numeric(participant_beta$estimate[participant_index])
    ) <= 1e-12)
  fit_weight_reconciles <- FALSE
  if (fit_shape && weight_shape && .f6_has_columns(
      x$fit_diagnostics,
      c(
        "fitted_rows_n", "outcome_N_n", "outcome_I_n", "outcome_D_n",
        "community_cluster_HC1_computed",
        "participant_cluster_HC1_sensitivity_computed"
      )
    ) && .f6_has_columns(
      x$weight_diagnostics,
      c(
        "analysis_rows_n", "classified_N_I_rows_n",
        "competing_death_rows_n"
      )
    )) {
    weight_index <- match(
      .f6_key(x$fit_diagnostics, c("marker", "imputation")),
      .f6_key(x$weight_diagnostics, c("marker", "imputation"))
    )
    fit_weight_reconciles <- !anyNA(weight_index) && all(
      as.numeric(x$fit_diagnostics$fitted_rows_n) == as.numeric(
        x$weight_diagnostics$analysis_rows_n[weight_index]
      )
    ) && all(
      as.numeric(x$fit_diagnostics$outcome_N_n) +
        as.numeric(x$fit_diagnostics$outcome_I_n) == as.numeric(
          x$weight_diagnostics$classified_N_I_rows_n[weight_index]
        )
    ) && all(
      as.numeric(x$fit_diagnostics$outcome_D_n) == as.numeric(
        x$weight_diagnostics$competing_death_rows_n[weight_index]
      )
    )
  }
  fit_finite_pass <- fit_shape && fit_weight_reconciles &&
    all(as.integer(x$fit_diagnostics$convergence_code) == 0L) &&
    all(as.integer(x$fit_diagnostics$warnings_n) == 0L) &&
    all(x$fit_diagnostics$design_full_rank %in% TRUE) &&
    .f6_all_true(
      x$fit_diagnostics$community_cluster_HC1_computed %in% TRUE
    ) && .f6_all_true(
      x$fit_diagnostics$participant_cluster_HC1_sensitivity_computed %in%
        TRUE
    ) &&
    all(is.finite(as.numeric(x$fit_diagnostics$final_weight_min))) &&
    all(is.finite(as.numeric(x$fit_diagnostics$final_weight_max)))
  rubin_recheck_pass <- FALSE
  if (beta_shape && pooled_shape && rubin_shape) {
    fresh_rubin <- try(.f6_rubin_recalculation(
      x$per_imputation_beta, x$pooled_beta
    ), silent = TRUE)
    if (!inherits(fresh_rubin, "try-error")) {
      rubin_index <- match(
        .f6_key(fresh_rubin, c("marker", "cluster_level")),
        .f6_key(x$rubin_recalculation, c("marker", "cluster_level"))
      )
      compare_columns <- setdiff(
        names(fresh_rubin), c("phase", "marker", "cluster_level")
      )
      rubin_recheck_pass <- !anyNA(rubin_index) && isTRUE(all.equal(
        fresh_rubin[compare_columns],
        x$rubin_recalculation[rubin_index, compare_columns, drop = FALSE],
        tolerance = 0, check.attributes = FALSE
      ))
    }
  }
  rubin_pass <- rubin_shape && pooled_shape && rubin_recheck_pass &&
    all(x$rubin_recalculation$all_components_match %in% TRUE) &&
    all(as.integer(x$pooled_beta$imputations_m) == 30L)
  multiplicity_pass <- pooled_shape && retention_shape &&
    all(!x$pooled_beta$included_in_holm_family) &&
    all(!x$pooled_beta$risk_bootstrap_performed) &&
    all(!x$retention_contract$included_in_holm_family) &&
    all(!x$retention_contract$risk_bootstrap_performed)
  privacy_pass <- nrow(x$privacy_contract) == 1L &&
    all(x$privacy_contract$aggregate_outputs_only %in% TRUE) &&
    .f6_all_false(x$privacy_contract$participant_rows_written) &&
    .f6_all_false(x$privacy_contract$participant_ids_written) &&
    .f6_all_false(x$privacy_contract$participant_scores_written) &&
    .f6_all_false(x$privacy_contract$community_labels_written) &&
    .f6_all_false(x$privacy_contract$mapping_hash_written) &&
    all(x$privacy_contract$
          text_field_twelve_digit_token_scan_passed %in% TRUE) &&
    all(x$privacy_contract$
          numeric_field_identifier_header_scan_passed %in% TRUE) &&
    all(x$privacy_contract$numeric_field_role_scan_passed %in% TRUE)
  expected_provenance <- c(
    .f6_dependency_relative_files(), .f6_reconciliation_relative_files()
  )
  provenance_pass <- .f6_nonempty_unique(
    x$code_provenance, "relative_file",
    c("provenance_role", "sha256", "hash_verified_before_release")
  ) && nrow(x$code_provenance) == length(expected_provenance) &&
    setequal(x$code_provenance$relative_file, expected_provenance) &&
    all(x$code_provenance$provenance_role == ifelse(
      x$code_provenance$relative_file %in%
        .f6_reconciliation_relative_files(),
      "aggregate_reconciliation_input", "executable_dependency"
    )) &&
    all(grepl("^[0-9a-f]{64}$", x$code_provenance$sha256)) &&
    .f6_all_true(x$code_provenance$hash_verified_before_release)
  expected_api <- c(
    "prepare_event_retention_ipow", "estimate_event_retention_ipow",
    "fit_event_retention_ipow_multinomial",
    "pool_event_retention_ipow_beta_I", ".f6_postfit_gates",
    ".f6_transactional_directory_release", ".f6_write_exact_outputs"
  )
  api_pass <- .f6_nonempty_unique(x$api_contract, "function_name") &&
    nrow(x$api_contract) == length(expected_api) &&
    setequal(x$api_contract$function_name, expected_api)
  expected_runtime <- data.frame(
    phase = c(
      "formal build", "formal", "formal",
      "formal total through aggregation"
    ),
    marker = c("all", markers, "all"), stringsAsFactors = FALSE
  )
  runtime_pass <- .f6_exact_grid(
    x$runtime, c("phase", "marker"), expected_runtime
  ) && .f6_has_columns(
    x$runtime, c("imputations_m", "iterations_n", "elapsed_seconds")
  ) &&
    all(is.finite(as.numeric(x$runtime$elapsed_seconds)) &
          as.numeric(x$runtime$elapsed_seconds) >= 0)
  phase_tables <- setdiff(
    required, c("imputation_logged_events", "runtime")
  )
  phase_pass <- all(vapply(phase_tables, function(name) {
    .f6_has_columns(x[[name]], "phase") && nrow(x[[name]]) > 0L &&
      all(x[[name]]$phase == "formal")
  }, logical(1L))) && .f6_has_columns(x$imputation_logged_events, "phase")
  manifest_pass <- nrow(x$manifest_contract) == 1L &&
    all(x$manifest_contract$exact_manifest_declared %in% TRUE) &&
    all(x$manifest_contract$unexpected_artifacts_n == 0L) &&
    all(x$manifest_contract$missing_artifacts_n == 0L) &&
    all(as.integer(x$manifest_contract$expected_csv_artifacts_n) ==
          length(.f6_expected_output_keys())) &&
    all(as.integer(x$manifest_contract$expected_markdown_artifacts_n) == 1L) &&
    all(as.integer(x$manifest_contract$expected_manifest_artifacts_n) == 1L) &&
    all(as.integer(x$manifest_contract$expected_release_artifacts_n) ==
          length(.f6_expected_output_keys()) + 2L) &&
    all(x$manifest_contract$release_directory ==
          .f6_release_directory_name()) &&
    all(x$manifest_contract$flat_formal_files_written %in% FALSE) &&
    all(x$manifest_contract$single_directory_rename_commit %in% TRUE) &&
    all(x$manifest_contract$exclusive_namespace_lock %in% TRUE) &&
    provenance_pass && api_pass && runtime_pass && phase_pass
  weight_max_observed <- as.numeric(
    x$wave_weight_diagnostics$final_classified_weight_max
  )
  weight_max_observed <- if (length(weight_max_observed) &&
      any(is.finite(weight_max_observed))) {
    max(weight_max_observed[is.finite(weight_max_observed)])
  } else NA_real_
  ess_min_observed <- if (length(ess_ratio) && any(is.finite(ess_ratio))) {
    min(ess_ratio[is.finite(ess_ratio)])
  } else NA_real_
  rbind(
    .f6_gate("exactly 60 marker-imputation fits", fit_count_pass,
             nrow(x$fit_diagnostics), 60L),
    .f6_gate("locked formal MI is m=30 and maxit=20", mi_spec_pass,
             paste(x$imputation_diagnostics$imputations_n,
                   x$imputation_diagnostics$iterations_n, collapse = "|"),
             "30/20 for both markers"),
    .f6_gate("MICE logged events equal zero", zero_events_pass,
             sum(as.numeric(x$imputation_diagnostics$logged_events_n)), 0L),
    .f6_gate("residual target missingness equals zero", completed_pass,
             completed_pass, TRUE),
    .f6_gate("observed covariate values unchanged", observed_pass,
             observed_pass, TRUE),
    .f6_gate("all assessable MI chain statistics finite", chain_pass,
             chain_pass, TRUE),
    .f6_gate(
      "01/02 source reconciliation, exposure scaling, and period keys",
      reconciliation_pass,
             reconciliation_pass, TRUE),
    .f6_gate("community mapping stable within and across MI", mapping_pass,
             mapping_pass, TRUE),
    .f6_gate("state and strictly prior history row accounting",
             state_history_pass, state_history_pass, TRUE),
    .f6_gate("no current or future predictor leakage", no_future_pass,
             no_future_pass, TRUE),
    .f6_gate("prior-process redundancy verified", redundancy_pass,
             redundancy_pass, TRUE),
    .f6_gate("visit-specific weights are not path products", no_path_pass,
             no_path_pass, TRUE),
    .f6_gate("all competing-death weights equal one", death_pass,
             death_pass, TRUE),
    .f6_gate("C/M versus U state semantics are exact", semantic_pass,
             semantic_pass, TRUE),
    .f6_gate("observation GLMs full-rank, converged, finite, warning-free",
             probability_pass, probability_pass, TRUE),
    .f6_gate("classified N/I probabilities below 0.01 equal zero",
             classified_table_pass,
             sum(as.numeric(
               x$classified_observation_probabilities$
                 probability_below_0_01_n
             )), 0L),
    .f6_gate("unclassified and unresolved extremes disclosed separately",
             unclassified_disclosure_pass,
             nrow(x$unclassified_observation_probabilities), 120L,
             role = "disclosure_presence_gate"),
    .f6_gate("final classified weight maximum at most 10", weight_max_pass,
             weight_max_observed, "<=10"),
    .f6_gate("visit-specific classified ESS fraction at least 0.50",
             ess_pass, ess_min_observed, ">=0.50"),
    .f6_gate("60 community and 60 participant beta rows share points",
             beta_pass, nrow(beta), "120 rows; paired points exact"),
    .f6_gate("all weighted multinomial fits finite and warning-free",
             fit_finite_pass, fit_finite_pass, TRUE),
    .f6_gate("independent Rubin components reproduce pooled output",
             rubin_pass, rubin_pass, TRUE),
    .f6_gate("retention sensitivity excluded from Holm and bootstrap",
             multiplicity_pass, multiplicity_pass, TRUE),
    .f6_gate("aggregate privacy contract", privacy_pass,
             privacy_pass, TRUE),
    .f6_gate("exact output manifest contract", manifest_pass,
             manifest_pass, TRUE)
  )
}

.f6_make_mock_evidence <- function() {
  markers <- .f6_markers()
  marker_grid <- data.frame(marker = markers, stringsAsFactors = FALSE)
  grid <- expand.grid(
    marker = markers, imputation = seq_len(30L),
    stringsAsFactors = FALSE
  )
  period_grid <- merge(
    grid, data.frame(period_index = 1:2, stringsAsFactors = FALSE),
    by = NULL
  )
  period_grid$scheduled_end_wave <- ifelse(
    period_grid$period_index == 1L, 2018L, 2020L
  )
  model_grid <- merge(
    period_grid,
    data.frame(
      probability_model = c("denominator", "numerator"),
      stringsAsFactors = FALSE
    ), by = NULL
  )
  fit <- transform(
    grid, convergence_code = 0L, warnings_n = 0L,
    design_full_rank = TRUE, final_weight_min = 0.6,
    final_weight_max = 4.0, community_cluster_HC1_computed = TRUE,
    participant_cluster_HC1_sensitivity_computed = TRUE,
    fitted_rows_n = 2100L, outcome_N_n = 1800L,
    outcome_I_n = 200L, outcome_D_n = 100L
  )
  fit$fitted_communities_n <- ifelse(
    fit$marker == "CHG-WC", 150L, 148L
  )

  target_grid <- merge(
    marker_grid, data.frame(variable = .f6_imputation_variables()), by = NULL
  )
  active <- list(
    "CHG-WC" = c(
      "adl_any_limitation", "alcohol", "cesd10", "diabetes",
      "heart_problems", "hypertension", "sex", "stroke"
    ),
    "CHG-CVAI" = c(
      "adl_any_limitation", "alcohol", "cesd10", "diabetes",
      "heart_problems", "hypertension", "stroke"
    )
  )
  target_grid$missing_before_n <- vapply(seq_len(nrow(target_grid)), function(i) {
    if (target_grid$variable[i] %in% active[[target_grid$marker[i]]]) 25L else 0L
  }, integer(1L))
  target_grid$records_n <- 2500L
  target_grid$method <- ifelse(target_grid$missing_before_n > 0, "pmm", "")
  imputation <- data.frame(
    marker = markers, imputations_n = 30L, iterations_n = 20L,
    targets_n = length(.f6_imputation_variables()),
    active_targets_n = vapply(active[markers], length, integer(1L)),
    logged_events_n = 0L,
    residual_missing_target_cells_n = 0L,
    completed_without_missing_targets = TRUE,
    observed_values_unchanged = TRUE,
    stringsAsFactors = FALSE
  )
  chain <- target_grid[target_grid$missing_before_n > 0, c(
    "marker", "variable", "missing_before_n"
  )]
  chain$iterations_n <- 20L
  chain$chains_n <- 30L
  chain$chain_assessment_available <- TRUE
  chain$all_chain_statistics_finite <- TRUE
  chain_trace <- merge(
    chain[c("marker", "variable")],
    expand.grid(iteration = seq_len(20L), chain = seq_len(30L)),
    by = NULL
  )
  chain_trace$chain_mean <- 0.1
  chain_trace$chain_variance <- 0.01

  reconciliation <- data.frame(
    marker = markers,
    current_B_event_participants_n = c(2377L, 2339L),
    person_period_rows_n = c(4398L, 4330L),
    period_keys_unique = TRUE,
    reconciles_with_existing_01 = TRUE,
    stringsAsFactors = FALSE
  )
  standardization <- data.frame(
    marker = markers,
    exposure_column = c("chg_wc_twa", "chg_cvai_twa"),
    reference_population = "Cohort B landmark",
    membership_flag = "b_landmark_eligible",
    rederived_reference_n = c(2895L, 2843L),
    frozen_reference_population_n = c(2895L, 2843L),
    frozen_reference_observed_n = c(2895L, 2843L),
    rederived_center = c(453.842201066378, 520.739951714261),
    frozen_center = c(453.842201066378, 520.739951714261),
    center_abs_difference = 0,
    rederived_sd = c(75.7874024224653, 242.852825811864),
    frozen_sd = c(75.7874024224653, 242.852825811864),
    sd_abs_difference = 0, numeric_tolerance = 1e-10,
    reference_n_matches = TRUE, center_matches = TRUE,
    sd_matches = TRUE, reconciles_with_existing_02 = TRUE,
    stringsAsFactors = FALSE
  )
  mapping <- data.frame(
    marker = markers,
    imputations_m = 30L,
    full_source_mapping_constant_within_each_mi = TRUE,
    full_source_mapping_stable_across_mi = TRUE,
    fitted_analysis_mapping_constant_within_each_mi = TRUE,
    fitted_analysis_mapping_stable_across_mi = TRUE,
    fitted_communities_n = c(150L, 148L),
    stringsAsFactors = FALSE
  )

  state <- merge(
    merge(marker_grid, data.frame(period_index = 1:2), by = NULL),
    data.frame(state = c("N", "I", "D", "C", "M", "U")), by = NULL
  )
  state_count <- list(
    "CHG-WC.1" = c(N = 1800L, I = 200L, D = 156L, C = 100L, M = 70L, U = 51L),
    "CHG-WC.2" = c(N = 1600L, I = 100L, D = 80L, C = 100L, M = 70L, U = 71L),
    "CHG-CVAI.1" = c(N = 1750L, I = 200L, D = 148L, C = 100L, M = 80L, U = 61L),
    "CHG-CVAI.2" = c(N = 1550L, I = 100L, D = 70L, C = 100L, M = 80L, U = 91L)
  )
  state$rows_n <- vapply(seq_len(nrow(state)), function(i) {
    state_count[[paste(state$marker[i], state$period_index[i], sep = ".")]][
      state$state[i]
    ]
  }, integer(1L))
  state$observation_model_eligible <- state$state != "D"
  state$classification_observed <- state$state %in% c("N", "I")
  state$multinomial_eligible <- state$state %in% c("N", "I", "D")
  source <- data.frame(
    marker = markers,
    B_event_participants_n = c(2377L, 2339L),
    B_event_person_period_rows_n = c(4398L, 4330L),
    person_period_rows_n = c(4398L, 4330L),
    period_2018_rows_n = c(2377L, 2339L),
    period_2020_rows_n = c(2021L, 1991L),
    period_2_history_rows_n = c(2021L, 1991L),
    latest_history_source_wave = 2018L,
    current_or_future_predictors_used = FALSE,
    stringsAsFactors = FALSE
  )
  for (state_value in c("N", "I", "D", "C", "M", "U")) {
    source[[paste0("state_", state_value, "_rows_n")]] <- vapply(
      markers, function(marker) sum(
        state$rows_n[state$marker == marker & state$state == state_value]
      ), integer(1L)
    )
  }
  prior_states <- c(
    "observed_nonimpaired", "incident_impairment", "competing_death",
    "alive_score_observed_outcome_unclassifiable",
    "alive_cognition_unobserved", "unknown_or_lost"
  )
  history <- merge(
    data.frame(marker = markers, period_index = 2L),
    data.frame(prior_visit_state = prior_states), by = NULL
  )
  history_count <- list(
    "CHG-WC" = c(1600L, 0L, 0L, 200L, 150L, 71L),
    "CHG-CVAI" = c(1550L, 0L, 0L, 200L, 150L, 91L)
  )
  history$rows_n <- vapply(seq_len(nrow(history)), function(i) {
    history_count[[history$marker[i]]][
      match(history$prior_visit_state[i], prior_states)
    ]
  }, integer(1L))
  history$history_source_wave <- 2018L
  history_contract <- data.frame(
    history_field = c(
      "prior_visit_state", "prior_cognition_filled",
      "prior_cognition_missing", "prior_source_any_response",
      "prior_proxy_excluded", "prior_process_issue",
      "prior_visit_month_years"
    ),
    strictly_prior = TRUE, latest_source_wave = 2018L,
    persisted_at_participant_level = FALSE,
    stringsAsFactors = FALSE
  )

  specification <- model_grid
  names(specification)[names(specification) == "probability_model"] <- "model"
  specification$current_or_future_predictors_used <- FALSE
  specification$only_previsit_information <- TRUE
  specification$prior_visit_ratio_multiplied <- FALSE
  structural <- transform(
    grid, period_index = 2L, redundancy_verified = TRUE, mismatch_n = 0L
  )
  probability <- transform(
    model_grid, converged = TRUE, warnings_n = 0L,
    design_rank = 20L, fitted_coefficients_n = 20L,
    risk_set_n = 1150L, classified_n = 1000L,
    probability_min = 0.05, probability_max = 0.95
  )
  classified <- transform(
    period_grid, classified_N_I_rows_n = 1000L,
    probability_below_0_01_n = 0L,
    probability_min = 0.10, probability_max = 0.92
  )
  unclassified <- transform(
    period_grid, rows_n = 150L,
    alive_unclassified_C_M_rows_n = 100L,
    vital_status_unresolved_U_rows_n = 50L,
    probability_below_0_01_n = 4L,
    probability_min = 1e-7, probability_max = 0.90,
    disclosure_only = TRUE
  )
  wave_weight <- transform(
    period_grid, classified_N_I_rows_n = 1000L,
    competing_death_rows_n = 50L,
    final_effective_sample_size = 800,
    final_classified_weight_max = 4,
    death_weight_fixed_value = 1,
    all_death_weights_equal_one = TRUE
  )
  weight <- transform(
    grid, classified_N_I_rows_n = 2000L,
    competing_death_rows_n = 100L, analysis_rows_n = 2100L,
    prior_visit_ratio_multiplied = FALSE
  )
  formula <- transform(
    grid, outcome_model = "weighted multinomial N/I/D; N reference",
    formula = "state ~ exposure", target = "beta_I"
  )
  community <- transform(
    grid, cluster_level = "community",
    estimate = 0.05 + imputation / 10000, variance = 0.005
  )
  participant <- transform(
    grid, cluster_level = "participant",
    estimate = 0.05 + imputation / 10000, variance = 0.0045
  )
  beta <- rbind(community, participant)
  beta <- beta[, c(
    "marker", "imputation", "cluster_level", "estimate", "variance"
  )]
  pooled_rows <- lapply(split(
    beta, interaction(beta$marker, beta$cluster_level, drop = TRUE)
  ), function(d) {
    m <- nrow(d)
    between <- stats::var(d$estimate)
    within <- mean(d$variance)
    data.frame(
      marker = d$marker[1L], cluster_level = d$cluster_level[1L],
      imputations_m = m, estimate = mean(d$estimate),
      within_variance = within, between_variance = between,
      total_variance = within + (1 + 1 / m) * between,
      included_in_holm_family = FALSE,
      risk_bootstrap_performed = FALSE,
      stringsAsFactors = FALSE
    )
  })
  pooled <- do.call(rbind, pooled_rows)
  retention <- data.frame(
    marker = markers, observation_model_states = "N|I|C|M|U",
    classified_states = "N|I", alive_unclassified_states = "C|M",
    vital_status_unresolved_states = "U",
    unclassified_or_vital_status_unresolved_states = "C|M|U",
    death_excluded_from_observation_model = TRUE,
    death_retained_in_multinomial = TRUE,
    death_weight_fixed_at_one = TRUE,
    visit_specific_weight = TRUE,
    prior_visit_ratio_multiplied = FALSE,
    current_or_future_predictors_used = FALSE,
    included_in_holm_family = FALSE,
    risk_bootstrap_performed = FALSE,
    stringsAsFactors = FALSE
  )
  mi_design <- data.frame(
    marker = markers, design_version = "strict", stringsAsFactors = FALSE
  )
  factor_contract <- transform(
    target_grid[c("marker", "variable")],
    storage_type = "locked", frozen_levels = "locked"
  )
  provenance_files <- c(
    .f6_dependency_relative_files(), .f6_reconciliation_relative_files()
  )
  provenance <- data.frame(
    relative_file = provenance_files,
    provenance_role = ifelse(
      provenance_files %in% .f6_reconciliation_relative_files(),
      "aggregate_reconciliation_input", "executable_dependency"
    ),
    sha256 = strrep("a", 64L),
    hash_verified_before_release = TRUE,
    stringsAsFactors = FALSE
  )
  api <- data.frame(
    function_name = c(
      "prepare_event_retention_ipow", "estimate_event_retention_ipow",
      "fit_event_retention_ipow_multinomial",
      "pool_event_retention_ipow_beta_I", ".f6_postfit_gates",
      ".f6_transactional_directory_release", ".f6_write_exact_outputs"
    ),
    driver_role = "locked formal API", stringsAsFactors = FALSE
  )
  privacy <- data.frame(
    aggregate_outputs_only = TRUE,
    participant_rows_written = FALSE,
    participant_ids_written = FALSE,
    participant_scores_written = FALSE,
    community_labels_written = FALSE,
    mapping_hash_written = FALSE,
    text_field_twelve_digit_token_scan_passed = TRUE,
    numeric_field_identifier_header_scan_passed = TRUE,
    numeric_field_role_scan_passed = TRUE,
    stringsAsFactors = FALSE
  )
  manifest <- data.frame(
    exact_manifest_declared = TRUE,
    unexpected_artifacts_n = 0L, missing_artifacts_n = 0L,
    expected_csv_artifacts_n = length(.f6_expected_output_keys()),
    expected_markdown_artifacts_n = 1L,
    expected_manifest_artifacts_n = 1L,
    expected_release_artifacts_n =
      length(.f6_expected_output_keys()) + 2L,
    release_directory = .f6_release_directory_name(),
    flat_formal_files_written = FALSE,
    single_directory_rename_commit = TRUE,
    exclusive_namespace_lock = TRUE,
    stringsAsFactors = FALSE
  )
  runtime <- data.frame(
    phase = c(
      "formal build", "formal", "formal",
      "formal total through aggregation"
    ),
    marker = c("all", markers, "all"),
    imputations_m = c(NA_integer_, 30L, 30L, 30L),
    iterations_n = c(NA_integer_, 20L, 20L, 20L),
    elapsed_seconds = c(5, 10, 10, 25),
    stringsAsFactors = FALSE
  )
  evidence <- list(
    fit_diagnostics = fit,
    imputation_diagnostics = imputation,
    imputation_missingness = target_grid,
    imputation_logged_events = data.frame(
      marker = character(), target_variable = character(),
      method = character(), affected_variable = character(),
      n = integer(), stringsAsFactors = FALSE
    ),
    imputation_chain_summary = chain,
    imputation_chain_trace = chain_trace,
    source_reconciliation = reconciliation,
    exposure_standardization = standardization,
    community_mapping_contract = mapping,
    source_qc = source,
    state_mapping = state,
    history_state_counts = history,
    history_contract = history_contract,
    model_specification = specification,
    formula_specification = formula,
    structural_history_diagnostics = structural,
    observation_probabilities = probability,
    classified_observation_probabilities = classified,
    unclassified_observation_probabilities = unclassified,
    wave_weight_diagnostics = wave_weight,
    weight_diagnostics = weight,
    per_imputation_beta = beta,
    pooled_beta = pooled,
    retention_contract = retention,
    mi_design_contract = mi_design,
    factor_level_contract = factor_contract,
    code_provenance = provenance,
    api_contract = api,
    privacy_contract = privacy,
    manifest_contract = manifest,
    runtime = runtime
  )
  evidence <- lapply(evidence, .f6_add_metadata)
  evidence$runtime <- runtime
  evidence$rubin_recalculation <- .f6_rubin_recalculation(
    evidence$per_imputation_beta, evidence$pooled_beta
  )
  evidence
}

.f6_run_mock_gate_tests <- function() {
  base <- .f6_make_mock_evidence()
  base_gates <- .f6_postfit_gates(base)
  tests <- list()
  add_test <- function(
      name, test_class, passed, expected, target_gate = "") {
    tests[[length(tests) + 1L]] <<- data.frame(
      test = name, test_class = test_class, target_gate = target_gate,
      status = if (isTRUE(passed)) "passed" else "failed",
      expected = expected, stringsAsFactors = FALSE
    )
  }
  add_test(
    "valid_mock_passes_every_formal_gate", "baseline",
    nrow(base_gates) == 25L && all(base_gates$status == "passed") &&
      setequal(base_gates$gate, .f6_locked_postfit_gate_names()),
    "all 25 locked gates pass"
  )

  diagnostic_gates <- base_gates
  diagnostic_failed_names <- .f6_locked_postfit_gate_names()[c(7L, 18L)]
  diagnostic_failed_index <- match(
    diagnostic_failed_names, diagnostic_gates$gate
  )
  diagnostic_gates$status[diagnostic_failed_index] <- "failed"
  diagnostic_gates$observed[diagnostic_failed_index] <- c(
    "OBSERVED_SENTINEL_ONE_NOT_FOR_CONSOLE",
    "OBSERVED_SENTINEL_TWO_NOT_FOR_CONSOLE"
  )
  diagnostic_gates$expected[diagnostic_failed_index] <- c(
    "EXPECTED_SENTINEL_ONE_NOT_FOR_CONSOLE",
    "EXPECTED_SENTINEL_TWO_NOT_FOR_CONSOLE"
  )
  diagnostic_message <- .f6_postfit_failure_message(diagnostic_gates)
  expected_diagnostic_message <- paste0(
    "Locked formal post-fit gate failure count=2; failed gates=",
    paste(diagnostic_failed_names, collapse = " | "), "."
  )
  nonfailed_gate_names <- setdiff(
    .f6_locked_postfit_gate_names(), diagnostic_failed_names
  )
  add_test(
    "postfit_failure_message_reports_only_constant_names_and_count",
    "diagnostic_acceptance",
    identical(diagnostic_message, expected_diagnostic_message) &&
      all(vapply(
        diagnostic_failed_names, grepl, logical(1L),
        x = diagnostic_message, fixed = TRUE
      )) &&
      all(!vapply(
        nonfailed_gate_names, grepl, logical(1L),
        x = diagnostic_message, fixed = TRUE
      )) &&
      !grepl("OBSERVED_SENTINEL", diagnostic_message, fixed = TRUE) &&
      !grepl("EXPECTED_SENTINEL", diagnostic_message, fixed = TRUE),
    "only the two fixed failed gate names and failure count are reported"
  )
  untrusted_gate_name <- "UNTRUSTED_DYNAMIC_GATE_TEXT_NOT_FOR_CONSOLE"
  invalid_diagnostic_gates <- base_gates
  invalid_diagnostic_gates$gate[1L] <- untrusted_gate_name
  invalid_diagnostic_message <- tryCatch(
    {
      .f6_postfit_failure_message(invalid_diagnostic_gates)
      "NO_ERROR"
    },
    error = function(condition) conditionMessage(condition)
  )
  add_test(
    "postfit_failure_message_rejects_untrusted_gate_text_without_echo",
    "diagnostic_rejection",
    identical(
      invalid_diagnostic_message,
      "Post-fit diagnostic gate registry is invalid."
    ) && !grepl(
      untrusted_gate_name, invalid_diagnostic_message, fixed = TRUE
    ),
    "unrecognized gate text is rejected with a constant non-echoing error"
  )

  history_domain <- .f6_locked_prior_visit_state_domain()
  sparse_history_counts <- data.frame(
    marker = rep("CHG-WC", 4L), period_index = rep(2L, 4L),
    history_source_wave = rep(2018L, 4L),
    prior_visit_state = history_domain[c(1L, 4L, 5L, 6L)],
    rows_n = c(1600L, 200L, 150L, 71L),
    stringsAsFactors = FALSE
  )
  completed_history_counts <- .f6_complete_history_state_counts(
    sparse_history_counts, "CHG-WC"
  )
  expected_history_counts <- c(1600, 0, 0, 200, 150, 71)
  add_test(
    "history_state_completion_zero_fills_only_structural_absorbing_states",
    "history_completion_acceptance",
    nrow(completed_history_counts) == 6L &&
      identical(
        as.character(completed_history_counts$prior_visit_state),
        history_domain
      ) &&
      identical(
        as.numeric(completed_history_counts$rows_n),
        expected_history_counts
      ) &&
      sum(completed_history_counts$rows_n) ==
        sum(sparse_history_counts$rows_n) &&
      identical(
        .f6_complete_history_state_counts(
          completed_history_counts, "CHG-WC"
        ),
        completed_history_counts
      ),
    paste(
      "four observed period-2 states are preserved, I/D are zero-filled,",
      "the total is unchanged, and completion is idempotent"
    )
  )
  history_rejects <- function(data) {
    inherits(try(
      .f6_complete_history_state_counts(data, "CHG-WC"), silent = TRUE
    ), "try-error")
  }
  history_adversaries <- list(
    duplicate_key = function(x) rbind(x, x[1L, , drop = FALSE]),
    unexpected_state = function(x) {
      x$prior_visit_state[1L] <- "unexpected_state"
      x
    },
    marker_mismatch = function(x) {
      x$marker[1L] <- "CHG-CVAI"
      x
    },
    negative_count = function(x) {
      x$rows_n[1L] <- -1
      x
    },
    infinite_count = function(x) {
      x$rows_n[1L] <- Inf
      x
    },
    missing_count = function(x) {
      x$rows_n[1L] <- NA_real_
      x
    },
    wrong_period = function(x) {
      x$period_index[1L] <- 1L
      x
    },
    wrong_history_wave = function(x) {
      x$history_source_wave[1L] <- 2020L
      x
    },
    missing_required_observed_state = function(x) {
      x$prior_visit_state[1L] <- "incident_impairment"
      x$rows_n[1L] <- 0
      x
    },
    positive_absorbing_count = function(x) {
      rbind(x, data.frame(
        marker = "CHG-WC", period_index = 2L,
        history_source_wave = 2018L,
        prior_visit_state = "incident_impairment", rows_n = 1,
        stringsAsFactors = FALSE
      ))
    },
    unexpected_column = function(x) {
      x$unexpected <- FALSE
      x
    },
    fractional_count = function(x) {
      x$rows_n[1L] <- 0.5
      x
    }
  )
  for (adversary_name in names(history_adversaries)) {
    adversarial_history <- history_adversaries[[adversary_name]](
      sparse_history_counts
    )
    add_test(
      paste0("history_state_completion_rejects_", adversary_name),
      "history_completion_rejection",
      history_rejects(adversarial_history),
      "invalid history-state aggregate input is rejected fail closed"
    )
  }

  root_probe_parent <- tempfile(pattern = "f6_project_root_test_")
  root_probe <- file.path(root_probe_parent, "project")
  other_root <- file.path(root_probe_parent, "other_project")
  dir.create(
    file.path(root_probe, "analysis", "output"),
    recursive = TRUE, showWarnings = FALSE
  )
  dir.create(
    file.path(root_probe, "analysis", "R"),
    recursive = TRUE, showWarnings = FALSE
  )
  dir.create(other_root, recursive = TRUE, showWarnings = FALSE)
  root_probe_script <- file.path(
    root_probe, "analysis", "06_event_retention_ipow_formal.R"
  )
  root_probe_created <- file.create(root_probe_script)
  rooted_relative_files <- c(
    "analysis/R/mock_module.R",
    "analysis/output/01_final_cohort_flow.csv",
    "analysis/output/02_frozen_exposure_cutpoints.csv"
  )
  rooted_paths <- file.path(root_probe, rooted_relative_files)
  rooted_paths_created <- all(file.create(rooted_paths))
  identity_result <- try(
    .f6_resolve_project_root(
      root_probe_script, file.path(root_probe, ".")
    ),
    silent = TRUE
  )
  root_probe_normalized <- normalizePath(
    root_probe, winslash = "/", mustWork = TRUE
  )
  identity_layout <- if (inherits(identity_result, "try-error")) {
    identity_result
  } else {
    try(.f6_assert_project_layout(
      identity_result, identity_result,
      file.path(identity_result, "analysis"),
      file.path(identity_result, "analysis", "output")
    ), silent = TRUE)
  }
  identity_paths <- if (inherits(identity_result, "try-error")) {
    identity_result
  } else {
    try(.f6_assert_project_paths(
      identity_result, rooted_paths, rooted_relative_files,
      must_work = TRUE
    ), silent = TRUE)
  }
  mismatch_result <- try(
    .f6_resolve_project_root(root_probe_script, other_root),
    silent = TRUE
  )
  unlink(root_probe_parent, recursive = TRUE, force = FALSE)
  add_test(
    "project_root_normalized_identity_is_accepted", "root_acceptance",
    isTRUE(root_probe_created) && isTRUE(rooted_paths_created) &&
      !inherits(identity_result, "try-error") &&
      identical(
        identity_result, root_probe_normalized
      ) && !inherits(identity_layout, "try-error") &&
      !inherits(identity_paths, "try-error"),
    paste(
      "a normalized temp-root identity plus exact module, 01/02, and",
      "output paths are accepted"
    )
  )
  add_test(
    "project_root_normalized_mismatch_is_rejected", "root_rejection",
    inherits(mismatch_result, "try-error"),
    "a normalized nonidentical temp root is rejected before config loading"
  )

  gate_probe <- function(name, target_gate, mutate) {
    x <- mutate(base)
    result <- try(.f6_postfit_gates(x), silent = TRUE)
    failed <- if (inherits(result, "try-error")) {
      character()
    } else {
      result$gate[result$status == "failed"]
    }
    add_test(
      name, "gate_rejection",
      !inherits(result, "try-error") && target_gate %in% failed,
      "the named gate rejects the mutation", target_gate
    )
  }
  gate_probes <- list(
    list(
      "reject_fit_cardinality",
      "exactly 60 marker-imputation fits",
      function(x) {
        x$fit_diagnostics <- x$fit_diagnostics[-1L, , drop = FALSE]
        x
      }
    ),
    list(
      "reject_formal_mi_specification",
      "locked formal MI is m=30 and maxit=20",
      function(x) {
        x$imputation_diagnostics$imputations_n[1L] <- 29L
        x
      }
    ),
    list(
      "reject_mice_logged_event",
      "MICE logged events equal zero",
      function(x) {
        x$imputation_diagnostics$logged_events_n[1L] <- 1L
        x$imputation_logged_events <- .f6_add_metadata(data.frame(
          marker = "CHG-WC", target_variable = "cesd10",
          method = "pmm", affected_variable = "cesd10", n = 1L,
          stringsAsFactors = FALSE
        ))
        x
      }
    ),
    list(
      "reject_residual_missingness",
      "residual target missingness equals zero",
      function(x) {
        x$imputation_diagnostics$residual_missing_target_cells_n[1L] <- 1L
        x
      }
    ),
    list(
      "reject_changed_observed_value",
      "observed covariate values unchanged",
      function(x) {
        x$imputation_diagnostics$observed_values_unchanged[1L] <- FALSE
        x
      }
    ),
    list(
      "reject_nonfinite_assessable_chain",
      "all assessable MI chain statistics finite",
      function(x) {
        x$imputation_chain_summary$all_chain_statistics_finite[1L] <- FALSE
        x
      }
    ),
    list(
      "reject_01_02_reconciliation_drift",
      "01/02 source reconciliation, exposure scaling, and period keys",
      function(x) {
        x$exposure_standardization$reconciles_with_existing_02[1L] <- FALSE
        x
      }
    ),
    list(
      "reject_community_mapping_drift",
      "community mapping stable within and across MI",
      function(x) {
        x$community_mapping_contract$
          full_source_mapping_stable_across_mi[1L] <- FALSE
        x
      }
    ),
    list(
      "reject_state_history_mismatch",
      "state and strictly prior history row accounting",
      function(x) {
        x$history_state_counts$rows_n[1L] <-
          x$history_state_counts$rows_n[1L] + 1L
        x
      }
    ),
    list(
      "reject_future_predictor",
      "no current or future predictor leakage",
      function(x) {
        x$model_specification$current_or_future_predictors_used[1L] <- TRUE
        x
      }
    ),
    list(
      "reject_redundancy_failure",
      "prior-process redundancy verified",
      function(x) {
        x$structural_history_diagnostics$mismatch_n[1L] <- 1L
        x
      }
    ),
    list(
      "reject_path_product",
      "visit-specific weights are not path products",
      function(x) {
        x$weight_diagnostics$prior_visit_ratio_multiplied[1L] <- TRUE
        x
      }
    ),
    list(
      "reject_nonunit_death_weight",
      "all competing-death weights equal one",
      function(x) {
        x$wave_weight_diagnostics$death_weight_fixed_value[1L] <- 2
        x
      }
    ),
    list(
      "reject_wrong_U_semantics",
      "C/M versus U state semantics are exact",
      function(x) {
        x$retention_contract$alive_unclassified_states[1L] <- "C|M|U"
        x
      }
    ),
    list(
      "reject_observation_glm_warning",
      "observation GLMs full-rank, converged, finite, warning-free",
      function(x) {
        x$observation_probabilities$warnings_n[1L] <- 1L
        x
      }
    ),
    list(
      "reject_classified_probability_below_threshold",
      "classified N/I probabilities below 0.01 equal zero",
      function(x) {
        x$classified_observation_probabilities$
          probability_below_0_01_n[1L] <- 1L
        x
      }
    ),
    list(
      "reject_missing_unclassified_disclosure",
      "unclassified and unresolved extremes disclosed separately",
      function(x) {
        x$unclassified_observation_probabilities$disclosure_only[1L] <- FALSE
        x
      }
    ),
    list(
      "reject_weight_above_10",
      "final classified weight maximum at most 10",
      function(x) {
        x$wave_weight_diagnostics$final_classified_weight_max[1L] <- 10.01
        x
      }
    ),
    list(
      "reject_ess_fraction_below_half",
      "visit-specific classified ESS fraction at least 0.50",
      function(x) {
        x$wave_weight_diagnostics$final_effective_sample_size[1L] <- 499
        x
      }
    ),
    list(
      "reject_cluster_point_mismatch",
      "60 community and 60 participant beta rows share points",
      function(x) {
        i <- which(
          x$per_imputation_beta$cluster_level == "participant"
        )[1L]
        x$per_imputation_beta$estimate[i] <-
          x$per_imputation_beta$estimate[i] + 0.01
        x
      }
    ),
    list(
      "reject_weighted_fit_failure",
      "all weighted multinomial fits finite and warning-free",
      function(x) {
        x$fit_diagnostics$convergence_code[1L] <- 1L
        x
      }
    ),
    list(
      "reject_rubin_mismatch",
      "independent Rubin components reproduce pooled output",
      function(x) {
        x$rubin_recalculation$all_components_match[1L] <- FALSE
        x
      }
    ),
    list(
      "reject_Holm_membership",
      "retention sensitivity excluded from Holm and bootstrap",
      function(x) {
        x$pooled_beta$included_in_holm_family[1L] <- TRUE
        x
      }
    ),
    list(
      "reject_privacy_contract_failure",
      "aggregate privacy contract",
      function(x) {
        x$privacy_contract$numeric_field_role_scan_passed[1L] <- FALSE
        x
      }
    ),
    list(
      "reject_manifest_or_provenance_drift",
      "exact output manifest contract",
      function(x) {
        x$code_provenance$hash_verified_before_release[1L] <- FALSE
        x
      }
    )
  )
  for (probe in gate_probes) {
    gate_probe(probe[[1L]], probe[[2L]], probe[[3L]])
  }
  add_test(
    "gate_rejection_registry_covers_every_gate_once", "acceptance",
    length(gate_probes) == 25L &&
      setequal(
        vapply(gate_probes, `[[`, character(1L), 2L),
        base_gates$gate
      ),
    "25 probes map one-to-one to the 25 locked gates"
  )

  extreme <- base
  extreme$unclassified_observation_probabilities$probability_min[1L] <- 1e-12
  add_test(
    "accept_unclassified_extreme_as_disclosure_only", "acceptance",
    all(.f6_postfit_gates(extreme)$status == "passed"),
    "all gates pass because the extreme is disclosure-only"
  )
  add_test(
    "accept_exact_empty_logged_event_schema", "acceptance",
    nrow(base$imputation_logged_events) == 0L &&
      all(.f6_postfit_gates(base)$status == "passed"),
    "zero events are explicit rather than vacuous"
  )

  nonempty_tables <- setdiff(names(base), "imputation_logged_events")
  for (table_name in nonempty_tables) {
    x <- base
    x[[table_name]] <- x[[table_name]][0, , drop = FALSE]
    result <- try(.f6_postfit_gates(x), silent = TRUE)
    rejected <- inherits(result, "try-error") ||
      any(result$status == "failed")
    add_test(
      paste0("reject_empty_", table_name), "empty_frame_rejection",
      rejected, "empty evidence cannot pass post-fit gates"
    )
  }

  privacy_rejects <- function(data) {
    inherits(try(
      .f6_assert_aggregate_privacy(data, "synthetic_privacy"),
      silent = TRUE
    ), "try-error")
  }
  privacy_headers <- c(
    "participant_key", "person_identifier", "respondent_code",
    "household_key", "community_code", "cluster_label", "psu_id"
  )
  for (header in privacy_headers) {
    data <- data.frame(value = 123456789012)
    names(data) <- header
    add_test(
      paste0("privacy_rejects_", header), "privacy_rejection",
      privacy_rejects(data),
      "identifier-pattern numeric header is rejected"
    )
  }
  add_test(
    "privacy_rejects_text_field_12_digit_token", "privacy_rejection",
    privacy_rejects(data.frame(aggregate_value = "123456789012")),
    "12-digit text token is rejected"
  )
  add_test(
    "privacy_rejects_identifier_field_role", "privacy_rejection",
    privacy_rejects(data.frame(
      field_role = "identifier_or_cluster_key", aggregate_value = 1
    )),
    "identifier-bearing field role is rejected"
  )
  add_test(
    "privacy_allows_numeric_shape_under_safe_aggregate_field", "acceptance",
    !privacy_rejects(data.frame(aggregate_value = 123456789012)),
    "numeric shape alone is not an ID assertion"
  )
  add_test(
    "privacy_allows_explicit_aggregate_identifier_flag", "acceptance",
    !privacy_rejects(data.frame(participant_ids_written = FALSE)),
    "explicit aggregate privacy flag is allowlisted"
  )
  add_test(
    "privacy_rejects_allowlisted_flag_value_misuse", "privacy_rejection",
    privacy_rejects(data.frame(
      participant_ids_written = 123456789012
    )),
    "allowlisted identifier flags must be logical FALSE"
  )
  duplicated_safe_aliases <- data.frame(
    participant_ids_written = FALSE,
    ParticipantIDsWritten = 123456789012,
    check.names = FALSE
  )
  add_test(
    "privacy_rejects_duplicated_normalized_safe_header_alias",
    "privacy_rejection",
    anyDuplicated(.f6_normalize_header(names(duplicated_safe_aliases))) > 0L &&
      privacy_rejects(duplicated_safe_aliases),
    paste(
      "participant_ids_written plus numeric ParticipantIDsWritten is",
      "rejected before allowlist value inspection"
    )
  )
  true_sha256_digest <- paste0(
    "0caf56b00743efab36e31a9775dcfe99",
    "34fc0e9666a3c927e5ce661336300211"
  )
  add_test(
    "privacy_allows_exact_sha256_digest_with_12_digit_run", "acceptance",
    nchar(true_sha256_digest) == 64L &&
      grepl("^[[:xdigit:]]{64}$", true_sha256_digest, perl = TRUE) &&
      !privacy_rejects(data.frame(sha256 = true_sha256_digest)),
    "only an exact 64-hex value in the exact sha256 field is exempt"
  )
  add_test(
    "privacy_rejects_sha256_shaped_digest_in_other_text_field",
    "privacy_rejection",
    privacy_rejects(data.frame(aggregate_value = true_sha256_digest)),
    "the same 12-digit-bearing digest is not exempt in another field"
  )
  add_test(
    "privacy_rejects_malformed_sha256_with_12_digit_run",
    "privacy_rejection",
    privacy_rejects(data.frame(
      sha256 = paste0(true_sha256_digest, "g")
    )),
    "a non-64-hex sha256 value retains the 12-digit-token rejection"
  )
  add_test(
    "privacy_rejects_manifest_self_hash_sentinel_in_output_validator",
    "privacy_rejection",
    privacy_rejects(data.frame(sha256 = "self_hash_not_applicable")),
    "the output validator does not allow the manifest-only self-hash sentinel"
  )
  add_test(
    "privacy_rejects_numeric_sha256_field", "privacy_rejection",
    privacy_rejects(data.frame(sha256 = 123456789012)),
    "the exact sha256 field must be text containing 64 hexadecimal characters"
  )
  add_test(
    "privacy_rejects_na_only_sha256_field", "privacy_rejection",
    privacy_rejects(data.frame(sha256 = NA_character_)),
    "a missing sha256 value is not an exact 64-hex digest"
  )
  add_test(
    "privacy_rejects_valid_sha256_plus_na", "privacy_rejection",
    privacy_rejects(data.frame(
      sha256 = c(true_sha256_digest, NA_character_)
    )),
    "every sha256 value must be nonmissing and exactly 64-hex"
  )

  transaction_probe <- function(fault = "none", prelock = FALSE,
                                stale_stage = FALSE) {
    root <- tempfile(pattern = "f6_release_test_")
    dir.create(root, recursive = FALSE)
    on.exit(unlink(root, recursive = TRUE, force = FALSE), add = TRUE)
    release_name <- .f6_release_directory_name()
    lock <- file.path(root, paste0(".", release_name, ".namespace.lock"))
    if (prelock) dir.create(lock, recursive = FALSE)
    if (stale_stage) {
      dir.create(file.path(
        root, paste0(".", release_name, ".stage_stale")
      ), recursive = FALSE)
    }
    build <- function(stage) {
      writeLines("synthetic aggregate payload", file.path(stage, "payload.txt"))
    }
    verify <- function(directory) {
      files <- list.files(directory, all.files = FALSE, no.. = TRUE)
      if (!identical(files, "payload.txt") ||
          !identical(
            readLines(file.path(directory, "payload.txt"), warn = FALSE),
            "synthetic aggregate payload"
          )) stop("Synthetic release verification failed.", call. = FALSE)
      invisible(TRUE)
    }
    result <- try(.f6_transactional_directory_release(
      release_root = root, release_name = release_name,
      build_stage = build, verify_release = verify, fault = fault
    ), silent = TRUE)
    final <- file.path(root, release_name)
    hidden <- list.files(
      root,
      pattern = paste0(
        "^\\.", release_name, "\\.(stage|rollback)_"
      ),
      all.files = TRUE, no.. = TRUE
    )
    list(
      errored = inherits(result, "try-error"),
      final_exists = dir.exists(final),
      lock_exists = dir.exists(lock),
      hidden_n = length(hidden),
      payload_ok = dir.exists(final) &&
        file.exists(file.path(final, "payload.txt"))
    )
  }
  success <- transaction_probe()
  add_test(
    "transaction_single_directory_commit_succeeds",
    "transaction_acceptance",
    !success$errored && success$final_exists && success$payload_ok &&
      !success$lock_exists && success$hidden_n == 0L,
    "one completed directory remains after verified commit"
  )
  before <- transaction_probe(fault = "before_commit")
  add_test(
    "transaction_precommit_failure_rolls_back",
    "transaction_rejection",
    before$errored && !before$final_exists && !before$lock_exists &&
      before$hidden_n == 0L,
    "no release, lock, or stage survives precommit failure"
  )
  after <- transaction_probe(fault = "after_commit")
  add_test(
    "transaction_postcommit_failure_rolls_back",
    "transaction_rejection",
    after$errored && !after$final_exists && !after$lock_exists &&
      after$hidden_n == 0L,
    "postcommit verification failure atomically quarantines and removes release"
  )
  concurrent <- transaction_probe(prelock = TRUE)
  add_test(
    "transaction_concurrent_lock_is_rejected",
    "transaction_rejection",
    concurrent$errored && !concurrent$final_exists &&
      concurrent$lock_exists && concurrent$hidden_n == 0L,
    "an existing namespace lock prevents a second commit"
  )
  stale <- transaction_probe(stale_stage = TRUE)
  add_test(
    "transaction_stale_stage_is_rejected",
    "transaction_rejection",
    stale$errored && !stale$final_exists && !stale$lock_exists &&
      stale$hidden_n == 1L,
    "stale stage requires explicit audit and is not auto-deleted"
  )

  output <- do.call(rbind, tests)
  rownames(output) <- NULL
  output
}

script_path <- .f6_script_path()
script_project_root <- .f6_resolve_project_root(
  script_path, Sys.getenv("CHARLS_PROJECT_ROOT", unset = "")
)
Sys.setenv(CHARLS_PROJECT_ROOT = script_project_root)
project_root <- script_project_root
formal_requested <- .f6_binary_flag(
  "CHARLS_EVENT_RETENTION_FORMAL", "0"
)
synthetic_only <- .f6_binary_flag(
  "CHARLS_EVENT_RETENTION_FORMAL_SYNTHETIC_ONLY", "1"
)

# The helper self-test and formal gate adversaries are safe, aggregate-only,
# and read no real participant data.
.f6_retention_test_env <- new.env(parent = globalenv())
sys.source(
  file.path(project_root, "analysis", "R", "event_retention_ipow.R"),
  envir = .f6_retention_test_env
)
retention_self_test <- tryCatch({
  get(
    "run_event_retention_ipow_self_tests",
    envir = .f6_retention_test_env, inherits = FALSE
  )()
  TRUE
}, error = function(error) {
  message("Retention helper self-test failed: ", conditionMessage(error))
  FALSE
})
synthetic_preflight_tests <- .f6_run_mock_gate_tests()
if (!retention_self_test ||
    any(synthetic_preflight_tests$status != "passed")) {
  stop("Synthetic formal preflight failed; no real data were read.",
       call. = FALSE)
}

message(
  "Synthetic formal preflight passed: helper self-test plus ",
  nrow(synthetic_preflight_tests),
  " classified tests [",
  paste(
    names(table(synthetic_preflight_tests$test_class)),
    as.integer(table(synthetic_preflight_tests$test_class)),
    sep = "=", collapse = "; "
  ), "]."
)
if (!formal_requested || synthetic_only) {
  if (!formal_requested) {
    message(
      "Formal execution not requested. Set CHARLS_EVENT_RETENTION_FORMAL=1 ",
      "only after independent delta audit."
    )
  } else {
    message(
      "Formal request detected, but synthetic-only lock remains active. ",
      "No CHARLS release archive was read."
    )
  }
  quit(save = "no", status = 0L, runLast = FALSE)
}

# ---- Real formal branch below; not reached under default synthetic-only mode. ----

provenance_relative_files <- c(
  .f6_dependency_relative_files(), .f6_reconciliation_relative_files()
)
provenance_paths <- file.path(script_project_root, provenance_relative_files)
if (any(!file.exists(provenance_paths))) {
  stop("A formal executable dependency or aggregate reconciliation input is absent.",
       call. = FALSE)
}
.f6_assert_project_paths(
  script_project_root, provenance_paths, provenance_relative_files,
  must_work = TRUE
)
provenance_initial_sha256 <- vapply(
  provenance_paths, .f6_sha256, character(1L)
)
source(file.path(script_project_root, "analysis", "config.R"))
.f6_assert_project_layout(
  script_project_root, project_root, analysis_dir, output_dir
)
module_names <- c(
  "archive_io.R", "wave_maps.R", "exposure_scores.R",
  "cognition_scores.R", "cognitive_outcomes.R",
  "build_cognitive_outcomes.R", "followup_states.R",
  "covariate_harmonization.R", "build_exposure_panel.R",
  "build_cognition_panel.R", "build_followup_tracking.R",
  "build_covariate_panel.R", "cohort_helpers.R",
  "final_cohort_construction.R", "model_input_construction.R",
  "imputation_helpers.R", "primary_model_prep.R"
)
module_relative_files <- paste0("analysis/R/", module_names)
module_paths <- file.path(script_project_root, module_relative_files)
.f6_assert_project_paths(
  script_project_root, module_paths, module_relative_files,
  must_work = TRUE
)
reconciliation_paths <- file.path(
  output_dir, basename(.f6_reconciliation_relative_files())
)
.f6_assert_project_paths(
  script_project_root, reconciliation_paths,
  .f6_reconciliation_relative_files(), must_work = TRUE
)
for (module_path in module_paths) {
  source(module_path)
}

.f6_event_prep_env <- new.env(parent = globalenv())
sys.source(
  file.path(analysis_dir, "R", "event_model_prep.R"),
  envir = .f6_event_prep_env
)
.f6_retention_env <- new.env(parent = .f6_event_prep_env)
sys.source(
  file.path(analysis_dir, "R", "event_retention_ipow.R"),
  envir = .f6_retention_env
)
for (api in c(
  "prepare_b_event_imputation_frame",
  "attach_event_covariate_imputations"
)) {
  assign(api, get(api, envir = .f6_event_prep_env, inherits = FALSE),
         envir = globalenv())
}
for (api in c(
  "prepare_event_retention_ipow", "estimate_event_retention_ipow",
  "fit_event_retention_ipow_multinomial",
  "pool_event_retention_ipow_beta_I"
)) {
  assign(api, get(api, envir = .f6_retention_env, inherits = FALSE),
         envir = globalenv())
}

# Reuse only audited pure utility function definitions from the pilot driver;
# parsing function assignments does not execute its pilot or touch raw data.
pilot_driver_path <- normalizePath(
  file.path(analysis_dir, "06_event_retention_ipow_sensitivity.R"),
  winslash = "/", mustWork = TRUE
)
pilot_expression <- parse(file = pilot_driver_path)
pilot_utility_names <- c(
  ".p6_numeric", ".p6_logical", ".p6_require_columns", ".p6_key",
  ".p6_assert_unique", ".p6_wave_source", ".p6_lookup",
  ".p6_event_mi_design",
  ".p6_build_prior_history", ".p6_history_contract",
  ".p6_factor_contract"
)
.f6_pilot_utility_env <- new.env(parent = globalenv())
loaded_utility_names <- character()
for (expression in pilot_expression) {
  is_assignment <- is.call(expression) &&
    identical(expression[[1L]], as.name("<-")) && length(expression) >= 3L
  if (!is_assignment) next
  name <- as.character(expression[[2L]])
  is_function <- is.call(expression[[3L]]) &&
    identical(expression[[3L]][[1L]], as.name("function"))
  if (is_function && name %in% pilot_utility_names) {
    eval(expression, envir = .f6_pilot_utility_env)
    loaded_utility_names <- c(loaded_utility_names, name)
  }
}
if (!setequal(loaded_utility_names, pilot_utility_names)) {
  stop("The audited pilot utility API is incomplete.", call. = FALSE)
}
for (name in pilot_utility_names) {
  assign(
    name, get(name, envir = .f6_pilot_utility_env, inherits = FALSE),
    envir = globalenv()
  )
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
.f6_assert_empty_release_namespace(output_dir)

.f6_elapsed <- function(start) unname(proc.time()[["elapsed"]] - start)

.f6_probability_subset <- function(
    weighted, marker, imputation, subset = c("classified", "unclassified")) {
  subset <- match.arg(subset)
  protected <- if (subset == "classified") {
    weighted$protected_analysis_data
  } else {
    weighted$protected_weight_spine
  }
  rows <- lapply(1:2, function(visit) {
    selected <- protected$.erw_period == visit & if (subset == "classified") {
      protected$.erw_state %in% c("N", "I")
    } else {
      protected$.erw_state %in% c("C", "M", "U")
    }
    probability <- protected$.erw_denominator_p[selected]
    if (!length(probability) ||
        any(!is.finite(probability) | probability <= 0 | probability >= 1)) {
      stop("A retention probability subset is empty or invalid.",
           call. = FALSE)
    }
    q <- stats::quantile(
      probability, c(0, 0.01, 0.05, 0.5, 0.95, 0.99, 1),
      names = FALSE, type = 7
    )
    state <- protected$.erw_state[selected]
    data.frame(
      period_index = visit,
      scheduled_end_wave = ifelse(visit == 1L, 2018L, 2020L),
      rows_n = length(probability),
      classified_N_I_rows_n = if (subset == "classified") {
        length(probability)
      } else NA_integer_,
      alive_unclassified_C_M_rows_n = if (subset == "unclassified") {
        sum(state %in% c("C", "M"))
      } else NA_integer_,
      vital_status_unresolved_U_rows_n = if (subset == "unclassified") {
        sum(state == "U")
      } else NA_integer_,
      probability_min = q[1L], probability_p01 = q[2L],
      probability_p05 = q[3L], probability_median = q[4L],
      probability_p95 = q[5L], probability_p99 = q[6L],
      probability_max = q[7L],
      probability_below_0_01_n = sum(probability < 0.01),
      probability_above_0_99_n = sum(probability > 0.99),
      disclosure_only = subset == "unclassified",
      stringsAsFactors = FALSE
    )
  })
  .f6_add_metadata(do.call(rbind, rows), marker, imputation)
}

.f6_fit_marker <- function(
    marker, exposure_column, seed, membership, exposure_panel,
    cognition_panel, tracking_panel, b_event_person_period,
    frozen_exposure_cutpoints) {
  marker_started <- proc.time()[["elapsed"]]
  standardization <- derive_b_landmark_exposure_standardization(
    membership = membership, exposure_panel = exposure_panel,
    marker = marker, exposure_column = exposure_column
  )
  exposure_standardization <- .f6_add_metadata(
    .f6_reconcile_exposure_standardization(
      standardization = standardization,
      frozen_cutpoints = frozen_exposure_cutpoints,
      marker = marker, exposure_column = exposure_column
    ), marker
  )
  if (!all(exposure_standardization$reconciles_with_existing_02)) {
    stop("Re-derived formal exposure scaling fails 02 reconciliation.",
         call. = FALSE)
  }
  preparation <- prepare_b_event_imputation_frame(
    b_event_person_period = b_event_person_period,
    standardization = standardization, marker = marker
  )
  mi_design <- .p6_event_mi_design(preparation, marker)
  imputed <- run_locked_covariate_imputation(
    participant_data = mi_design$participant_data,
    impute_columns = preparation$impute_columns,
    predictor_columns = mi_design$predictor_columns,
    id_column = preparation$id_column,
    id_columns = preparation$id_columns,
    m = 30L, maxit = 20L, seed = seed,
    logged_events = "report",
    add_protected_missing_indicators =
      preparation$imputation_options$add_protected_missing_indicators,
    standardize_numeric_predictors =
      preparation$imputation_options$standardize_numeric_predictors,
    ridge = 1e-4
  )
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
      stop("Completed formal MI rows do not reproduce event participants.",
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

  fits <- vector("list", 30L)
  probability <- vector("list", 30L)
  classified_probability <- vector("list", 30L)
  unclassified_probability <- vector("list", 30L)
  wave_weight <- vector("list", 30L)
  weight <- vector("list", 30L)
  fit_diagnostic <- vector("list", 30L)
  model_specification <- vector("list", 30L)
  structural_history <- vector("list", 30L)
  per_imputation_beta <- vector("list", 30L)
  formula_specification <- vector("list", 30L)
  source_mapping_hash <- character(30L)
  analysis_mapping_hash <- character(30L)
  state_mapping <- NULL
  aggregate_flow <- NULL
  first_input_contract <- NULL
  for (i in seq_len(30L)) {
    prepared <- prepare_event_retention_ipow(
      data = completed[[i]], standardization = standardization,
      history_data = history$sidecar, marker_value = marker
    )
    weighted <- estimate_event_retention_ipow(
      prepared, truncate = c(0.01, 0.99)
    )
    fits[[i]] <- fit_event_retention_ipow_multinomial(
      weighted, participant_sensitivity = TRUE
    )
    probability[[i]] <- .f6_add_metadata(
      fits[[i]]$probability_diagnostics, marker, i
    )
    classified_probability[[i]] <- .f6_probability_subset(
      weighted, marker, i, "classified"
    )
    unclassified_probability[[i]] <- .f6_probability_subset(
      weighted, marker, i, "unclassified"
    )
    wave <- fits[[i]]$wave_weight_diagnostics
    wave$final_ess_over_classified_N_I <-
      wave$final_effective_sample_size / wave$classified_N_I_rows_n
    wave_weight[[i]] <- .f6_add_metadata(wave, marker, i)
    weight[[i]] <- .f6_add_metadata(
      fits[[i]]$weight_diagnostics, marker, i
    )
    fit_diagnostic[[i]] <- .f6_add_metadata(
      fits[[i]]$fit_diagnostics, marker, i
    )
    model_specification[[i]] <- .f6_add_metadata(
      fits[[i]]$model_specification, marker, i
    )
    structural_history[[i]] <- .f6_add_metadata(
      prepared$structural_history_diagnostics, marker, i
    )
    per_imputation_beta[[i]] <- .f6_add_metadata(rbind(
      fits[[i]]$primary_community_cluster_beta_I,
      fits[[i]]$participant_cluster_beta_I_sensitivity
    ), marker, i)
    formula_specification[[i]] <- data.frame(
      phase = "formal", marker = marker, imputation = i,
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
    source_mapping_hash[i] <-
      prepared$input_contract$participant_community_mapping_sha256
    analysis_mapping_hash[i] <-
      fits[[i]]$mi_core_contract$participant_community_mapping_sha256
    if (i == 1L) {
      state_mapping <- prepared$state_mapping_qc
      aggregate_flow <- prepared$aggregate_flow
      first_input_contract <- prepared$input_contract
    }
    rm(prepared, weighted)
    invisible(gc())
  }
  pooled <- pool_event_retention_ipow_beta_I(
    fits, include_participant_sensitivity = TRUE
  )
  pooled <- .f6_add_metadata(pooled, marker)
  bind <- function(x) {
    output <- do.call(rbind, x)
    rownames(output) <- NULL
    output
  }
  probability <- bind(probability)
  classified_probability <- bind(classified_probability)
  unclassified_probability <- bind(unclassified_probability)
  wave_weight <- bind(wave_weight)
  weight <- bind(weight)
  fit_diagnostic <- bind(fit_diagnostic)
  model_specification <- bind(model_specification)
  structural_history <- bind(structural_history)
  per_imputation_beta <- bind(per_imputation_beta)
  formula_specification <- bind(formula_specification)
  state_mapping <- .f6_add_metadata(state_mapping, marker)

  flow_extra <- aggregate_flow[, setdiff(
    names(aggregate_flow), c("marker", "input_rows_n", "participants_n")
  ), drop = FALSE]
  source_qc <- cbind(
    preparation$aggregate_qc,
    flow_extra,
    history$qc[setdiff(names(history$qc), "marker")],
    stringsAsFactors = FALSE
  )
  source_qc <- .f6_add_metadata(source_qc, marker)
  mapping_contract <- data.frame(
    phase = "formal", marker = marker, imputations_m = 30L,
    full_source_mapping_constant_within_each_mi = TRUE,
    full_source_mapping_stable_across_mi =
      length(unique(source_mapping_hash)) == 1L,
    full_source_participants_n = first_input_contract$participants_n,
    full_source_communities_n = first_input_contract$communities_n,
    full_source_participants_per_community_min_n =
      first_input_contract$participants_per_community_min_n,
    full_source_participants_per_community_max_n =
      first_input_contract$participants_per_community_max_n,
    fitted_analysis_mapping_constant_within_each_mi = TRUE,
    fitted_analysis_mapping_stable_across_mi =
      length(unique(analysis_mapping_hash)) == 1L,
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
    phase = "formal", marker = marker,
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
    stringsAsFactors = FALSE
  )
  residual_missing_target_cells_n <- sum(vapply(
    imputed$completed, function(data) {
      sum(vapply(
        data[preparation$impute_columns], function(value) sum(is.na(value)),
        integer(1L)
      ))
    }, integer(1L)
  ))
  imputation_diagnostics_source <- imputed$diagnostics
  imputation_diagnostics_source$residual_missing_target_cells_n <-
    residual_missing_target_cells_n
  imputation_diagnostics <- .f6_add_metadata(
    imputation_diagnostics_source, marker
  )
  imputation_missingness <- .f6_add_metadata(imputed$missingness, marker)
  imputation_chain_summary <- .f6_add_metadata(
    imputed$chain_summary, marker
  )
  imputation_chain_trace <- .f6_add_metadata(imputed$chain_trace, marker)
  imputation_logged_events <- .f6_add_metadata(
    imputed$logged_event_summary, marker
  )
  history_state_counts <- .f6_complete_history_state_counts(
    history$state_counts, marker
  )
  history$sidecar <- NULL
  runtime <- data.frame(
    phase = "formal", marker = marker, imputations_m = 30L,
    iterations_n = 20L, elapsed_seconds = .f6_elapsed(marker_started),
    stringsAsFactors = FALSE
  )
  list(
    exposure_standardization = exposure_standardization,
    source_qc = source_qc,
    history_state_counts = .f6_add_metadata(history_state_counts, marker),
    state_mapping = state_mapping,
    observation_probabilities = probability,
    classified_observation_probabilities = classified_probability,
    unclassified_observation_probabilities = unclassified_probability,
    wave_weight_diagnostics = wave_weight,
    weight_diagnostics = weight,
    per_imputation_beta = per_imputation_beta,
    pooled_beta = pooled,
    fit_diagnostics = fit_diagnostic,
    model_specification = model_specification,
    formula_specification = formula_specification,
    structural_history_diagnostics = structural_history,
    community_mapping_contract = mapping_contract,
    retention_contract = retention_contract,
    mi_design_contract = .f6_add_metadata(mi_design$contract, marker),
    factor_level_contract = .f6_add_metadata(
      .p6_factor_contract(preparation$factor_level_contract, marker), marker
    ),
    imputation_diagnostics = imputation_diagnostics,
    imputation_missingness = imputation_missingness,
    imputation_chain_summary = imputation_chain_summary,
    imputation_chain_trace = imputation_chain_trace,
    imputation_logged_events = imputation_logged_events,
    runtime = runtime
  )
}

.f6_write_exact_outputs <- function(outputs, report_lines) {
  expected_keys <- .f6_expected_output_keys()
  if (!setequal(names(outputs), expected_keys) ||
      any(!vapply(outputs, is.data.frame, logical(1L)))) {
    stop("Formal output objects do not match the exact manifest contract.",
         call. = FALSE)
  }
  release_name <- .f6_release_directory_name()
  existing_flat <- list.files(
    output_dir, pattern = "^06_formal_", all.files = FALSE,
    full.names = FALSE
  )
  if (length(existing_flat)) {
    stop("The completed or flat formal output namespace is not empty.",
         call. = FALSE)
  }
  canonicalize <- function(data) {
    keys <- intersect(
      c(
        "phase", "marker", "imputation", "period_index",
        "probability_model", "model", "cluster_level", "variable",
        "state", "prior_visit_state", "history_field", "function_name",
        "relative_file", "gate", "test"
      ), names(data)
    )
    if (nrow(data) > 1L && length(keys)) {
      index <- do.call(order, c(data[keys], list(na.last = TRUE)))
      data <- data[index, , drop = FALSE]
      rownames(data) <- NULL
    }
    data
  }
  outputs <- lapply(outputs, canonicalize)
  csv_files <- paste0("06_formal_", expected_keys, ".csv")
  report_file <- "06_formal_report.md"
  manifest_file <- "06_formal_manifest.csv"
  manifest_files <- c(csv_files, report_file, manifest_file)

  build_stage <- function(stage) {
    for (i in seq_along(expected_keys)) {
      utils::write.csv(
        outputs[[expected_keys[i]]], file.path(stage, csv_files[i]),
        row.names = FALSE, na = ""
      )
    }
    writeLines(
      report_lines, file.path(stage, report_file), useBytes = TRUE
    )
    manifest <- do.call(rbind, lapply(manifest_files, function(file) {
      path <- file.path(stage, file)
      self <- identical(file, manifest_file)
      is_csv <- grepl("[.]csv$", file)
      data.frame(
        artifact = file,
        artifact_type = if (is_csv) "csv" else "markdown",
        required = TRUE,
        rows_n = if (self || !is_csv) NA_integer_ else {
          nrow(utils::read.csv(path, stringsAsFactors = FALSE))
        },
        columns_n = if (self || !is_csv) NA_integer_ else {
          ncol(utils::read.csv(path, stringsAsFactors = FALSE))
        },
        bytes = if (self) NA_real_ else file.info(path)$size,
        sha256 = if (self) {
          "self_hash_not_applicable"
        } else {
          .f6_sha256(path)
        },
        stringsAsFactors = FALSE
      )
    }))
    utils::write.csv(
      manifest, file.path(stage, manifest_file),
      row.names = FALSE, na = ""
    )
    invisible(TRUE)
  }

  verify_release <- function(directory) {
    actual <- sort(list.files(
      directory, all.files = FALSE, no.. = TRUE, full.names = FALSE
    ))
    if (!identical(actual, sort(manifest_files))) {
      stop("Formal release tree does not exactly match its manifest.",
           call. = FALSE)
    }
    manifest <- utils::read.csv(
      file.path(directory, manifest_file), stringsAsFactors = FALSE
    )
    required_manifest_columns <- c(
      "artifact", "artifact_type", "required", "rows_n", "columns_n",
      "bytes", "sha256"
    )
    if (!all(required_manifest_columns %in% names(manifest)) ||
        nrow(manifest) != length(manifest_files) ||
        anyDuplicated(manifest$artifact) ||
        !setequal(manifest$artifact, manifest_files) ||
        any(!manifest$required)) {
      stop("Formal release manifest schema or artifact domain is invalid.",
           call. = FALSE)
    }
    for (file in setdiff(manifest_files, manifest_file)) {
      row <- manifest[manifest$artifact == file, , drop = FALSE]
      path <- file.path(directory, file)
      if (!identical(tolower(as.character(row$sha256)), .f6_sha256(path)) ||
          !isTRUE(all.equal(
            as.numeric(row$bytes), as.numeric(file.info(path)$size),
            tolerance = 0, check.attributes = FALSE
          ))) {
        stop("Formal release payload hash or byte count mismatch.",
             call. = FALSE)
      }
      if (grepl("[.]csv$", file)) {
        data <- utils::read.csv(path, stringsAsFactors = FALSE)
        if (nrow(data) != as.integer(row$rows_n) ||
            ncol(data) != as.integer(row$columns_n)) {
          stop("Formal release CSV dimensions do not match the manifest.",
               call. = FALSE)
        }
      }
    }
    self <- manifest[manifest$artifact == manifest_file, , drop = FALSE]
    if (nrow(self) != 1L ||
        self$sha256 != "self_hash_not_applicable") {
      stop("Formal manifest self-row contract is invalid.", call. = FALSE)
    }
    invisible(TRUE)
  }

  .f6_transactional_directory_release(
    release_root = output_dir, release_name = release_name,
    build_stage = build_stage, verify_release = verify_release,
    fault = "none"
  )
}

started_all <- proc.time()[["elapsed"]]
required_archives <- unique(unname(archive_paths[c(
  "wave2011_questionnaire", "wave2011_blood", "wave2013",
  "wave2015_questionnaire", "wave2015_blood", "wave2018", "wave2020"
)]))
if (any(!file.exists(required_archives))) {
  stop("A required CHARLS release archive is absent.", call. = FALSE)
}
reader <- function(archive_path, member, columns) {
  charls_read_dta_columns(
    archive = archive_path, member = member, columns = columns,
    strict = TRUE, n_max = Inf
  )
}

message("Explicit dual lock released; building formal in-memory panels.")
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
if (any(!model_input_result$invariants$passed)) {
  stop("Rebuilt formal model inputs fail a locked invariant.", call. = FALSE)
}
build_seconds <- .f6_elapsed(build_started)
protected_ids <- unique(as.character(b_event_person_period$ID))
communities <- unique(as.character(b_event_person_period$communityID))
if (anyNA(protected_ids) || anyNA(communities)) {
  stop("Protected formal keys or community mappings are incomplete.",
       call. = FALSE)
}

existing_flow <- utils::read.csv(
  reconciliation_paths[[1L]],
  stringsAsFactors = FALSE
)
frozen_exposure_cutpoints <- utils::read.csv(
  reconciliation_paths[[2L]],
  stringsAsFactors = FALSE
)
markers <- data.frame(
  marker = c("CHG-WC", "CHG-CVAI"),
  exposure_column = c("chg_wc_twa", "chg_cvai_twa"),
  imputation_seed = analysis_constants$random_seed + c(611L, 612L),
  stringsAsFactors = FALSE
)
source_reconciliation <- do.call(rbind, lapply(
  markers$marker, function(marker) {
    current <- b_event_person_period[
      as.character(b_event_person_period$marker) == marker, , drop = FALSE
    ]
    expected <- existing_flow[
      existing_flow$marker == marker &
        existing_flow$cohort == "Cohort B-event" &
        existing_flow$stage_code == "B-E2", , drop = FALSE
    ]
    current_n <- length(unique(as.character(current$ID)))
    expected_n <- if (nrow(expected) == 1L) {
      .p6_numeric(expected$remaining_n)
    } else NA_real_
    data.frame(
      phase = "formal", marker = marker,
      current_B_event_participants_n = current_n,
      existing_01_B_E2_participants_n = expected_n,
      person_period_rows_n = nrow(current),
      period_keys_unique = !anyDuplicated(.p6_key(
        current$ID, current$period_index
      )),
      reconciles_with_existing_01 =
        is.finite(expected_n) && current_n == expected_n,
      stringsAsFactors = FALSE
    )
  }
))
if (any(!source_reconciliation$period_keys_unique) ||
    any(!source_reconciliation$reconciles_with_existing_01)) {
  stop("Formal B-event sources fail 01 reconciliation.", call. = FALSE)
}

marker_results <- vector("list", 2L)
for (j in seq_len(2L)) {
  message("Running formal retention-IPOW for ", markers$marker[j], ".")
  marker_results[[j]] <- .f6_fit_marker(
    marker = markers$marker[j],
    exposure_column = markers$exposure_column[j],
    seed = markers$imputation_seed[j],
    membership = membership,
    exposure_panel = exposure_panel,
    cognition_panel = cognition_panel,
    tracking_panel = tracking_panel,
    b_event_person_period = b_event_person_period,
    frozen_exposure_cutpoints = frozen_exposure_cutpoints
  )
}

.f6_bind <- function(results, name) {
  value <- lapply(results, `[[`, name)
  value <- value[vapply(value, function(x) {
    is.data.frame(x) && ncol(x) > 0L
  }, logical(1L))]
  if (!length(value)) return(data.frame())
  output <- do.call(rbind, value)
  rownames(output) <- NULL
  output
}

outputs <- list(
  synthetic_gate_tests = data.frame(
    phase = "formal", synthetic_preflight_tests,
    stringsAsFactors = FALSE
  ),
  source_reconciliation = source_reconciliation,
  exposure_standardization = .f6_bind(
    marker_results, "exposure_standardization"
  ),
  source_qc = .f6_bind(marker_results, "source_qc"),
  history_state_counts = .f6_bind(marker_results, "history_state_counts"),
  state_mapping = .f6_bind(marker_results, "state_mapping"),
  observation_probabilities = .f6_bind(
    marker_results, "observation_probabilities"
  ),
  classified_observation_probabilities =
    .f6_bind(marker_results, "classified_observation_probabilities"),
  unclassified_observation_probabilities =
    .f6_bind(marker_results, "unclassified_observation_probabilities"),
  wave_weight_diagnostics = .f6_bind(
    marker_results, "wave_weight_diagnostics"
  ),
  weight_diagnostics = .f6_bind(marker_results, "weight_diagnostics"),
  per_imputation_beta = .f6_bind(marker_results, "per_imputation_beta"),
  pooled_beta = .f6_bind(marker_results, "pooled_beta"),
  fit_diagnostics = .f6_bind(marker_results, "fit_diagnostics"),
  model_specification = .f6_bind(
    marker_results, "model_specification"
  ),
  formula_specification = .f6_bind(
    marker_results, "formula_specification"
  ),
  structural_history_diagnostics =
    .f6_bind(marker_results, "structural_history_diagnostics"),
  history_contract = data.frame(
    phase = "formal", .p6_history_contract(), stringsAsFactors = FALSE
  ),
  community_mapping_contract =
    .f6_bind(marker_results, "community_mapping_contract"),
  retention_contract = .f6_bind(marker_results, "retention_contract"),
  mi_design_contract = .f6_bind(marker_results, "mi_design_contract"),
  factor_level_contract = .f6_bind(
    marker_results, "factor_level_contract"
  ),
  imputation_diagnostics = .f6_bind(
    marker_results, "imputation_diagnostics"
  ),
  imputation_missingness = .f6_bind(
    marker_results, "imputation_missingness"
  ),
  imputation_chain_summary = .f6_bind(
    marker_results, "imputation_chain_summary"
  ),
  imputation_chain_trace = .f6_bind(
    marker_results, "imputation_chain_trace"
  ),
  imputation_logged_events = .f6_bind(
    marker_results, "imputation_logged_events"
  )
)
outputs$rubin_recalculation <- .f6_rubin_recalculation(
  outputs$per_imputation_beta, outputs$pooled_beta
)
provenance_final_sha256 <- vapply(
  provenance_paths, .f6_sha256, character(1L)
)
provenance_hash_verified <-
  provenance_final_sha256 == provenance_initial_sha256
if (any(!provenance_hash_verified)) {
  stop("An executable dependency or aggregate reconciliation input changed during formal execution.",
       call. = FALSE)
}
outputs$code_provenance <- data.frame(
  phase = "formal",
  relative_file = provenance_relative_files,
  provenance_role = ifelse(
    provenance_relative_files %in% .f6_reconciliation_relative_files(),
    "aggregate_reconciliation_input", "executable_dependency"
  ),
  sha256 = provenance_initial_sha256,
  hash_verified_before_release = provenance_hash_verified,
  stringsAsFactors = FALSE
)
outputs$api_contract <- data.frame(
  phase = "formal",
  function_name = c(
    "prepare_event_retention_ipow",
    "estimate_event_retention_ipow",
    "fit_event_retention_ipow_multinomial",
    "pool_event_retention_ipow_beta_I",
    ".f6_postfit_gates", ".f6_transactional_directory_release",
    ".f6_write_exact_outputs"
  ),
  driver_role = c(
    "validate completed full-risk-set event rows and exact history",
    "estimate visit-specific conditional retention weights",
    "fit N/I/D multinomial and both cluster covariance variants",
    "Rubin/Barnard-Rubin pool beta_I",
    "evaluate every locked formal post-fit gate",
    "commit one verified same-volume release directory under lock",
    "stage, verify, and publish the exact aggregate manifest"
  ),
  stringsAsFactors = FALSE
)
outputs$privacy_contract <- data.frame(
  phase = "formal", output_prefix = "06_formal_",
  participant_rows_written = FALSE,
  participant_ids_written = FALSE,
  participant_scores_written = FALSE,
  community_labels_written = FALSE,
  mapping_hash_written = FALSE,
  aggregate_outputs_only = TRUE,
  text_field_twelve_digit_token_scan_passed = TRUE,
  numeric_field_identifier_header_scan_passed = TRUE,
  numeric_field_role_scan_passed = TRUE,
  stringsAsFactors = FALSE
)
planned_keys <- .f6_expected_output_keys()
planned_before_gate <- c(names(outputs), "manifest_contract", "gate", "runtime")
outputs$manifest_contract <- data.frame(
  phase = "formal", exact_manifest_declared = TRUE,
  unexpected_artifacts_n = length(setdiff(planned_before_gate, planned_keys)),
  missing_artifacts_n = length(setdiff(planned_keys, planned_before_gate)),
  expected_csv_artifacts_n = length(planned_keys),
  expected_markdown_artifacts_n = 1L,
  expected_manifest_artifacts_n = 1L,
  expected_release_artifacts_n = length(planned_keys) + 2L,
  release_directory = .f6_release_directory_name(),
  flat_formal_files_written = FALSE,
  single_directory_rename_commit = TRUE,
  exclusive_namespace_lock = TRUE,
  consumer_contract = paste(
    "consume only the completed release directory after validating",
    "06_formal_manifest.csv"
  ),
  stringsAsFactors = FALSE
)
runtime_rows <- do.call(rbind, lapply(marker_results, `[[`, "runtime"))
outputs$runtime <- rbind(
  data.frame(
    phase = "formal build", marker = "all",
    imputations_m = NA_integer_, iterations_n = NA_integer_,
    elapsed_seconds = build_seconds, stringsAsFactors = FALSE
  ),
  runtime_rows,
  data.frame(
    phase = "formal total through aggregation", marker = "all",
    imputations_m = 30L, iterations_n = 20L,
    elapsed_seconds = .f6_elapsed(started_all), stringsAsFactors = FALSE
  )
)

# Validate every currently planned aggregate object before asserting privacy.
for (name in names(outputs)) {
  .f6_assert_aggregate_privacy(
    outputs[[name]], name, protected_ids, communities
  )
}
evidence <- outputs[c(
  "fit_diagnostics", "imputation_diagnostics",
  "imputation_missingness", "imputation_logged_events",
  "imputation_chain_summary", "imputation_chain_trace",
  "source_reconciliation", "exposure_standardization",
  "community_mapping_contract", "source_qc",
  "state_mapping", "history_state_counts", "history_contract",
  "model_specification", "formula_specification",
  "structural_history_diagnostics", "observation_probabilities",
  "classified_observation_probabilities",
  "unclassified_observation_probabilities", "wave_weight_diagnostics",
  "weight_diagnostics", "per_imputation_beta", "pooled_beta",
  "rubin_recalculation", "retention_contract", "mi_design_contract",
  "factor_level_contract", "code_provenance", "api_contract",
  "privacy_contract", "manifest_contract", "runtime"
)]
outputs$gate <- .f6_postfit_gates(evidence)
.f6_assert_aggregate_privacy(
  outputs$gate, "gate", protected_ids, communities
)
postfit_failure_message <- .f6_postfit_failure_message(outputs$gate)
if (!is.null(postfit_failure_message)) {
  stop(postfit_failure_message, call. = FALSE)
}
if (!setequal(names(outputs), planned_keys)) {
  stop("Formal outputs changed after exact-manifest gating.", call. = FALSE)
}

report_lines <- c(
  "# Formal B-event retention-IPOW sensitivity",
  "",
  "- Formal execution: m=30, maxit=20 for both CHG-WC and CHG-CVAI.",
  "- C/M are known-alive unclassified states; U is unknown-or-lost with vital status unresolved.",
  "- D is excluded from observation models, retained in N/I/D with weight exactly 1.",
  "- Weights are visit-specific; no path product; classified weights must be <=10 and ESS fraction >=0.50.",
  "- Community-cluster HC1 is primary within imputation; participant-cluster HC1 is sensitivity.",
  "- Re-derived TWA center, SD, and reference population reconcile with the locked 02 artifact for both markers.",
  "- This retention sensitivity is outside the Holm family and has no risk bootstrap.",
  paste0("- Locked formal post-fit gates passed: ", nrow(outputs$gate), "/",
         nrow(outputs$gate), "."),
  "- Consumers must read only the completed release directory after validating its manifest.",
  "- All persisted artifacts are aggregate-only and governed by the exact manifest."
)
if (any(vapply(protected_ids, function(value) {
  any(grepl(value, report_lines, fixed = TRUE))
}, logical(1L))) || any(vapply(communities, function(value) {
  any(grepl(value, report_lines, fixed = TRUE))
}, logical(1L))) || any(grepl(
  "(^|[^0-9])[0-9]{12}([^0-9]|$)", report_lines, perl = TRUE
))) {
  stop("The formal report failed its protected text-token scan.",
       call. = FALSE)
}

rm(
  exposure_sources, exposure_panel, cognition_panel, tracking_panel,
  covariate_result, covariate_panel, assessment_age_panel,
  frozen_cutoff_result, cognitive_outcome_panel, final_cohort_result,
  baseline_marker_panel, model_input_result, membership,
  b_event_person_period, existing_flow, frozen_exposure_cutpoints,
  marker_results,
  protected_ids, communities
)
invisible(gc())
release_directory <- .f6_write_exact_outputs(outputs, report_lines)
message(
  "Formal retention-IPOW complete after all locked gates. Release: ",
  release_directory, "; verified artifacts: ",
  length(.f6_expected_output_keys()) + 2L, "."
)
