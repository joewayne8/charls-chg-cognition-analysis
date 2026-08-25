# Pure B-event retention inverse-probability-of-observation weighting (IPOW).
#
# This module implements a sensitivity analysis on the full marker-specific
# B-event risk set.  At each eligible follow-up visit, N/I is treated as an
# observed cognitive classification, C/M as known-alive but cognitively
# unclassified, and U as unknown-or-lost with vital status unresolved. C/M/U
# all remain unclassified for the observation model. D is excluded from that
# observation model, retained as a competing outcome, and assigned weight 1.
# Stabilized weights are visit-specific (never a path product), normalized and
# truncated within visit among N/I rows, and used in an N/I/D multinomial
# model.  The primary within-imputation covariance clusters by CHARLS
# community/PSU; participant clustering is an optional sensitivity.
#
# All functions are pure with respect to participant-data file I/O.  The
# preparation/weight objects necessarily retain protected participant rows in
# memory so they can be fitted, but fitted and pooled results are aggregate
# only and contain neither identifiers nor cluster labels.

.erw_locked_covariates <- c(
  "age_2011", "sex", "education_group", "urban_residence",
  "partnered", "smoking", "alcohol", "cesd10",
  "adl_any_limitation", "hypertension", "diabetes", "heart_problems",
  "stroke"
)

.erw_locked_factor_levels <- list(
  sex = c("male", "female"),
  education_group = c("no_formal", "primary", "middle_or_above"),
  urban_residence = c("rural", "urban"),
  partnered = c("FALSE", "TRUE"),
  smoking = c("never", "former", "current"),
  alcohol = c(
    "never", "former", "less_than_monthly", "more_than_monthly"
  ),
  adl_any_limitation = c("FALSE", "TRUE"),
  hypertension = c("FALSE", "TRUE"),
  diabetes = c("FALSE", "TRUE"),
  heart_problems = c("FALSE", "TRUE"),
  stroke = c("FALSE", "TRUE")
)

.erw_state_map <- c(
  observed_nonimpaired = "N",
  incident_impairment = "I",
  competing_death = "D",
  alive_score_observed_outcome_unclassifiable = "C",
  alive_cognition_unobserved = "M",
  unknown_or_lost = "U"
)

.erw_history_levels <- c(
  "2015N_to_2018",
  "2018N_to_2020",
  "2015N_to_2020_after_C_M_U"
)

.erw_prior_history_candidates <- c(
  "prior_visit_state", "prior_cognition_filled",
  "prior_cognition_missing", "prior_visit_month_years",
  "prior_source_any_response", "prior_proxy_excluded",
  "prior_process_issue"
)

# This exactly follows the continuous IPOW semantic hierarchy: the process
# composite is audited, then excluded because it is a deterministic function
# of score missingness and source-response unknown status.
.erw_prior_history_predictors <- c(
  "prior_visit_state_component", "prior_cognition_filled",
  "prior_cognition_missing", "prior_visit_month_years",
  "prior_source_any_response", "prior_proxy_excluded"
)

.erw_separation_probability_tolerance <- 1e-8

.erw_require_columns <- function(data, columns, label) {
  if (!is.data.frame(data)) {
    stop("`", label, "` must be a data.frame.", call. = FALSE)
  }
  missing <- setdiff(columns, names(data))
  if (length(missing)) {
    stop(
      "`", label, "` is missing required columns: ",
      paste(missing, collapse = ", "), ".", call. = FALSE
    )
  }
  invisible(TRUE)
}

.erw_column <- function(x, argument) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    stop("`", argument, "` must name one nonblank column.", call. = FALSE)
  }
  x
}

.erw_numeric <- function(x, label, allow_missing = FALSE) {
  if (!is.numeric(x) || is.factor(x) ||
      (is.object(x) && !is.integer(x))) {
    stop("`", label, "` must be a plain numeric/integer vector.",
         call. = FALSE)
  }
  output <- as.numeric(x)
  if (any(is.infinite(output)) || (!allow_missing && anyNA(output))) {
    stop("`", label, "` contains an invalid numeric value.", call. = FALSE)
  }
  output
}

.erw_logical <- function(x, label, allow_missing = FALSE) {
  if (is.logical(x)) {
    output <- x
  } else if (is.numeric(x) || is.integer(x)) {
    if (any(!is.na(x) & !x %in% c(0, 1))) {
      stop("`", label, "` must contain only 0, 1, or NA.", call. = FALSE)
    }
    output <- as.logical(x)
  } else {
    stop("`", label, "` must be logical or coded 0/1.", call. = FALSE)
  }
  if (!allow_missing && anyNA(output)) {
    stop("`", label, "` cannot contain NA.", call. = FALSE)
  }
  output
}

.erw_key <- function(id, period) {
  id <- as.character(id)
  paste0(nchar(id, type = "bytes"), ":", id, ":", as.integer(period))
}

.erw_assert_unique <- function(data, columns, label) {
  .erw_require_columns(data, columns, label)
  invalid <- any(vapply(data[columns], function(x) {
    text <- as.character(x)
    anyNA(x) || any(!nzchar(text))
  }, logical(1L)))
  if (invalid || anyDuplicated(data[columns])) {
    stop("`", label, "` has invalid or duplicated keys.", call. = FALSE)
  }
  invisible(TRUE)
}

.erw_value_key <- function(x) {
  value <- if (is.factor(x)) as.character(x) else x
  if (is.numeric(value) || is.integer(value)) {
    return(ifelse(
      is.na(value), "<ERW_NA>",
      paste0("<ERW_NUM>", sprintf("%.17g", as.numeric(value)))
    ))
  }
  if (is.logical(value)) {
    return(ifelse(
      is.na(value), "<ERW_NA>", ifelse(value, "<ERW_TRUE>", "<ERW_FALSE>")
    ))
  }
  ifelse(is.na(value), "<ERW_NA>", paste0("<ERW_TEXT>", value))
}

.erw_constant_within_id <- function(x, id) {
  all(vapply(split(seq_along(id), as.character(id), drop = TRUE), function(i) {
    length(unique(.erw_value_key(x[i]))) == 1L
  }, logical(1L)))
}

.erw_state_code <- function(x) {
  value <- as.character(x)
  invalid <- is.na(value) | !value %in% names(.erw_state_map)
  if (any(invalid)) {
    stop("B-event input contains a missing or unsupported visit state.",
         call. = FALSE)
  }
  unname(.erw_state_map[value])
}

.erw_safe_history_factor <- function(x, label) {
  value <- .erw_logical(x, label, allow_missing = TRUE)
  factor(
    ifelse(is.na(value), "unknown", ifelse(value, "yes", "no")),
    levels = c("no", "yes", "unknown")
  )
}

.erw_prior_state_component <- function(x) {
  value <- as.character(x)
  allowed <- names(.erw_state_map)
  if (anyNA(value) || any(!value %in% allowed)) {
    stop("`prior_visit_state` is missing or unsupported at period 2.",
         call. = FALSE)
  }
  factor(
    ifelse(value == "unknown_or_lost", "unknown_or_lost",
           "not_unknown_or_lost"),
    levels = c("not_unknown_or_lost", "unknown_or_lost")
  )
}

.erw_normalize_covariates <- function(data, covariates) {
  output <- data
  for (column in covariates) {
    x <- output[[column]]
    if (column %in% names(.erw_locked_factor_levels)) {
      if (is.logical(x)) {
        value <- ifelse(is.na(x), NA_character_, as.character(x))
      } else if ((is.numeric(x) || is.integer(x)) &&
                 all(is.na(x) | x %in% c(0, 1))) {
        value <- ifelse(is.na(x), NA_character_,
                        ifelse(x == 1, "TRUE", "FALSE"))
      } else {
        value <- as.character(x)
      }
      normalized <- factor(
        value, levels = .erw_locked_factor_levels[[column]]
      )
      if (any(!is.na(x) & is.na(normalized))) {
        stop("Covariate `", column, "` is outside its locked levels.",
             call. = FALSE)
      }
      output[[column]] <- normalized
    } else {
      if (!is.numeric(x) || is.factor(x) || any(!is.finite(x))) {
        stop("Covariate `", column,
             "` must be complete, finite, and numeric.", call. = FALSE)
      }
      output[[column]] <- as.numeric(x)
    }
    if (anyNA(output[[column]])) {
      stop("Completed covariate `", column, "` still contains NA.",
           call. = FALSE)
    }
  }
  output
}

.erw_validate_standardization <- function(standardization, marker, exposure) {
  required <- c("marker", "center", "scale")
  if (!is.list(standardization) || !all(required %in% names(standardization)) ||
      !is.character(standardization$marker) ||
      length(standardization$marker) != 1L ||
      !identical(standardization$marker, marker) ||
      !is.numeric(standardization$center) ||
      length(standardization$center) != 1L ||
      !is.finite(standardization$center) ||
      !is.numeric(standardization$scale) ||
      length(standardization$scale) != 1L ||
      !is.finite(standardization$scale) || standardization$scale <= 0) {
    stop("Frozen B-landmark exposure standardization is invalid.",
         call. = FALSE)
  }
  if (!is.null(standardization$exposure) &&
      !identical(as.character(standardization$exposure), exposure)) {
    stop("Frozen standardization belongs to another exposure column.",
         call. = FALSE)
  }
  standardization
}

.erw_mapping_sha256 <- function(id, community) {
  if (!suppressWarnings(requireNamespace("digest", quietly = TRUE))) {
    stop("Package `digest` is required for the protected mapping contract.",
         call. = FALSE)
  }
  mapping <- unique(data.frame(
    participant = as.character(id),
    community = as.character(community),
    stringsAsFactors = FALSE
  ))
  mapping <- mapping[order(mapping$participant, mapping$community), ,
                     drop = FALSE]
  encoded <- paste0(
    nchar(mapping$participant, type = "bytes"), ":", mapping$participant,
    "|", nchar(mapping$community, type = "bytes"), ":", mapping$community
  )
  digest::digest(
    paste(encoded, collapse = "\n"), algo = "sha256", serialize = FALSE
  )
}

.erw_attach_history <- function(data, history_data, id, period) {
  history_columns <- c(id, period, .erw_prior_history_candidates)
  if (is.null(history_data)) {
    .erw_require_columns(data, history_columns, "B-event data history")
    return(data)
  }
  .erw_require_columns(history_data, history_columns, "history_data")
  .erw_assert_unique(history_data, c(id, period), "history_data")
  source_key <- .erw_key(data[[id]], data[[period]])
  history_key <- .erw_key(history_data[[id]], history_data[[period]])
  if (!setequal(source_key, history_key)) {
    stop("`history_data` does not cover exactly the B-event row spine.",
         call. = FALSE)
  }
  index <- match(source_key, history_key)
  output <- data
  overlap <- intersect(.erw_prior_history_candidates, names(output))
  if (length(overlap)) {
    stop(
      "History columns must be supplied either in `data` or `history_data`, ",
      "not both.", call. = FALSE
    )
  }
  for (column in .erw_prior_history_candidates) {
    output[[column]] <- history_data[[column]][index]
  }
  output
}

.erw_validate_process_redundancy <- function(data) {
  rows <- data$.erw_period == 2L
  cognition_missing <- as.character(data$prior_cognition_missing[rows])
  source_response <- as.character(data$prior_source_any_response[rows])
  process_issue <- as.character(data$prior_process_issue[rows])
  expected <- ifelse(
    source_response == "unknown", "unknown",
    ifelse(cognition_missing == "yes", "yes", "no")
  )
  mismatch_n <- sum(process_issue != expected)
  if (mismatch_n != 0L) {
    stop(
      "The prior process composite is not exactly redundant with the ",
      "locked score/source history coding.", call. = FALSE
    )
  }
  data.frame(
    period_index = 2L,
    candidate_predictor = "prior_process_issue",
    denominator_action = "exclude_exact_structural_redundancy",
    retained_equivalent_information = paste(
      "prior_cognition_missing +",
      "prior_source_any_response unknown status"
    ),
    mismatch_n = mismatch_n,
    redundancy_verified = TRUE,
    stringsAsFactors = FALSE
  )
}

#' Prepare a completed-imputation B-event risk set for retention IPOW.
#'
#' `history_data` is an optional in-memory sidecar keyed by `id + period`.
#' It must contain the seven `.erw_prior_history_candidates` columns.  Period-2
#' values must describe the completed 2018 visit only.  The function verifies
#' prior-state chronology and never searches for predictor columns by prefix.
prepare_event_retention_ipow <- function(
    data,
    standardization,
    history_data = NULL,
    marker_value = "CHG-WC",
    covariates = .erw_locked_covariates,
    id = "ID",
    community = "communityID",
    marker = "marker",
    period = "period_index",
    state = "wave_state",
    exposure = "marker_value_for_primary_model",
    landmark_cognition = "landmark_protocol_harmonized_cognition") {
  for (argument in c(
      "id", "community", "marker", "period", "state", "exposure",
      "landmark_cognition")) {
    assign(argument, .erw_column(get(argument), argument))
  }
  if (!identical(covariates, .erw_locked_covariates)) {
    stop("The locked 13-covariate retention-IPOW contract was changed.",
         call. = FALSE)
  }
  if (!is.character(marker_value) || length(marker_value) != 1L ||
      is.na(marker_value) || !nzchar(marker_value)) {
    stop("`marker_value` must be one nonblank marker.", call. = FALSE)
  }
  required <- unique(c(
    id, community, marker, "cohort", period, state, exposure,
    landmark_cognition, covariates, "scheduled_start_wave",
    "scheduled_end_wave", "impairment_event", "competing_death",
    "terminal_event", "baseline_research_defined_cognitive_impairment",
    "exposure_values_available", "midpoint_event_time_assigned",
    "exact_event_time_assigned"
  ))
  .erw_require_columns(data, required, "B-event person-period data")
  selected <- data[
    !is.na(data[[marker]]) & as.character(data[[marker]]) == marker_value,
    , drop = FALSE
  ]
  rownames(selected) <- NULL
  if (!nrow(selected)) {
    stop("No B-event rows exist for marker `", marker_value, "`.",
         call. = FALSE)
  }
  selected <- .erw_attach_history(selected, history_data, id, period)
  selected <- .erw_normalize_covariates(selected, covariates)
  if (anyNA(selected$cohort) ||
      any(as.character(selected$cohort) != "Cohort B-event")) {
    stop("Input contains rows outside Cohort B-event.", call. = FALSE)
  }

  id_value <- as.character(selected[[id]])
  community_value <- as.character(selected[[community]])
  period_value <- .erw_numeric(selected[[period]], period)
  state_code <- .erw_state_code(selected[[state]])
  if (anyNA(id_value) || any(!nzchar(id_value)) ||
      anyNA(community_value) || any(!nzchar(community_value)) ||
      any(!period_value %in% c(1, 2))) {
    stop("B-event participant, community, or period fields are invalid.",
         call. = FALSE)
  }
  .erw_assert_unique(
    data.frame(.id = id_value, .period = period_value),
    c(".id", ".period"), "B-event participant-period spine"
  )
  if (!.erw_constant_within_id(community_value, id_value)) {
    stop("Each participant must map to exactly one CHARLS community/PSU.",
         call. = FALSE)
  }
  communities_n <- length(unique(community_value))
  if (communities_n < 2L) {
    stop("Community-primary inference requires at least two communities.",
         call. = FALSE)
  }
  scheduled_start <- .erw_numeric(
    selected$scheduled_start_wave, "scheduled_start_wave"
  )
  scheduled_end <- .erw_numeric(
    selected$scheduled_end_wave, "scheduled_end_wave"
  )
  if (any(scheduled_start != ifelse(period_value == 1, 2015, 2018)) ||
      any(scheduled_end != ifelse(period_value == 1, 2018, 2020))) {
    stop("Period indices disagree with the locked visit schedule.",
         call. = FALSE)
  }
  for (flag in c(
      "impairment_event", "competing_death", "terminal_event",
      "baseline_research_defined_cognitive_impairment",
      "exposure_values_available", "midpoint_event_time_assigned",
      "exact_event_time_assigned")) {
    selected[[flag]] <- .erw_logical(selected[[flag]], flag)
  }
  if (any(selected$impairment_event != (state_code == "I")) ||
      any(selected$competing_death != (state_code == "D")) ||
      any(selected$terminal_event != state_code %in% c("I", "D")) ||
      any(selected$baseline_research_defined_cognitive_impairment) ||
      any(!selected$exposure_values_available) ||
      any(selected$midpoint_event_time_assigned) ||
      any(selected$exact_event_time_assigned)) {
    stop("B-event state, eligibility, or no-invented-time flags disagree.",
         call. = FALSE)
  }

  rows_by_id <- split(seq_along(id_value), id_value, drop = TRUE)
  valid_process <- vapply(rows_by_id, function(rows) {
    p <- period_value[rows]
    s <- state_code[rows]
    first <- s[p == 1L]
    has_first <- length(first) == 1L
    has_second <- sum(p == 2L) == 1L
    expected_second <- has_first && !first %in% c("I", "D")
    has_first && identical(has_second, expected_second)
  }, logical(1L))
  if (any(!valid_process)) {
    stop("B-event rows violate entry or absorbing-state chronology.",
         call. = FALSE)
  }
  first_state_code <- stats::setNames(
    state_code[period_value == 1L], id_value[period_value == 1L]
  )
  code_to_long_state <- stats::setNames(
    names(.erw_state_map), unname(.erw_state_map)
  )
  first_state_long <- stats::setNames(
    unname(code_to_long_state[first_state_code]), names(first_state_code)
  )
  second <- period_value == 2L
  expected_prior_state <- unname(first_state_long[id_value[second]])
  provided_prior_state <- as.character(selected$prior_visit_state[second])
  if (anyNA(expected_prior_state) || anyNA(provided_prior_state) ||
      any(provided_prior_state != expected_prior_state)) {
    stop("Period-2 prior state does not reproduce the participant's 2018 row.",
         call. = FALSE)
  }

  exposure_value <- .erw_numeric(selected[[exposure]], exposure)
  landmark_value <- .erw_numeric(
    selected[[landmark_cognition]], landmark_cognition
  )
  if (any(!is.finite(exposure_value)) ||
      !.erw_constant_within_id(exposure_value, id_value) ||
      any(!is.finite(landmark_value) | landmark_value < 0 |
            landmark_value > 21) ||
      !.erw_constant_within_id(landmark_value, id_value)) {
    stop("Exposure or exact 2015 cognition violates its frozen contract.",
         call. = FALSE)
  }
  for (column in covariates) {
    if (!.erw_constant_within_id(selected[[column]], id_value)) {
      stop("Baseline covariate `", column,
           "` varies within participant.", call. = FALSE)
    }
  }
  standardization <- .erw_validate_standardization(
    standardization, marker_value, exposure
  )

  work <- data.frame(
    .erw_id = id_value,
    .erw_community = community_value,
    .erw_period = as.integer(period_value),
    .erw_state = state_code,
    .erw_exposure_z =
      (exposure_value - standardization$center) / standardization$scale,
    .erw_landmark_cognition = landmark_value,
    stringsAsFactors = FALSE
  )
  for (column in covariates) work[[column]] <- selected[[column]]
  history <- rep(.erw_history_levels[1L], nrow(work))
  prior_code <- first_state_code[id_value[second]]
  history[second] <- ifelse(
    prior_code == "N", .erw_history_levels[2L], .erw_history_levels[3L]
  )
  work$.erw_history <- factor(history, levels = .erw_history_levels)
  work$.erw_observation_model_eligible <- state_code != "D"
  work$.erw_classification_observed <- state_code %in% c("N", "I")
  work$.erw_multinomial_eligible <- state_code %in% c("N", "I", "D")

  # Only period-2 rows consume these strictly prior fields.  Period-1 values
  # are deliberately overwritten with neutral values so accidental upstream
  # additions cannot enter the 2018 denominator.
  work$prior_visit_state_component <- factor(
    rep("not_unknown_or_lost", nrow(work)),
    levels = c("not_unknown_or_lost", "unknown_or_lost")
  )
  work$prior_cognition_filled <- 0
  work$prior_cognition_missing <- factor(
    rep("no", nrow(work)), levels = c("no", "yes", "unknown")
  )
  work$prior_visit_month_years <- 0
  work$prior_source_any_response <- factor(
    rep("no", nrow(work)), levels = c("no", "yes", "unknown")
  )
  work$prior_proxy_excluded <- factor(
    rep("no", nrow(work)), levels = c("no", "yes", "unknown")
  )
  work$prior_process_issue <- factor(
    rep("no", nrow(work)), levels = c("no", "yes", "unknown")
  )
  if (any(second)) {
    work$prior_visit_state_component[second] <-
      .erw_prior_state_component(selected$prior_visit_state[second])
    prior_cognition <- .erw_numeric(
      selected$prior_cognition_filled[second],
      "prior_cognition_filled", allow_missing = FALSE
    )
    if (any(prior_cognition < 0 | prior_cognition > 21)) {
      stop("`prior_cognition_filled` must lie within 0-21.", call. = FALSE)
    }
    work$prior_cognition_filled[second] <- prior_cognition
    work$prior_cognition_missing[second] <- .erw_safe_history_factor(
      selected$prior_cognition_missing[second], "prior_cognition_missing"
    )
    prior_month <- .erw_numeric(
      selected$prior_visit_month_years[second],
      "prior_visit_month_years", allow_missing = FALSE
    )
    if (any(prior_month < 0)) {
      stop("`prior_visit_month_years` cannot be negative.", call. = FALSE)
    }
    work$prior_visit_month_years[second] <- prior_month
    work$prior_source_any_response[second] <- .erw_safe_history_factor(
      selected$prior_source_any_response[second],
      "prior_source_any_response"
    )
    work$prior_proxy_excluded[second] <- .erw_safe_history_factor(
      selected$prior_proxy_excluded[second], "prior_proxy_excluded"
    )
    work$prior_process_issue[second] <- .erw_safe_history_factor(
      selected$prior_process_issue[second], "prior_process_issue"
    )
  }
  structural_history_qc <- .erw_validate_process_redundancy(work)
  mapping_sha256 <- .erw_mapping_sha256(id_value, community_value)
  participant_mapping <- !duplicated(id_value)
  participants_per_community <- table(community_value[participant_mapping])
  state_levels <- c("N", "I", "D", "C", "M", "U")
  state_qc <- as.data.frame(table(
    period_index = factor(work$.erw_period, levels = 1:2),
    state = factor(work$.erw_state, levels = state_levels)
  ), stringsAsFactors = FALSE, responseName = "rows_n")
  state_code_qc <- as.character(state_qc$state)
  state_qc$observation_model_eligible <- state_code_qc != "D"
  state_qc$classification_observed <- state_code_qc %in% c("N", "I")
  state_qc$multinomial_eligible <- state_code_qc %in% c("N", "I", "D")
  state_qc <- state_qc[, c(
    "period_index", "state", "observation_model_eligible",
    "classification_observed", "multinomial_eligible", "rows_n"
  ), drop = FALSE]
  aggregate_flow <- data.frame(
    marker = marker_value,
    input_rows_n = nrow(work),
    participants_n = length(unique(id_value)),
    communities_n = communities_n,
    observation_model_rows_n = sum(work$.erw_observation_model_eligible),
    classified_N_I_rows_n = sum(work$.erw_classification_observed),
    alive_unclassified_C_M_rows_n = sum(work$.erw_state %in% c("C", "M")),
    vital_status_unresolved_U_rows_n = sum(work$.erw_state == "U"),
    unclassified_or_vital_status_unresolved_C_M_U_rows_n = sum(
      work$.erw_state %in% c("C", "M", "U")
    ),
    death_rows_n = sum(work$.erw_state == "D"),
    multinomial_N_I_D_rows_n = sum(work$.erw_multinomial_eligible),
    stringsAsFactors = FALSE
  )
  output <- list(
    protected_spine = work,
    state_mapping_qc = state_qc,
    aggregate_flow = aggregate_flow,
    structural_history_diagnostics = structural_history_qc,
    standardization_contract = standardization,
    input_contract = list(
      version = "event-retention-ipow-prep-v1",
      marker = marker_value,
      covariates = covariates,
      id = id,
      community = community,
      period = period,
      state = state,
      exposure = exposure,
      landmark_cognition = landmark_cognition,
      prior_history_candidates = .erw_prior_history_candidates,
      prior_history_predictors = .erw_prior_history_predictors,
      participant_community_mapping_sha256 = mapping_sha256,
      participants_n = length(unique(id_value)),
      communities_n = communities_n,
      participants_per_community_min_n = min(participants_per_community),
      participants_per_community_max_n = max(participants_per_community),
      only_exact_predictor_whitelists_used = TRUE,
      current_or_future_predictors_used = FALSE,
      participant_rows_written = FALSE,
      participant_rows_printed = FALSE,
      file_io_performed = FALSE
    )
  )
  class(output) <- c("charls_event_retention_ipow_prep", "list")
  output
}

.erw_observed_value <- function(x) {
  output <- !is.na(x)
  if (is.character(x) || is.factor(x)) {
    output <- output & nzchar(trimws(as.character(x)))
  }
  output
}

.erw_predictor_has_information <- function(x) {
  observed <- x[.erw_observed_value(x)]
  length(observed) > 1L && length(unique(as.character(observed))) > 1L
}

.erw_fit_logit <- function(data, response, predictors, label) {
  .erw_require_columns(data, c(response, predictors), label)
  y <- .erw_logical(data[[response]], response)
  if (length(unique(y)) != 2L) {
    stop(label, " needs both classified and unclassified visits.",
         call. = FALSE)
  }
  missing_predictor <- vapply(
    data[predictors], function(x) any(!.erw_observed_value(x)), logical(1L)
  )
  if (any(missing_predictor)) {
    stop(
      label, " has missing predictors: ",
      paste(predictors[missing_predictor], collapse = ", "), ".",
      call. = FALSE
    )
  }
  used <- predictors[vapply(
    data[predictors], .erw_predictor_has_information, logical(1L)
  )]
  formula <- stats::reformulate(used, response = response)
  frame <- stats::model.frame(
    formula, data = data, na.action = stats::na.fail,
    drop.unused.levels = TRUE
  )
  design <- stats::model.matrix(formula, frame)
  if (qr(design)$rank != ncol(design)) {
    stop(label, " has a rank-deficient design.", call. = FALSE)
  }
  warnings <- character()
  fit <- withCallingHandlers(
    stats::glm(
      formula, data = frame, family = stats::binomial(),
      na.action = stats::na.fail, model = FALSE, x = FALSE, y = FALSE
    ),
    warning = function(warning) {
      warnings <<- unique(c(warnings, conditionMessage(warning)))
      invokeRestart("muffleWarning")
    }
  )
  probability <- as.numeric(stats::predict(fit, type = "response"))
  coefficient <- stats::coef(fit)
  extreme <- any(
    probability <= .erw_separation_probability_tolerance |
      probability >= 1 - .erw_separation_probability_tolerance
  )
  if (!isTRUE(fit$converged) || length(warnings) ||
      any(!is.finite(probability)) || any(probability <= 0 | probability >= 1) ||
      any(!is.finite(coefficient)) || extreme) {
    stop(label, " failed convergence, warning, or separation gates.",
         call. = FALSE)
  }
  list(
    probability = probability,
    formula = paste(deparse(formula), collapse = " "),
    requested_predictors = predictors,
    used_predictors = used,
    dropped_constant_predictors = setdiff(predictors, used),
    design_columns = colnames(design),
    design_rank = qr(design)$rank,
    coefficients_n = length(coefficient),
    converged = TRUE,
    warnings_n = 0L
  )
}

.erw_probability_qc <- function(
    marker, period, model, probability, response, fit) {
  q <- stats::quantile(
    probability, c(0, 0.01, 0.05, 0.5, 0.95, 0.99, 1),
    names = FALSE, type = 7
  )
  data.frame(
    marker = marker,
    period_index = period,
    scheduled_end_wave = ifelse(period == 1L, 2018L, 2020L),
    probability_model = model,
    risk_set_n = length(probability),
    classified_n = sum(response),
    classified_rate = mean(response),
    probability_min = q[1L],
    probability_p01 = q[2L],
    probability_p05 = q[3L],
    probability_median = q[4L],
    probability_p95 = q[5L],
    probability_p99 = q[6L],
    probability_max = q[7L],
    probability_below_0_01_n = sum(probability < 0.01),
    probability_above_0_99_n = sum(probability > 0.99),
    fitted_coefficients_n = fit$coefficients_n,
    design_columns = paste(fit$design_columns, collapse = ";"),
    design_rank = fit$design_rank,
    converged = fit$converged,
    warnings_n = fit$warnings_n,
    formula = fit$formula,
    dropped_constant_predictors = paste(
      fit$dropped_constant_predictors, collapse = ";"
    ),
    stringsAsFactors = FALSE
  )
}

#' Estimate visit-specific stabilized retention IPO weights.
estimate_event_retention_ipow <- function(
    prepared, truncate = c(0.01, 0.99)) {
  if (!inherits(prepared, "charls_event_retention_ipow_prep") ||
      !is.list(prepared) || is.null(prepared$protected_spine)) {
    stop("`prepared` must come from prepare_event_retention_ipow().",
         call. = FALSE)
  }
  if (!is.numeric(truncate) || length(truncate) != 2L ||
      any(!is.finite(truncate)) || truncate[1L] < 0 ||
      truncate[2L] > 1 || truncate[1L] >= truncate[2L]) {
    stop("`truncate` must be two ordered probabilities in [0, 1].",
         call. = FALSE)
  }
  data <- prepared$protected_spine
  marker <- prepared$input_contract$marker
  baseline_predictors <- c(
    ".erw_exposure_z", ".erw_landmark_cognition",
    .erw_locked_covariates
  )
  data$.erw_denominator_p <- NA_real_
  data$.erw_numerator_p <- NA_real_
  data$.erw_visit_ratio <- NA_real_
  probability_qc <- list()
  model_specification <- list()
  for (visit in 1:2) {
    rows <- which(
      data$.erw_period == visit & data$.erw_observation_model_eligible
    )
    risk <- data[rows, , drop = FALSE]
    risk$.erw_response <- risk$.erw_classification_observed
    prior_predictors <- if (visit == 2L) {
      .erw_prior_history_predictors
    } else {
      character()
    }
    denominator_predictors <- c(baseline_predictors, prior_predictors)
    denominator <- .erw_fit_logit(
      risk, ".erw_response", denominator_predictors,
      paste0(marker, " event-retention denominator period ", visit)
    )
    numerator <- .erw_fit_logit(
      risk, ".erw_response", character(),
      paste0(marker, " event-retention numerator period ", visit)
    )
    pd <- denominator$probability
    pn <- numerator$probability
    ratio <- pn / pd
    if (any(!is.finite(ratio)) || any(ratio <= 0)) {
      stop("Nonfinite visit-specific retention ratio.", call. = FALSE)
    }
    data$.erw_denominator_p[rows] <- pd
    data$.erw_numerator_p[rows] <- pn
    data$.erw_visit_ratio[rows] <- ratio
    response <- risk$.erw_response
    probability_qc[[length(probability_qc) + 1L]] <- rbind(
      .erw_probability_qc(
        marker, visit, "denominator", pd, response, denominator
      ),
      .erw_probability_qc(
        marker, visit, "numerator", pn, response, numerator
      )
    )
    model_specification[[length(model_specification) + 1L]] <- data.frame(
      marker = marker,
      period_index = visit,
      scheduled_end_wave = ifelse(visit == 1L, 2018L, 2020L),
      model = c("denominator", "numerator"),
      formula = c(denominator$formula, numerator$formula),
      requested_predictors = c(
        paste(denominator$requested_predictors, collapse = ";"), ""
      ),
      used_predictors = c(
        paste(denominator$used_predictors, collapse = ";"), ""
      ),
      dropped_constant_predictors = c(
        paste(denominator$dropped_constant_predictors, collapse = ";"), ""
      ),
      prior_history_predictors_allowed = c(
        paste(prior_predictors, collapse = ";"), ""
      ),
      numerator_intercept_only = c(FALSE, TRUE),
      only_previsit_information = TRUE,
      current_or_future_predictors_used = FALSE,
      death_excluded_from_observation_model = TRUE,
      visit_specific_ratio = TRUE,
      prior_visit_ratio_multiplied = FALSE,
      stringsAsFactors = FALSE
    )
  }

  analysis <- data[data$.erw_multinomial_eligible, , drop = FALSE]
  analysis$.erw_weight_raw <- 1
  classified <- analysis$.erw_state %in% c("N", "I")
  analysis$.erw_weight_raw[classified] <-
    analysis$.erw_visit_ratio[classified]
  if (any(!is.finite(analysis$.erw_weight_raw) |
          analysis$.erw_weight_raw <= 0)) {
    stop("N/I/D analysis rows lack valid raw weights.", call. = FALSE)
  }
  analysis$.erw_weight_normalized <- 1
  analysis$.erw_weight_final <- 1
  ess <- function(w) sum(w)^2 / sum(w^2)
  wave_qc <- list()
  for (visit in 1:2) {
    classified_rows <- which(
      analysis$.erw_period == visit & analysis$.erw_state %in% c("N", "I")
    )
    death_rows <- which(
      analysis$.erw_period == visit & analysis$.erw_state == "D"
    )
    if (!length(classified_rows)) {
      stop("Each visit must retain at least one classified N/I outcome.",
           call. = FALSE)
    }
    raw <- analysis$.erw_weight_raw[classified_rows]
    normalized <- raw / mean(raw)
    cut <- stats::quantile(normalized, truncate, names = FALSE, type = 7)
    truncated <- pmin(pmax(normalized, cut[1L]), cut[2L])
    final <- truncated / mean(truncated)
    analysis$.erw_weight_normalized[classified_rows] <- normalized
    analysis$.erw_weight_final[classified_rows] <- final
    if (length(death_rows)) {
      analysis$.erw_weight_raw[death_rows] <- 1
      analysis$.erw_weight_normalized[death_rows] <- 1
      analysis$.erw_weight_final[death_rows] <- 1
    }
    wave_qc[[visit]] <- data.frame(
      marker = marker,
      period_index = visit,
      scheduled_end_wave = ifelse(visit == 1L, 2018L, 2020L),
      classified_N_I_rows_n = length(classified_rows),
      competing_death_rows_n = length(death_rows),
      raw_weight_min = min(raw),
      raw_weight_max = max(raw),
      normalized_pretruncate_mean = mean(normalized),
      normalized_pretruncate_min = min(normalized),
      normalized_pretruncate_p01 = cut[1L],
      normalized_pretruncate_p99 = cut[2L],
      normalized_pretruncate_max = max(normalized),
      truncated_low_n = sum(normalized < cut[1L]),
      truncated_high_n = sum(normalized > cut[2L]),
      final_classified_weight_mean = mean(final),
      final_classified_weight_min = min(final),
      final_classified_weight_max = max(final),
      death_weight_fixed_value = 1,
      all_death_weights_equal_one = if (length(death_rows)) {
        all(analysis$.erw_weight_final[death_rows] == 1)
      } else {
        TRUE
      },
      pretruncate_effective_sample_size = ess(normalized),
      final_effective_sample_size = ess(final),
      stringsAsFactors = FALSE
    )
  }
  wave_qc <- do.call(rbind, wave_qc)
  rownames(wave_qc) <- NULL
  if (any(analysis$.erw_state == "D" &
          analysis$.erw_weight_final != 1)) {
    stop("Competing-death rows must have weight exactly 1.", call. = FALSE)
  }
  weight_qc <- data.frame(
    marker = marker,
    analysis_rows_n = nrow(analysis),
    participants_n = length(unique(analysis$.erw_id)),
    communities_n = length(unique(analysis$.erw_community)),
    classified_N_I_rows_n = sum(classified),
    competing_death_rows_n = sum(analysis$.erw_state == "D"),
    final_weight_min = min(analysis$.erw_weight_final),
    final_weight_max = max(analysis$.erw_weight_final),
    final_weight_mean_all_N_I_D = mean(analysis$.erw_weight_final),
    death_weight_fixed_value = 1,
    visit_specific_conditional_weight = TRUE,
    prior_visit_ratio_multiplied = FALSE,
    numerator_intercept_only = TRUE,
    normalized_within_visit_among_N_I = TRUE,
    truncated_within_visit_among_N_I = TRUE,
    truncation_lower_probability = truncate[1L],
    truncation_upper_probability = truncate[2L],
    stringsAsFactors = FALSE
  )
  model_specification <- do.call(rbind, model_specification)
  rownames(model_specification) <- NULL
  probability_qc <- do.call(rbind, probability_qc)
  rownames(probability_qc) <- NULL
  output <- list(
    protected_analysis_data = analysis,
    protected_weight_spine = data,
    probability_diagnostics = probability_qc,
    wave_weight_diagnostics = wave_qc,
    weight_diagnostics = weight_qc,
    model_specification = model_specification,
    state_mapping_qc = prepared$state_mapping_qc,
    aggregate_flow = prepared$aggregate_flow,
    structural_history_diagnostics =
      prepared$structural_history_diagnostics,
    standardization_contract = prepared$standardization_contract,
    weight_contract = list(
      version = "event-retention-ipow-weight-v1",
      marker = marker,
      covariates = .erw_locked_covariates,
      denominator_baseline_predictors = baseline_predictors,
      denominator_history_predictors_by_period = list(
        `1` = character(), `2` = .erw_prior_history_predictors
      ),
      numerator_predictors = character(),
      numerator_intercept_only = TRUE,
      observation_model_risk_states = c("N", "I", "C", "M", "U"),
      observed_classification_states = c("N", "I"),
      alive_unclassified_states = c("C", "M"),
      vital_status_unresolved_states = "U",
      unclassified_or_vital_status_unresolved_states = c("C", "M", "U"),
      death_excluded_from_observation_model = TRUE,
      death_retained_in_multinomial = TRUE,
      death_weight_fixed_value = 1,
      multinomial_states = c("N", "I", "D"),
      visit_specific_conditional_weight = TRUE,
      prior_visit_ratio_multiplied = FALSE,
      normalization_scope = "within visit among classified N/I rows",
      truncation_scope = "within visit among classified N/I rows",
      truncation_probabilities = as.numeric(truncate),
      current_or_future_predictors_used = FALSE,
      process_history_action = "audit then exclude exact redundancy",
      analysis_participant_community_mapping_sha256 = .erw_mapping_sha256(
        analysis$.erw_id, analysis$.erw_community
      ),
      participant_rows_written = FALSE,
      participant_rows_printed = FALSE,
      file_io_performed = FALSE,
      source_input_contract = prepared$input_contract
    )
  )
  class(output) <- c("charls_event_retention_ipow", "list")
  output
}

.erw_build_model_data <- function(weighted) {
  data <- weighted$protected_analysis_data
  model <- data.frame(
    .erw_outcome = factor(data$.erw_state, levels = c("N", "I", "D")),
    .erw_history = factor(data$.erw_history, levels = .erw_history_levels),
    .erw_exposure_z = data$.erw_exposure_z,
    .erw_landmark_cognition = data$.erw_landmark_cognition,
    .erw_weight = data$.erw_weight_final,
    stringsAsFactors = FALSE
  )
  covariate_map <- data.frame(
    internal = sprintf(".erw_cov_%03d", seq_along(.erw_locked_covariates)),
    original = .erw_locked_covariates,
    stringsAsFactors = FALSE
  )
  for (j in seq_len(nrow(covariate_map))) {
    model[[covariate_map$internal[j]]] <-
      data[[covariate_map$original[j]]]
  }
  formula <- stats::reformulate(
    c(
      ".erw_history", ".erw_exposure_z", ".erw_landmark_cognition",
      covariate_map$internal
    ),
    response = ".erw_outcome"
  )
  environment(formula) <- baseenv()
  frame <- stats::model.frame(
    formula, data = model, na.action = stats::na.fail,
    drop.unused.levels = FALSE
  )
  design <- stats::model.matrix(formula, frame)
  if (nrow(design) <= ncol(design) || qr(design)$rank != ncol(design)) {
    stop("Weighted N/I/D multinomial design is rank deficient or too large.",
         call. = FALSE)
  }
  state_counts <- table(model$.erw_outcome)
  history_counts <- table(model$.erw_history)
  if (any(state_counts == 0L) || any(history_counts == 0L)) {
    stop("Every N/I/D state and all three history strata must be represented.",
         call. = FALSE)
  }
  list(
    data = model,
    formula = formula,
    design_columns = colnames(design),
    covariate_map = covariate_map,
    state_counts = state_counts,
    history_counts = history_counts
  )
}

.erw_fit_nnet <- function(model, weights = model$data$.erw_weight) {
  if (!suppressWarnings(requireNamespace("nnet", quietly = TRUE))) {
    stop("Package `nnet` is required for the weighted multinomial model.",
         call. = FALSE)
  }
  if (!is.numeric(weights) || length(weights) != nrow(model$data) ||
      any(!is.finite(weights) | weights <= 0)) {
    stop("Multinomial weights must be finite, positive, and row-aligned.",
         call. = FALSE)
  }
  fit_data <- model$data
  fit_data$.erw_fit_weight <- as.numeric(weights)
  warnings <- character()
  fit <- withCallingHandlers(
    nnet::multinom(
      model$formula,
      data = fit_data,
      weights = .erw_fit_weight,
      trace = FALSE,
      Hess = TRUE,
      model = TRUE,
      maxit = 1000,
      MaxNWts = max(1000L, 20L * length(model$design_columns))
    ),
    warning = function(warning) {
      warnings <<- unique(c(warnings, conditionMessage(warning)))
      invokeRestart("muffleWarning")
    }
  )
  coefficient <- stats::coef(fit)
  covariance <- stats::vcov(fit)
  if (!identical(fit$convergence, 0L) || length(warnings) ||
      any(!is.finite(coefficient)) || any(!is.finite(covariance))) {
    stop("Weighted multinomial fit failed convergence or finite-value gates.",
         call. = FALSE)
  }
  list(fit = fit, warnings = warnings)
}

.erw_beta_row <- function(
    fit, model, cluster, cluster_level, conf_level) {
  if (!suppressWarnings(requireNamespace("sandwich", quietly = TRUE))) {
    stop("Package `sandwich` is required for cluster-robust inference.",
         call. = FALSE)
  }
  cluster <- as.character(cluster)
  clusters_n <- length(unique(cluster))
  if (length(cluster) != nrow(model$data) || anyNA(cluster) ||
      any(!nzchar(cluster)) || clusters_n < 2L) {
    stop("Cluster vector is incomplete, misaligned, or underclustered.",
         call. = FALSE)
  }
  covariance <- tryCatch(
    withCallingHandlers(
      sandwich::vcovCL(
        fit, cluster = cluster, type = "HC1", cadjust = TRUE, fix = FALSE
      ),
      warning = function(warning) {
        stop("Cluster covariance warning: ", conditionMessage(warning),
             call. = FALSE)
      }
    ),
    error = function(error) {
      stop("Cluster covariance failed: ", conditionMessage(error),
           call. = FALSE)
    }
  )
  covariance <- as.matrix(covariance)
  target <- "I:.erw_exposure_z"
  coefficient <- stats::coef(fit)
  if (!is.matrix(coefficient) || !"I" %in% rownames(coefficient) ||
      !".erw_exposure_z" %in% colnames(coefficient) ||
      is.null(rownames(covariance)) || !(target %in% rownames(covariance))) {
    stop("The weighted beta_I coefficient is not uniquely addressable.",
         call. = FALSE)
  }
  estimate <- unname(coefficient["I", ".erw_exposure_z"])
  variance <- unname(covariance[target, target])
  if (!is.finite(estimate) || !is.finite(variance) || variance <= 0 ||
      any(!is.finite(covariance)) ||
      !isTRUE(all.equal(
        covariance, t(covariance), tolerance = sqrt(.Machine$double.eps),
        check.attributes = FALSE
      ))) {
    stop("Cluster-robust beta_I covariance failed its matrix contract.",
         call. = FALSE)
  }
  df <- clusters_n - 1L
  se <- sqrt(variance)
  statistic <- estimate / se
  critical <- stats::qt(1 - (1 - conf_level) / 2, df = df)
  community_primary <- identical(cluster_level, "community")
  data.frame(
    estimand = "I_vs_N_exposure",
    units = "log relative odds per 1-SD higher marker TWA",
    estimate = estimate,
    variance = variance,
    cluster_robust_std_error = se,
    df = df,
    statistic = statistic,
    p_value = 2 * stats::pt(abs(statistic), df, lower.tail = FALSE),
    conf_low = estimate - critical * se,
    conf_high = estimate + critical * se,
    odds_ratio = exp(estimate),
    odds_ratio_conf_low = exp(estimate - critical * se),
    odds_ratio_conf_high = exp(estimate + critical * se),
    confidence_level = conf_level,
    inference_role = if (community_primary) {
      "event_retention_ipow_sensitivity_community_primary"
    } else {
      "event_retention_ipow_participant_cluster_sensitivity"
    },
    inference_variant = if (community_primary) {
      "community_cluster_HC1"
    } else {
      "participant_cluster_HC1_sensitivity"
    },
    cluster_level = cluster_level,
    cluster_method = if (community_primary) {
      paste(
        "sandwich::vcovCL one-way communityID-cluster HC1",
        "(cadjust=TRUE, fix=FALSE)"
      )
    } else {
      paste(
        "sandwich::vcovCL one-way participant-cluster HC1 sensitivity",
        "(cadjust=TRUE, fix=FALSE)"
      )
    },
    clusters_n = clusters_n,
    complete_data_df = df,
    complete_data_df_rule = if (community_primary) {
      "G_community - 1"
    } else {
      "N_participant - 1"
    },
    community_labels_returned = FALSE,
    participant_ids_returned = FALSE,
    participant_scores_returned = FALSE,
    participant_rows_returned = FALSE,
    stringsAsFactors = FALSE
  )
}

#' Fit the weighted N/I/D event-retention multinomial sensitivity model.
fit_event_retention_ipow_multinomial <- function(
    weighted, conf_level = 0.95, participant_sensitivity = TRUE) {
  if (!inherits(weighted, "charls_event_retention_ipow")) {
    stop("`weighted` must come from estimate_event_retention_ipow().",
         call. = FALSE)
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("`conf_level` must be strictly between 0 and 1.", call. = FALSE)
  }
  if (!is.logical(participant_sensitivity) ||
      length(participant_sensitivity) != 1L ||
      is.na(participant_sensitivity)) {
    stop("`participant_sensitivity` must be TRUE or FALSE.", call. = FALSE)
  }
  protected <- weighted$protected_analysis_data
  if (!.erw_constant_within_id(
      protected$.erw_community, protected$.erw_id)) {
    stop("Participant-to-community mapping changed before fitting.",
         call. = FALSE)
  }
  model <- .erw_build_model_data(weighted)
  fitted <- .erw_fit_nnet(model)
  community <- .erw_beta_row(
    fitted$fit, model, protected$.erw_community, "community", conf_level
  )
  participant <- if (participant_sensitivity) {
    .erw_beta_row(
      fitted$fit, model, protected$.erw_id, "participant", conf_level
    )
  } else {
    NULL
  }
  coefficients <- stats::coef(fitted$fit)
  coefficient_qc <- data.frame(
    outcome_contrast = rep(rownames(coefficients), each = ncol(coefficients)),
    term = rep(colnames(coefficients), times = nrow(coefficients)),
    estimate = as.numeric(t(coefficients)),
    stringsAsFactors = FALSE
  )
  participant_rows <- !duplicated(protected$.erw_id)
  community_sizes <- table(
    protected$.erw_community[participant_rows], useNA = "no"
  )
  mapping_sha256 <- .erw_mapping_sha256(
    protected$.erw_id, protected$.erw_community
  )
  expected_mapping_sha256 <- weighted$weight_contract$
    analysis_participant_community_mapping_sha256
  if (!identical(mapping_sha256, expected_mapping_sha256)) {
    stop("Protected participant-community mapping fingerprint changed.",
         call. = FALSE)
  }
  fit_qc <- data.frame(
    marker = weighted$weight_contract$marker,
    fitted_rows_n = nrow(model$data),
    fitted_participants_n = length(unique(protected$.erw_id)),
    fitted_communities_n = length(unique(protected$.erw_community)),
    participants_per_community_min_n = min(community_sizes),
    participants_per_community_max_n = max(community_sizes),
    fixed_effect_design_columns_n = length(model$design_columns),
    design_full_rank = TRUE,
    convergence_code = 0L,
    warnings_n = length(fitted$warnings),
    outcome_N_n = unname(model$state_counts["N"]),
    outcome_I_n = unname(model$state_counts["I"]),
    outcome_D_n = unname(model$state_counts["D"]),
    final_weight_min = min(model$data$.erw_weight),
    final_weight_max = max(model$data$.erw_weight),
    community_cluster_HC1_computed = TRUE,
    participant_cluster_HC1_sensitivity_computed = participant_sensitivity,
    participant_rows_returned = FALSE,
    participant_ids_returned = FALSE,
    community_labels_returned = FALSE,
    file_io_performed = FALSE,
    stringsAsFactors = FALSE
  )
  mi_core_contract <- list(
    version = "event-retention-ipow-fit-v1",
    marker = weighted$weight_contract$marker,
    standardization = weighted$standardization_contract,
    covariates = .erw_locked_covariates,
    formula = paste(deparse(model$formula), collapse = " "),
    design_columns = model$design_columns,
    history_levels = .erw_history_levels,
    outcome_levels = c("N", "I", "D"),
    reference_state = "N",
    target = "I:.erw_exposure_z",
    weight_version = weighted$weight_contract$version,
    participant_community_mapping_sha256 = mapping_sha256,
    fitted_participants_n = fit_qc$fitted_participants_n,
    fitted_communities_n = fit_qc$fitted_communities_n,
    participants_per_community_min_n =
      fit_qc$participants_per_community_min_n,
    participants_per_community_max_n =
      fit_qc$participants_per_community_max_n,
    primary_cluster = "communityID",
    primary_cluster_method = community$cluster_method,
    participant_sensitivity_method = if (participant_sensitivity) {
      participant$cluster_method
    } else {
      NA_character_
    },
    included_in_holm_family = FALSE,
    risk_bootstrap_performed = FALSE,
    participant_rows_returned = FALSE,
    participant_ids_returned = FALSE,
    community_labels_returned = FALSE,
    file_io_performed = FALSE
  )
  output <- list(
    primary_community_cluster_beta_I = community,
    participant_cluster_beta_I_sensitivity = participant,
    coefficients = coefficient_qc,
    fit_diagnostics = fit_qc,
    probability_diagnostics = weighted$probability_diagnostics,
    wave_weight_diagnostics = weighted$wave_weight_diagnostics,
    weight_diagnostics = weighted$weight_diagnostics,
    model_specification = weighted$model_specification,
    state_mapping_qc = weighted$state_mapping_qc,
    aggregate_flow = weighted$aggregate_flow,
    structural_history_diagnostics =
      weighted$structural_history_diagnostics,
    mi_core_contract = mi_core_contract,
    sensitivity_contract = data.frame(
      analysis = "B-event retention IPOW sensitivity",
      weighted_multinomial_states = "N;I;D",
      primary_within_imputation_cluster = "communityID",
      participant_cluster_sensitivity = participant_sensitivity,
      included_in_holm_family = FALSE,
      risk_bootstrap_performed = FALSE,
      participant_rows_returned = FALSE,
      participant_ids_returned = FALSE,
      community_labels_returned = FALSE,
      file_io_performed = FALSE,
      stringsAsFactors = FALSE
    )
  )
  class(output) <- c("charls_event_retention_ipow_fit", "list")
  output
}

.erw_rubin_pool <- function(
    estimates, variances, complete_data_df, conf_level) {
  if (length(estimates) < 2L || length(estimates) != length(variances) ||
      any(!is.finite(estimates)) || any(!is.finite(variances)) ||
      any(variances <= 0) || !is.finite(complete_data_df) ||
      complete_data_df <= 0) {
    stop("Invalid event-retention Rubin inputs.", call. = FALSE)
  }
  m <- length(estimates)
  estimate <- mean(estimates)
  within <- mean(variances)
  between <- stats::var(estimates)
  inflation <- (1 + 1 / m) * between
  total <- within + inflation
  lambda <- inflation / total
  old_df <- if (lambda > 0) (m - 1) / lambda^2 else Inf
  observed_df <- (complete_data_df + 1) / (complete_data_df + 3) *
    complete_data_df * (1 - lambda)
  df <- if (is.finite(old_df)) {
    old_df * observed_df / (old_df + observed_df)
  } else {
    observed_df
  }
  if (!is.finite(total) || total <= 0 || !is.finite(df) || df <= 0) {
    stop("Barnard-Rubin total variance or degrees of freedom are invalid.",
         call. = FALSE)
  }
  se <- sqrt(total)
  statistic <- estimate / se
  critical <- stats::qt(1 - (1 - conf_level) / 2, df)
  list(
    m = m,
    estimate = estimate,
    within = within,
    between = between,
    total = total,
    se = se,
    df = df,
    old_df = old_df,
    observed_df = observed_df,
    statistic = statistic,
    p = 2 * stats::pt(abs(statistic), df, lower.tail = FALSE),
    low = estimate - critical * se,
    high = estimate + critical * se,
    fmi = lambda + (2 / (df + 3)) * (1 - lambda),
    mc_error = sqrt(between / m)
  )
}

#' Rubin/Barnard-Rubin pool beta_I for the event-retention IPOW sensitivity.
pool_event_retention_ipow_beta_I <- function(
    fits, conf_level = 0.95, include_participant_sensitivity = TRUE) {
  if (!is.list(fits) || length(fits) < 2L ||
      any(!vapply(
        fits, inherits, logical(1L), "charls_event_retention_ipow_fit"
      ))) {
    stop("`fits` needs at least two event-retention IPOW fits.",
         call. = FALSE)
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("`conf_level` must be strictly between 0 and 1.", call. = FALSE)
  }
  if (!is.logical(include_participant_sensitivity) ||
      length(include_participant_sensitivity) != 1L ||
      is.na(include_participant_sensitivity)) {
    stop("`include_participant_sensitivity` must be TRUE or FALSE.",
         call. = FALSE)
  }
  reference <- fits[[1L]]$mi_core_contract
  if (any(!vapply(
    fits, function(x) identical(x$mi_core_contract, reference), logical(1L)
  ))) {
    stop(
      "Event-retention fits have incompatible MI core or community-mapping ",
      "contracts.", call. = FALSE
    )
  }
  variants <- c(community = "primary_community_cluster_beta_I")
  if (include_participant_sensitivity) {
    if (any(vapply(
      fits, function(x) is.null(x$participant_cluster_beta_I_sensitivity),
      logical(1L)
    ))) {
      stop("Participant-cluster sensitivity is missing in an imputation.",
           call. = FALSE)
    }
    variants <- c(
      variants,
      participant = "participant_cluster_beta_I_sensitivity"
    )
  }
  pooled <- lapply(names(variants), function(variant) {
    rows <- lapply(fits, `[[`, variants[[variant]])
    valid <- vapply(rows, function(x) {
      is.data.frame(x) && nrow(x) == 1L &&
        identical(x$estimand, "I_vs_N_exposure") &&
        is.finite(x$estimate) && is.finite(x$variance) && x$variance > 0 &&
        x$clusters_n >= 2L && x$complete_data_df == x$clusters_n - 1L &&
        !x$participant_ids_returned && !x$participant_rows_returned &&
        !x$community_labels_returned
    }, logical(1L))
    if (!all(valid)) {
      stop("A within-imputation beta_I row violates its pooling contract.",
           call. = FALSE)
    }
    estimates <- vapply(rows, `[[`, numeric(1L), "estimate")
    variances <- vapply(rows, `[[`, numeric(1L), "variance")
    complete_df <- min(vapply(
      rows, `[[`, numeric(1L), "complete_data_df"
    ))
    result <- .erw_rubin_pool(
      estimates, variances, complete_df, conf_level
    )
    data.frame(
      marker = reference$marker,
      analysis = "B-event retention IPOW sensitivity",
      estimand = "I_vs_N_exposure",
      units = "log relative odds per 1-SD higher marker TWA",
      inference_variant = if (variant == "community") {
        "community_cluster_HC1"
      } else {
        "participant_cluster_HC1_sensitivity"
      },
      cluster_level = variant,
      cluster_method = rows[[1L]]$cluster_method,
      complete_data_clusters_n = rows[[1L]]$clusters_n,
      complete_data_df = complete_df,
      complete_data_df_rule = rows[[1L]]$complete_data_df_rule,
      imputations_m = result$m,
      estimate = result$estimate,
      within_variance = result$within,
      between_variance = result$between,
      total_variance = result$total,
      cluster_robust_std_error = result$se,
      df = result$df,
      rubin_old_df = result$old_df,
      observed_data_df = result$observed_df,
      statistic = result$statistic,
      p_value = result$p,
      conf_low = result$low,
      conf_high = result$high,
      odds_ratio = exp(result$estimate),
      odds_ratio_conf_low = exp(result$low),
      odds_ratio_conf_high = exp(result$high),
      fraction_missing_information = result$fmi,
      mi_monte_carlo_error = result$mc_error,
      mi_monte_carlo_error_over_std_error = result$mc_error / result$se,
      df_method = "Barnard-Rubin with conservative cluster complete-data df",
      included_in_holm_family = FALSE,
      risk_bootstrap_performed = FALSE,
      community_labels_returned = FALSE,
      participant_ids_returned = FALSE,
      participant_scores_returned = FALSE,
      participant_rows_returned = FALSE,
      file_io_performed = FALSE,
      stringsAsFactors = FALSE
    )
  })
  output <- do.call(rbind, pooled)
  rownames(output) <- NULL
  class(output) <- c("charls_event_retention_ipow_pooled", class(output))
  output
}

.erw_with_preserved_seed <- function(seed, fun) {
  existed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old <- if (existed) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (existed) {
      assign(".Random.seed", old, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  fun()
}

.erw_synthetic_data <- function(n = 720L) {
  .erw_with_preserved_seed(20260818L, function() {
    id <- sprintf("ERW_SYN_%05d", seq_len(n))
    community <- sprintf("ERW_PSU_%03d", (seq_len(n) - 1L) %% 72L + 1L)
    age <- 50 + (seq_len(n) %% 30L)
    exposure <- as.numeric(scale(
      0.03 * age + stats::rnorm(n), center = TRUE, scale = FALSE
    ))
    cognition <- pmin(20, pmax(7, 15 - 0.04 * (age - 60) +
                                  stats::rnorm(n, sd = 1.2)))
    p1 <- matrix(c(
      0.37, 0.13, 0.08, 0.14, 0.17, 0.11
    ), nrow = n, ncol = 6L, byrow = TRUE)
    state_levels <- c("N", "I", "D", "C", "M", "U")
    draw_state <- function(probability) {
      state_levels[vapply(seq_len(nrow(probability)), function(i) {
        sample.int(6L, 1L, prob = probability[i, ])
      }, integer(1L))]
    }
    first <- draw_state(p1)
    # Force broad state support without changing the randomized remainder.
    first[seq_len(12L)] <- rep(state_levels, each = 2L)
    continuing <- !first %in% c("I", "D")
    n2 <- sum(continuing)
    p2 <- matrix(c(
      0.39, 0.17, 0.10, 0.12, 0.13, 0.09
    ), nrow = n2, ncol = 6L, byrow = TRUE)
    second <- state_levels[vapply(seq_len(n2), function(i) {
      sample.int(6L, 1L, prob = p2[i, ])
    }, integer(1L))]
    second[seq_len(12L)] <- rep(state_levels, each = 2L)
    first_index <- which(continuing)
    rows <- vector("list", n + n2)
    k <- 0L
    for (i in seq_len(n)) {
      k <- k + 1L
      rows[[k]] <- data.frame(
        person = i, period_index = 1L, code = first[i],
        stringsAsFactors = FALSE
      )
      if (continuing[i]) {
        k <- k + 1L
        rows[[k]] <- data.frame(
          person = i, period_index = 2L,
          code = second[match(i, first_index)], stringsAsFactors = FALSE
        )
      }
    }
    grid <- do.call(rbind, rows[seq_len(k)])
    long_state <- stats::setNames(
      names(.erw_state_map), unname(.erw_state_map)
    )
    data <- data.frame(
      ID = id[grid$person],
      communityID = community[grid$person],
      marker = "CHG-WC",
      cohort = "Cohort B-event",
      period_index = grid$period_index,
      scheduled_start_wave = ifelse(grid$period_index == 1L, 2015L, 2018L),
      scheduled_end_wave = ifelse(grid$period_index == 1L, 2018L, 2020L),
      wave_state = unname(long_state[grid$code]),
      impairment_event = grid$code == "I",
      competing_death = grid$code == "D",
      terminal_event = grid$code %in% c("I", "D"),
      baseline_research_defined_cognitive_impairment = FALSE,
      exposure_values_available = TRUE,
      midpoint_event_time_assigned = FALSE,
      exact_event_time_assigned = FALSE,
      marker_value_for_primary_model = 500 + 75 * exposure[grid$person],
      landmark_protocol_harmonized_cognition = cognition[grid$person],
      stringsAsFactors = FALSE
    )
    person <- data.frame(
      age_2011 = age,
      sex = factor(
        sample(c("male", "female"), n, replace = TRUE),
        levels = .erw_locked_factor_levels$sex
      ),
      education_group = factor(
        sample(
          c("no_formal", "primary", "middle_or_above"),
          n, replace = TRUE, prob = c(0.35, 0.4, 0.25)
        ), levels = .erw_locked_factor_levels$education_group
      ),
      urban_residence = factor(
        sample(c("rural", "urban"), n, replace = TRUE,
               prob = c(0.65, 0.35)),
        levels = .erw_locked_factor_levels$urban_residence
      ),
      partnered = stats::runif(n) < 0.78,
      smoking = factor(
        sample(
          c("never", "former", "current"), n, replace = TRUE,
          prob = c(0.55, 0.15, 0.30)
        ),
        levels = .erw_locked_factor_levels$smoking
      ),
      alcohol = factor(
        sample(
          .erw_locked_factor_levels$alcohol, n, replace = TRUE,
          prob = c(0.45, 0.08, 0.22, 0.25)
        ), levels = .erw_locked_factor_levels$alcohol
      ),
      cesd10 = stats::runif(n, 0, 20),
      adl_any_limitation = stats::runif(n) < 0.18,
      hypertension = stats::runif(n) < 0.30,
      diabetes = stats::runif(n) < 0.13,
      heart_problems = stats::runif(n) < 0.12,
      stroke = stats::runif(n) < 0.07,
      stringsAsFactors = FALSE
    )
    for (column in .erw_locked_covariates) {
      data[[column]] <- person[[column]][grid$person]
    }
    data$prior_visit_state <- NA_character_
    data$prior_cognition_filled <- NA_real_
    data$prior_cognition_missing <- NA
    data$prior_visit_month_years <- NA_real_
    data$prior_source_any_response <- NA
    data$prior_proxy_excluded <- NA
    data$prior_process_issue <- NA
    second_rows <- data$period_index == 2L
    prior_code <- first[grid$person[second_rows]]
    data$prior_visit_state[second_rows] <- unname(long_state[prior_code])
    prior_score_missing <- prior_code %in% c("M", "U")
    prior_score <- pmin(
      21, pmax(0, cognition[grid$person[second_rows]] +
                 stats::rnorm(sum(second_rows), sd = 1))
    )
    prior_score[prior_score_missing] <-
      cognition[grid$person[second_rows]][prior_score_missing]
    data$prior_cognition_filled[second_rows] <- prior_score
    data$prior_cognition_missing[second_rows] <- prior_score_missing
    data$prior_visit_month_years[second_rows] <- ifelse(
      prior_code == "U", 0,
      3 + ((grid$person[second_rows] %% 13L) - 6L) / 120
    )
    history_u <- stats::runif(sum(second_rows))
    source_response <- ifelse(
      prior_code == "U", NA,
      ifelse(
        prior_code == "M",
        ifelse(history_u < 0.30, NA, history_u < 0.65),
        prior_code %in% c("N", "C")
      )
    )
    proxy_u <- stats::runif(sum(second_rows))
    proxy <- ifelse(
      prior_code %in% c("M", "U") & proxy_u < 0.55, NA,
      proxy_u > 0.94
    )
    process_issue <- ifelse(
      is.na(source_response), NA,
      ifelse(prior_score_missing, TRUE, FALSE)
    )
    data$prior_source_any_response[second_rows] <- source_response
    data$prior_proxy_excluded[second_rows] <- proxy
    data$prior_process_issue[second_rows] <- process_issue
    data$future_only_cognition <- stats::rnorm(nrow(data))
    data
  })
}

.erw_no_sensitive_payload <- function(x, ids, communities) {
  if (inherits(x, c("multinom", "nnet")) || is.environment(x)) return(FALSE)
  if (is.data.frame(x) && any(names(x) %in% c(
      "ID", ".erw_id", "communityID", ".erw_community"))) {
    return(FALSE)
  }
  if (is.character(x) && any(x %in% c(ids, communities))) return(FALSE)
  if (is.list(x)) {
    return(all(vapply(
      x, .erw_no_sensitive_payload, logical(1L),
      ids = ids, communities = communities
    )))
  }
  TRUE
}

#' Aggregate-only synthetic tests; no real data are read and no output is made.
run_event_retention_ipow_self_tests <- function() {
  synthetic <- .erw_synthetic_data()
  first_rows <- synthetic$period_index == 1L
  exposure <- synthetic$marker_value_for_primary_model[first_rows]
  standardization <- list(
    marker = "CHG-WC",
    exposure = "marker_value_for_primary_model",
    center = mean(exposure),
    scale = stats::sd(exposure),
    reference_n = length(exposure),
    source = "synthetic full B-event landmark risk set"
  )
  ids <- unique(synthetic$ID)
  communities <- unique(synthetic$communityID)
  printed <- capture.output({
    prepared <- prepare_event_retention_ipow(synthetic, standardization)
    weighted <- estimate_event_retention_ipow(prepared)
    fitted <- fit_event_retention_ipow_multinomial(weighted)
  })
  stopifnot(length(printed) == 0L)

  # State mapping, fixed two-dimensional QC grid, and death handling.
  state_levels <- c("N", "I", "D", "C", "M", "U")
  mapped_synthetic_state <- unname(.erw_state_map[synthetic$wave_state])
  expected_states <- table(factor(
    mapped_synthetic_state, levels = state_levels
  ))
  state_qc <- prepared$state_mapping_qc
  state_qc_state <- as.character(state_qc$state)
  state_qc_period <- as.integer(as.character(state_qc$period_index))
  state_qc_key <- paste(state_qc_period, state_qc_state, sep = "|")
  expected_qc_key <- paste(
    rep(1:2, times = length(state_levels)),
    rep(state_levels, each = 2L), sep = "|"
  )
  actual_states <- tapply(
    state_qc$rows_n, state_qc_state, sum
  )
  actual_states <- actual_states[state_levels]
  expected_periods <- table(factor(synthetic$period_index, levels = 1:2))
  actual_periods <- tapply(state_qc$rows_n, state_qc_period, sum)
  protected <- weighted$protected_analysis_data
  stopifnot(
    nrow(state_qc) == 12L,
    identical(names(state_qc), c(
      "period_index", "state", "observation_model_eligible",
      "classification_observed", "multinomial_eligible", "rows_n"
    )),
    anyDuplicated(state_qc_key) == 0L,
    setequal(state_qc_key, expected_qc_key),
    all(!is.na(state_qc$rows_n) & state_qc$rows_n >= 0),
    sum(state_qc$rows_n) == nrow(synthetic),
    identical(as.numeric(actual_periods), as.numeric(expected_periods)),
    identical(as.numeric(expected_states), as.numeric(actual_states)),
    identical(
      state_qc$observation_model_eligible, state_qc_state != "D"
    ),
    identical(
      state_qc$classification_observed, state_qc_state %in% c("N", "I")
    ),
    identical(
      state_qc$multinomial_eligible,
      state_qc_state %in% c("N", "I", "D")
    ),
    all(protected$.erw_state %in% c("N", "I", "D")),
    !any(protected$.erw_state %in% c("C", "M", "U")),
    all(protected$.erw_weight_final[protected$.erw_state == "D"] == 1),
    all(
      (weighted$protected_weight_spine$.erw_state != "D") ==
        weighted$protected_weight_spine$.erw_observation_model_eligible
    )
  )

  # Adversarial regression guard: treating deterministic flags as table
  # dimensions would inflate the complete 2 x 6 grid to 96 rows.
  spine <- prepared$protected_spine
  adversarial_expanded_qc <- as.data.frame(table(
    period_index = factor(spine$.erw_period, levels = 1:2),
    state = factor(spine$.erw_state, levels = state_levels),
    observation_model_eligible = spine$.erw_observation_model_eligible,
    classification_observed = spine$.erw_classification_observed,
    multinomial_eligible = spine$.erw_multinomial_eligible
  ), stringsAsFactors = FALSE, responseName = "rows_n")
  stopifnot(
    nrow(adversarial_expanded_qc) == 96L,
    nrow(state_qc) == 12L
  )

  # A genuinely absent period-state cell remains present with rows_n = zero.
  zero_cell_data <- synthetic
  zero_cell_rows <- zero_cell_data$period_index == 2L &
    unname(.erw_state_map[zero_cell_data$wave_state]) == "U"
  stopifnot(any(zero_cell_rows))
  zero_cell_data$wave_state[zero_cell_rows] <-
    names(.erw_state_map)[unname(.erw_state_map) == "C"]
  zero_cell_prepared <- prepare_event_retention_ipow(
    zero_cell_data, standardization
  )
  zero_cell_qc <- zero_cell_prepared$state_mapping_qc
  zero_cell_match <- as.integer(as.character(zero_cell_qc$period_index)) == 2L &
    as.character(zero_cell_qc$state) == "U"
  stopifnot(
    nrow(zero_cell_qc) == 12L,
    sum(zero_cell_match) == 1L,
    zero_cell_qc$rows_n[zero_cell_match] == 0L,
    zero_cell_qc$observation_model_eligible[zero_cell_match],
    !zero_cell_qc$classification_observed[zero_cell_match],
    !zero_cell_qc$multinomial_eligible[zero_cell_match],
    sum(zero_cell_qc$rows_n) == nrow(zero_cell_data)
  )

  # Exact whitelists make current/future additions inert.
  future_changed <- synthetic
  future_changed$future_only_cognition <-
    rev(future_changed$future_only_cognition) * 1000
  future_prepared <- prepare_event_retention_ipow(
    future_changed, standardization
  )
  future_weighted <- estimate_event_retention_ipow(future_prepared)
  weight_key <- .erw_key(
    weighted$protected_analysis_data$.erw_id,
    weighted$protected_analysis_data$.erw_period
  )
  future_key <- .erw_key(
    future_weighted$protected_analysis_data$.erw_id,
    future_weighted$protected_analysis_data$.erw_period
  )
  future_index <- match(weight_key, future_key)
  stopifnot(
    !anyNA(future_index),
    isTRUE(all.equal(
      weighted$protected_analysis_data$.erw_weight_final,
      future_weighted$protected_analysis_data$.erw_weight_final[future_index],
      tolerance = 0, check.attributes = FALSE
    )),
    all(weighted$model_specification$only_previsit_information),
    !any(weighted$model_specification$current_or_future_predictors_used)
  )

  # A bogus upstream path-product field is ignored; every N/I raw ratio is
  # exactly its own visit numerator divided by its own denominator.
  path_changed <- synthetic
  path_changed$prior_visit_ratio <- seq_len(nrow(path_changed)) * 1000
  path_weighted <- estimate_event_retention_ipow(
    prepare_event_retention_ipow(path_changed, standardization)
  )
  path_key <- .erw_key(
    path_weighted$protected_analysis_data$.erw_id,
    path_weighted$protected_analysis_data$.erw_period
  )
  path_index <- match(weight_key, path_key)
  classified <- weighted$protected_analysis_data$.erw_state %in% c("N", "I")
  own_ratio <- with(
    weighted$protected_analysis_data,
    .erw_numerator_p / .erw_denominator_p
  )
  stopifnot(
    isTRUE(all.equal(
      weighted$protected_analysis_data$.erw_weight_final,
      path_weighted$protected_analysis_data$.erw_weight_final[path_index],
      tolerance = 0, check.attributes = FALSE
    )),
    isTRUE(all.equal(
      weighted$protected_analysis_data$.erw_weight_raw[classified],
      own_ratio[classified], tolerance = 1e-14, check.attributes = FALSE
    )),
    !weighted$weight_contract$prior_visit_ratio_multiplied
  )

  # Unit weights are exactly equivalent to the same unweighted multinomial.
  model <- .erw_build_model_data(weighted)
  unit_weight_fit <- .erw_fit_nnet(model, rep(1, nrow(model$data)))$fit
  unweighted_fit <- nnet::multinom(
    model$formula, data = model$data, trace = FALSE, Hess = TRUE,
    model = TRUE, maxit = 1000,
    MaxNWts = max(1000L, 20L * length(model$design_columns))
  )
  stopifnot(isTRUE(all.equal(
    stats::coef(unit_weight_fit), stats::coef(unweighted_fit),
    tolerance = 1e-10, check.attributes = FALSE
  )))
  rm(unit_weight_fit, unweighted_fit)

  # A participant split across communities fails before fitting.
  split_mapping <- synthetic
  two_row_id <- names(which(table(split_mapping$ID) == 2L))[1L]
  split_rows <- which(split_mapping$ID == two_row_id)
  split_mapping$communityID[split_rows[2L]] <- "ERW_PSU_SPLIT"
  split_error <- try(
    prepare_event_retention_ipow(split_mapping, standardization),
    silent = TRUE
  )
  stopifnot(inherits(split_error, "try-error"))

  # Pooling matches a manual Rubin calculation and refuses mapping drift.
  second_imputation <- synthetic
  changed_ids <- ids[seq(3L, length(ids), by = 17L)]
  second_imputation$cesd10[
    second_imputation$ID %in% changed_ids
  ] <- second_imputation$cesd10[
    second_imputation$ID %in% changed_ids
  ] + 0.35
  second_fit <- fit_event_retention_ipow_multinomial(
    estimate_event_retention_ipow(
      prepare_event_retention_ipow(second_imputation, standardization)
    )
  )
  pooled <- pool_event_retention_ipow_beta_I(list(fitted, second_fit))
  estimates <- c(
    fitted$primary_community_cluster_beta_I$estimate,
    second_fit$primary_community_cluster_beta_I$estimate
  )
  variances <- c(
    fitted$primary_community_cluster_beta_I$variance,
    second_fit$primary_community_cluster_beta_I$variance
  )
  expected_total <- mean(variances) +
    (1 + 1 / length(estimates)) * stats::var(estimates)
  community_pool <- pooled[pooled$cluster_level == "community", , drop = FALSE]
  tampered <- second_fit
  tampered$mi_core_contract$participant_community_mapping_sha256 <-
    paste0("tampered_", tampered$mi_core_contract$
             participant_community_mapping_sha256)
  mapping_pool_error <- try(
    pool_event_retention_ipow_beta_I(list(fitted, tampered)), silent = TRUE
  )
  stopifnot(
    nrow(community_pool) == 1L,
    abs(community_pool$estimate - mean(estimates)) < 1e-12,
    abs(community_pool$total_variance - expected_total) < 1e-12,
    community_pool$df <= community_pool$complete_data_df,
    !community_pool$included_in_holm_family,
    !community_pool$risk_bootstrap_performed,
    inherits(mapping_pool_error, "try-error")
  )

  # Public fit and pooled results are aggregate-only and silent.
  stopifnot(
    .erw_no_sensitive_payload(fitted, ids, communities),
    .erw_no_sensitive_payload(pooled, ids, communities),
    !any(c("fit", "model", "protected_analysis_data", "protected_spine") %in%
           names(fitted)),
    all(!fitted$sensitivity_contract$participant_rows_returned),
    all(!fitted$sensitivity_contract$participant_ids_returned),
    all(!fitted$sensitivity_contract$community_labels_returned),
    all(!fitted$sensitivity_contract$file_io_performed),
    all(!pooled$participant_rows_returned),
    all(!pooled$participant_ids_returned),
    all(!pooled$community_labels_returned),
    all(!pooled$file_io_performed)
  )
  invisible(TRUE)
}
