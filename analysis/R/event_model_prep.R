# Pure participant-wide covariate-imputation preparation for B-event models.
#
# Only the 13 locked baseline adjustment covariates are imputation targets.
# Exposure, cognition, visit-state/history, dates, death, impairment, response,
# eligibility, and identifiers are protected. Functions perform no file I/O,
# fit no event model, and emit no participant-level console output.

.ep_locked_covariates <- c(
  "age_2011", "sex", "education_group", "urban_residence",
  "partnered", "smoking", "alcohol", "cesd10",
  "adl_any_limitation", "hypertension", "diabetes", "heart_problems",
  "stroke"
)

.ep_locked_factor_levels <- list(
  sex = c("male", "female"),
  education_group = c("no_formal", "primary", "middle_or_above"),
  urban_residence = c("rural", "urban"),
  smoking = c("never", "former", "current"),
  alcohol = c(
    "never", "former", "less_than_monthly", "more_than_monthly"
  )
)

.ep_state_map <- c(
  observed_nonimpaired = "N",
  incident_impairment = "I",
  competing_death = "D",
  alive_score_observed_outcome_unclassifiable = "C",
  alive_cognition_unobserved = "M",
  unknown_or_lost = "U"
)

.ep_history_levels <- c(
  "2015N_to_2018",
  "2018N_to_2020",
  "2015N_to_2020_after_C_M_U"
)

.ep_require_columns <- function(data, columns, label) {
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

.ep_column <- function(x, argument) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    stop("`", argument, "` must name one nonblank column.", call. = FALSE)
  }
  x
}

.ep_numeric <- function(x, label, allow_missing = TRUE) {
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

.ep_logical <- function(x, label, allow_missing = TRUE) {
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

.ep_key <- function(id, period = NULL) {
  id <- as.character(id)
  if (is.null(period)) return(paste0(nchar(id), ":", id))
  paste0(nchar(id), ":", id, ":", as.integer(period))
}

.ep_assert_unique <- function(data, columns, label) {
  .ep_require_columns(data, columns, label)
  invalid <- any(vapply(data[columns], function(x) {
    text <- as.character(x)
    anyNA(x) || any(!nzchar(text))
  }, logical(1L)))
  if (invalid || anyDuplicated(data[columns])) {
    stop("`", label, "` has invalid or duplicated keys.", call. = FALSE)
  }
  invisible(TRUE)
}

.ep_value_key <- function(x) {
  value <- if (is.factor(x)) as.character(x) else x
  if (is.numeric(value) || is.integer(value)) {
    return(ifelse(
      is.na(value), "<EP_NA>",
      paste0("<EP_NUM>", sprintf("%.17g", as.numeric(value)))
    ))
  }
  if (is.logical(value)) {
    return(ifelse(
      is.na(value), "<EP_NA>", ifelse(value, "<EP_TRUE>", "<EP_FALSE>")
    ))
  }
  ifelse(is.na(value), "<EP_NA>", paste0("<EP_TEXT>", value))
}

.ep_constant_within_id <- function(data, columns, id) {
  groups <- split(seq_len(nrow(data)), as.character(data[[id]]), drop = TRUE)
  all(vapply(groups, function(rows) {
    all(vapply(columns, function(column) {
      length(unique(.ep_value_key(data[[column]][rows]))) == 1L
    }, logical(1L)))
  }, logical(1L)))
}

.ep_column_equal <- function(x, y, factor_levels = TRUE) {
  if (length(x) != length(y)) return(FALSE)
  if (factor_levels && (is.factor(x) || is.factor(y))) {
    if (!is.factor(x) || !is.factor(y) || !identical(levels(x), levels(y))) {
      return(FALSE)
    }
  }
  identical(.ep_value_key(x), .ep_value_key(y))
}

.ep_frame_equal <- function(x, y) {
  if (!is.data.frame(x) || !is.data.frame(y) ||
      !identical(names(x), names(y)) || nrow(x) != nrow(y)) {
    return(FALSE)
  }
  all(vapply(names(x), function(column) {
    .ep_column_equal(x[[column]], y[[column]])
  }, logical(1L)))
}

.ep_validate_covariate <- function(x, column) {
  allowed <- is.numeric(x) || is.integer(x) || is.logical(x) ||
    is.factor(x) || is.character(x)
  if (!allowed || is.list(x) || is.matrix(x) || is.data.frame(x) ||
      inherits(x, "Date") || inherits(x, "POSIXt") || is.ordered(x)) {
    stop(
      "Covariate `", column,
      "` must be numeric, logical, character, or an unordered factor.",
      call. = FALSE
    )
  }
  if (is.numeric(x) && any(is.infinite(x))) {
    stop("Covariate `", column, "` contains infinity.", call. = FALSE)
  }
  invisible(TRUE)
}

.ep_normalize_targets <- function(participant, covariates) {
  for (column in covariates) {
    .ep_validate_covariate(participant[[column]], column)
    if (column %in% names(.ep_locked_factor_levels)) {
      original <- participant[[column]]
      normalized <- factor(
        as.character(original), levels = .ep_locked_factor_levels[[column]]
      )
      if (any(!is.na(original) & is.na(normalized))) {
        stop("Covariate `", column, "` is outside its locked levels.",
             call. = FALSE)
      }
      participant[[column]] <- normalized
    }
  }
  participant
}

.ep_factor_contract <- function(participant, covariates) {
  types <- stats::setNames(character(length(covariates)), covariates)
  level_contract <- list()
  for (column in covariates) {
    x <- participant[[column]]
    categorical <- is.factor(x) || is.character(x) || is.logical(x)
    types[column] <- if (categorical) "factor" else "numeric"
    if (categorical) {
      level <- if (column %in% names(.ep_locked_factor_levels)) {
        .ep_locked_factor_levels[[column]]
      } else if (is.logical(x)) {
        c("FALSE", "TRUE")
      } else if (is.factor(x)) {
        levels(x)
      } else {
        sort(unique(as.character(x[!is.na(x)])), method = "radix")
      }
      if (!is.character(level) || length(level) < 2L || anyNA(level) ||
          any(!nzchar(level)) || anyDuplicated(level)) {
        stop("Categorical covariate `", column,
             "` lacks a valid frozen level contract.", call. = FALSE)
      }
      level_contract[[column]] <- unname(level)
    }
  }
  output <- list(covariate_types = types, factor_levels = level_contract)
  class(output) <- c("charls_event_factor_level_contract", "list")
  output
}

.ep_validate_standardization <- function(standardization, exposure, marker) {
  if (!is.list(standardization) ||
      !all(c("marker", "center", "scale") %in% names(standardization)) ||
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
      (!is.character(standardization$exposure) ||
       length(standardization$exposure) != 1L ||
       !identical(standardization$exposure, exposure))) {
    stop("Frozen standardization belongs to another exposure column.",
         call. = FALSE)
  }
  standardization
}

.ep_state_code <- function(x) {
  state <- as.character(x)
  if (anyNA(state) || any(!state %in% names(.ep_state_map))) {
    stop("B-event input contains a missing or unrecognized visit state.",
         call. = FALSE)
  }
  unname(.ep_state_map[state])
}

.ep_select_marker <- function(data, marker, marker_column) {
  marker_value <- as.character(data[[marker_column]])
  selected <- which(!is.na(marker_value) & marker_value == marker)
  output <- data[selected, , drop = FALSE]
  rownames(output) <- NULL
  if (!nrow(output)) {
    stop("No B-event rows exist for marker `", marker, "`.", call. = FALSE)
  }
  output
}

.ep_validate_event_process <- function(
    data, id, period, state, landmark_cognition, exposure) {
  id_value <- as.character(data[[id]])
  period_value <- .ep_numeric(data[[period]], period, allow_missing = FALSE)
  state_code <- .ep_state_code(data[[state]])
  if (anyNA(id_value) || any(!nzchar(id_value)) ||
      any(!period_value %in% c(1, 2))) {
    stop("B-event participant keys or periods are invalid.", call. = FALSE)
  }
  key_frame <- data.frame(
    id = id_value, period = as.integer(period_value), stringsAsFactors = FALSE
  )
  if (anyDuplicated(key_frame)) {
    stop("B-event participant-period keys are duplicated.", call. = FALSE)
  }
  groups <- split(seq_len(nrow(data)), id_value, drop = TRUE)
  valid_process <- vapply(groups, function(rows) {
    p <- period_value[rows]
    s <- state_code[rows]
    has_first <- sum(p == 1) == 1L
    first <- s[p == 1]
    has_second <- sum(p == 2) == 1L
    expected_second <- length(first) == 1L && !first %in% c("I", "D")
    has_first && identical(has_second, expected_second)
  }, logical(1L))
  if (any(!valid_process)) {
    stop("B-event rows violate landmark entry or absorbing-state chronology.",
         call. = FALSE)
  }
  scheduled_start <- .ep_numeric(
    data$scheduled_start_wave, "scheduled_start_wave", FALSE
  )
  scheduled_end <- .ep_numeric(
    data$scheduled_end_wave, "scheduled_end_wave", FALSE
  )
  if (any(scheduled_start != ifelse(period_value == 1, 2015, 2018)) ||
      any(scheduled_end != ifelse(period_value == 1, 2018, 2020))) {
    stop("B-event period indices disagree with scheduled visits.",
         call. = FALSE)
  }
  impairment <- .ep_logical(data$impairment_event, "impairment_event", FALSE)
  death <- .ep_logical(data$competing_death, "competing_death", FALSE)
  terminal <- .ep_logical(data$terminal_event, "terminal_event", FALSE)
  observed <- .ep_logical(data$state_observed, "state_observed", FALSE)
  if (any(impairment != (state_code == "I")) ||
      any(death != (state_code == "D")) ||
      any(terminal != (impairment | death)) ||
      any(observed != (state_code != "U"))) {
    stop("B-event state and event/observation flags disagree.", call. = FALSE)
  }
  cognition_available <- .ep_logical(
    data$cognition_score_available, "cognition_score_available", FALSE
  )
  classification_available <- .ep_logical(
    data$outcome_classification_available,
    "outcome_classification_available", FALSE
  )
  expected_cognition <- state_code %in% c("N", "I", "C")
  expected_classification <- state_code %in% c("N", "I")
  if (any(cognition_available != expected_cognition) ||
      any(classification_available != expected_classification)) {
    stop("B-event cognition/classification flags disagree with visit state.",
         call. = FALSE)
  }
  known_alive <- .ep_logical(
    data$known_alive_at_period_end, "known_alive_at_period_end", TRUE
  )
  expected_alive <- ifelse(
    state_code == "D", FALSE, ifelse(state_code == "U", NA, TRUE)
  )
  alive_mismatch <- is.na(known_alive) != is.na(expected_alive)
  alive_mismatch[!alive_mismatch & !is.na(expected_alive)] <-
    known_alive[!alive_mismatch & !is.na(expected_alive)] !=
      expected_alive[!alive_mismatch & !is.na(expected_alive)]
  if (any(alive_mismatch)) {
    stop("Known-alive status disagrees with the locked visit state.",
         call. = FALSE)
  }
  tracking_available <- .ep_logical(
    data$tracking_status_available, "tracking_status_available", FALSE
  )
  if (any(!tracking_available[state_code %in% c("M", "D")]) ||
      any(tracking_available[state_code == "U"])) {
    stop("Tracking availability disagrees with death/nonresponse state.",
         call. = FALSE)
  }
  state_time <- .ep_numeric(data$state_time_years, "state_time_years", TRUE)
  if (any(is.finite(state_time) != (state_code != "U"))) {
    stop("Observed state/visit times disagree with the response state.",
         call. = FALSE)
  }
  baseline_impaired <- .ep_logical(
    data$baseline_research_defined_cognitive_impairment,
    "baseline_research_defined_cognitive_impairment", FALSE
  )
  exposure_available <- .ep_logical(
    data$exposure_values_available, "exposure_values_available", FALSE
  )
  midpoint <- .ep_logical(
    data$midpoint_event_time_assigned, "midpoint_event_time_assigned", FALSE
  )
  exact <- .ep_logical(
    data$exact_event_time_assigned, "exact_event_time_assigned", FALSE
  )
  if (any(baseline_impaired) || any(!exposure_available)) {
    stop("B-event eligibility/exposure protection flags are invalid.",
         call. = FALSE)
  }
  if (any(midpoint) || any(exact)) {
    stop("Invented midpoint or exact event times are prohibited.",
         call. = FALSE)
  }
  exposure_value <- .ep_numeric(data[[exposure]], exposure, FALSE)
  cognition_value <- .ep_numeric(
    data[[landmark_cognition]], landmark_cognition, FALSE
  )
  if (any(cognition_value < 0 | cognition_value > 21)) {
    stop("Exact 2015 cognition must lie within 0-21.", call. = FALSE)
  }
  list(
    id = id_value,
    period = as.integer(period_value),
    state = state_code,
    state_time = state_time,
    exposure = exposure_value,
    cognition = cognition_value
  )
}

.ep_trajectory_levels <- function() {
  nonterminal_first <- c("N", "C", "M", "U")
  second <- c("N", "I", "D", "C", "M", "U")
  c(
    "2018_I__absorbed", "2018_D__absorbed",
    unlist(lapply(nonterminal_first, function(first) {
      history <- if (first == "N") {
        .ep_history_levels[2L]
      } else {
        .ep_history_levels[3L]
      }
      paste0("2018_", first, "__", history, "__2020_", second)
    }), use.names = FALSE)
  )
}

.ep_make_trajectory <- function(first_state, second_state) {
  first <- first_state
  second <- second_state
  value <- character(length(first))
  absorbed <- first %in% c("I", "D")
  value[absorbed] <- paste0("2018_", first[absorbed], "__absorbed")
  continuing <- !absorbed
  history <- ifelse(
    first[continuing] == "N",
    .ep_history_levels[2L], .ep_history_levels[3L]
  )
  if (anyNA(second[continuing])) {
    stop("A nonterminal 2018 state lacks its required 2020 state.",
         call. = FALSE)
  }
  value[continuing] <- paste0(
    "2018_", first[continuing], "__", history,
    "__2020_", second[continuing]
  )
  output <- factor(value, levels = .ep_trajectory_levels())
  if (anyNA(output)) {
    stop("The B-event state/history trajectory is invalid.", call. = FALSE)
  }
  output
}

#' Construct marker-specific participant-wide input for covariate-only MI.
prepare_b_event_imputation_frame <- function(
    b_event_person_period,
    standardization,
    marker = "CHG-WC",
    covariates = .ep_locked_covariates,
    id = "ID",
    marker_column = "marker",
    period = "period_index",
    state = "wave_state",
    exposure = "marker_value_for_primary_model",
    landmark_cognition = "landmark_protocol_harmonized_cognition") {
  id <- .ep_column(id, "id")
  marker_column <- .ep_column(marker_column, "marker_column")
  period <- .ep_column(period, "period")
  state <- .ep_column(state, "state")
  exposure <- .ep_column(exposure, "exposure")
  landmark_cognition <- .ep_column(
    landmark_cognition, "landmark_cognition"
  )
  if (!is.character(marker) || length(marker) != 1L || is.na(marker) ||
      !nzchar(marker)) {
    stop("`marker` must be one nonblank marker label.", call. = FALSE)
  }
  if (!identical(covariates, .ep_locked_covariates)) {
    stop("The event MI targets must be the locked 13 covariates in order.",
         call. = FALSE)
  }
  required <- unique(c(
    id, marker_column, "cohort", period, state, exposure,
    landmark_cognition, covariates, "scheduled_start_wave",
    "scheduled_end_wave", "state_time_years", "state_observed",
    "known_alive_at_period_end", "tracking_status_available",
    "cognition_score_available", "outcome_classification_available",
    "analysis_interval_available", "ascertainment_interval_start_years",
    "ascertainment_interval_end_years", "impairment_event",
    "competing_death", "terminal_event", "exact_event_time_assigned",
    "midpoint_event_time_assigned",
    "baseline_research_defined_cognitive_impairment",
    "exposure_values_available"
  ))
  .ep_require_columns(
    b_event_person_period, required, "b_event_person_period"
  )
  if (anyDuplicated(tolower(names(b_event_person_period)))) {
    stop("B-event input has case-insensitively duplicated column names.",
         call. = FALSE)
  }
  data <- .ep_select_marker(b_event_person_period, marker, marker_column)
  if (anyNA(data$cohort) ||
      any(as.character(data$cohort) != "Cohort B-event")) {
    stop("Selected input contains rows outside Cohort B-event.",
         call. = FALSE)
  }
  standardization <- .ep_validate_standardization(
    standardization, exposure, marker
  )
  process <- .ep_validate_event_process(
    data, id, period, state, landmark_cognition, exposure
  )
  constant_columns <- c(exposure, landmark_cognition, covariates)
  for (column in covariates) {
    .ep_validate_covariate(data[[column]], column)
  }
  if (!.ep_constant_within_id(data, constant_columns, id)) {
    stop("Exposure, landmark cognition, or a baseline covariate varies by ID.",
         call. = FALSE)
  }

  ids <- sort(unique(process$id), method = "radix")
  row_key <- .ep_key(process$id, process$period)
  first <- match(.ep_key(ids, rep(1L, length(ids))), row_key)
  second <- match(.ep_key(ids, rep(2L, length(ids))), row_key)
  if (anyNA(first)) {
    stop("Every event participant must have a 2018 period row.",
         call. = FALSE)
  }
  raw_exposure <- process$exposure[first]
  exposure_z <- (raw_exposure - standardization$center) /
    standardization$scale
  if (any(!is.finite(exposure_z))) {
    stop("Frozen standardized event exposure is nonfinite.", call. = FALSE)
  }
  first_state <- process$state[first]
  second_state <- rep(NA_character_, length(ids))
  second_state[!is.na(second)] <- process$state[second[!is.na(second)]]

  participant <- data.frame(ID = ids, stringsAsFactors = FALSE)
  if (id != "ID") names(participant)[1L] <- id
  for (column in covariates) {
    participant[[column]] <- data[[column]][first]
  }
  participant <- .ep_normalize_targets(participant, covariates)
  participant$exposure_z <- exposure_z
  participant$landmark_cognition_2015 <- process$cognition[first]
  participant$event_state_history_trajectory <- .ep_make_trajectory(
    first_state, second_state
  )
  state_time <- process$state_time
  participant$visit_time_years_2018 <- state_time[first]
  participant$visit_time_years_2020 <- NA_real_
  participant$visit_time_years_2020[!is.na(second)] <-
    state_time[second[!is.na(second)]]
  predictor_columns <- c(
    "exposure_z", "landmark_cognition_2015",
    "event_state_history_trajectory",
    "visit_time_years_2018", "visit_time_years_2020"
  )
  participant <- participant[, c(id, covariates, predictor_columns), drop = FALSE]
  rownames(participant) <- NULL
  factor_contract <- .ep_factor_contract(participant, covariates)
  state_count <- table(factor(
    process$state, levels = c("N", "I", "D", "C", "M", "U")
  ))
  aggregate_qc <- data.frame(
    marker = marker,
    participants_n = length(ids),
    person_period_rows_n = nrow(data),
    period_2018_rows_n = sum(process$period == 1L),
    period_2020_rows_n = sum(process$period == 2L),
    state_N_rows_n = unname(state_count["N"]),
    state_I_rows_n = unname(state_count["I"]),
    state_D_rows_n = unname(state_count["D"]),
    state_C_rows_n = unname(state_count["C"]),
    state_M_rows_n = unname(state_count["M"]),
    state_U_rows_n = unname(state_count["U"]),
    visit_time_2018_observed_n = sum(
      is.finite(participant$visit_time_years_2018)
    ),
    visit_time_2020_observed_n = sum(
      is.finite(participant$visit_time_years_2020)
    ),
    baseline_covariate_missing_cells_n = sum(vapply(
      participant[covariates], function(x) sum(is.na(x)), integer(1L)
    )),
    stringsAsFactors = FALSE
  )
  input_contract <- list(
    id = id,
    marker_column = marker_column,
    period = period,
    state = state,
    exposure = exposure,
    landmark_cognition = landmark_cognition,
    covariates = covariates,
    marker = marker
  )
  id_columns <- c(id, "ID", "householdID", "communityID")
  id_columns <- id_columns[!duplicated(tolower(id_columns))]
  output <- list(
    participant_data = participant,
    impute_columns = covariates,
    predictor_columns = predictor_columns,
    id_column = id,
    id_columns = id_columns,
    factor_level_contract = factor_contract,
    standardization_contract = standardization,
    input_contract = input_contract,
    imputation_options = list(
      add_protected_missing_indicators = FALSE,
      standardize_numeric_predictors = TRUE
    ),
    auxiliary_dictionary = data.frame(
      variable = predictor_columns,
      role = c(
        "externally frozen marker-specific exposure Z",
        "exact observed 2015 landmark cognition",
        paste(
          "2018/2020 modeled state trajectory with I/D absorbing,",
          "C/M/U retained separately, and locked three-level history"
        ),
        "observed 2018 state/visit time in years from landmark",
        "observed 2020 state/visit time in years from landmark"
      ),
      imputation_role = "protected_predictor_not_imputed",
      stringsAsFactors = FALSE
    ),
    aggregate_qc = aggregate_qc,
    specification = data.frame(
      participant_wide_before_long_imputation = TRUE,
      targets_are_exactly_13_baseline_covariates = TRUE,
      exposure_imputed = FALSE,
      cognition_imputed = FALSE,
      visit_state_or_history_imputed = FALSE,
      death_or_impairment_imputed = FALSE,
      eligibility_imputed = FALSE,
      identifiers_used_as_predictors = FALSE,
      automatic_protected_missing_indicators = FALSE,
      response_missingness_encoded_in_state_history_trajectory = TRUE,
      C_and_M_preserved_separately_in_person_period_spine = TRUE,
      C_and_M_preserved_separately_in_imputation_trajectory = TRUE,
      participant_rows_for_persistence = FALSE,
      stringsAsFactors = FALSE
    )
  )
  class(output) <- c("charls_event_imputation_prep", "list")
  output
}

.ep_validate_preparation <- function(preparation) {
  required <- c(
    "participant_data", "impute_columns", "predictor_columns", "id_column",
    "id_columns", "factor_level_contract", "standardization_contract",
    "input_contract", "imputation_options"
  )
  if (!inherits(preparation, "charls_event_imputation_prep") ||
      !is.list(preparation) || !all(required %in% names(preparation)) ||
      !identical(preparation$impute_columns, .ep_locked_covariates) ||
      !identical(preparation$input_contract$covariates,
                 .ep_locked_covariates) ||
      !identical(
        preparation$imputation_options$add_protected_missing_indicators,
        FALSE
      ) ||
      !identical(
        preparation$imputation_options$standardize_numeric_predictors,
        TRUE
      )) {
    stop("`preparation` is not a current event MI preparation result.",
         call. = FALSE)
  }
  contract <- preparation$factor_level_contract
  if (!inherits(contract, "charls_event_factor_level_contract") ||
      !is.list(contract) ||
      !all(c("covariate_types", "factor_levels") %in% names(contract)) ||
      !identical(names(contract$covariate_types), .ep_locked_covariates)) {
    stop("The event factor-level contract is invalid.", call. = FALSE)
  }
  invisible(TRUE)
}

.ep_restore_completed_target <- function(x, template, column, contract) {
  expected_type <- unname(contract$covariate_types[column])
  if (expected_type == "factor") {
    level <- contract$factor_levels[[column]]
    if (is.logical(template)) {
      text <- toupper(as.character(x))
      output <- ifelse(
        text %in% c("TRUE", "1"), TRUE,
        ifelse(text %in% c("FALSE", "0"), FALSE, NA)
      )
      if (anyNA(output)) {
        stop("Completed logical covariate `", column, "` is invalid.",
             call. = FALSE)
      }
      return(as.logical(output))
    }
    output <- factor(as.character(x), levels = level)
    if (anyNA(output)) {
      stop("Completed factor covariate `", column,
           "` is outside its frozen levels.", call. = FALSE)
    }
    return(output)
  }
  if ((!is.numeric(x) && !is.integer(x)) || is.factor(x)) {
    stop("Completed numeric covariate `", column, "` has changed type.",
         call. = FALSE)
  }
  output <- as.numeric(x)
  if (any(!is.finite(output))) {
    stop("Completed numeric covariate `", column, "` is nonfinite.",
         call. = FALSE)
  }
  if (is.integer(template)) return(as.integer(round(output)))
  output
}

#' Safely attach one completed participant covariate set to B-event rows.
attach_completed_event_covariates <- function(
    b_event_person_period,
    completed_participants,
    preparation) {
  .ep_validate_preparation(preparation)
  input <- preparation$input_contract
  current <- prepare_b_event_imputation_frame(
    b_event_person_period = b_event_person_period,
    standardization = preparation$standardization_contract,
    marker = input$marker,
    covariates = input$covariates,
    id = input$id,
    marker_column = input$marker_column,
    period = input$period,
    state = input$state,
    exposure = input$exposure,
    landmark_cognition = input$landmark_cognition
  )
  if (!.ep_frame_equal(
    current$participant_data, preparation$participant_data
  ) ||
      !identical(current$factor_level_contract,
                 preparation$factor_level_contract)) {
    stop("B-event source data do not reproduce the prepared MI contract.",
         call. = FALSE)
  }
  required <- c(
    input$id, preparation$impute_columns, preparation$predictor_columns
  )
  .ep_require_columns(
    completed_participants, required, "completed_participants"
  )
  .ep_assert_unique(completed_participants, input$id,
                    "completed_participants")
  expected_id <- as.character(current$participant_data[[input$id]])
  completed_id <- as.character(completed_participants[[input$id]])
  if (!setequal(expected_id, completed_id)) {
    stop("Completed covariates do not cover exactly the event participants.",
         call. = FALSE)
  }
  completed_index <- match(expected_id, completed_id)
  completed <- completed_participants[completed_index, , drop = FALSE]
  for (column in preparation$predictor_columns) {
    if (!.ep_column_equal(
      completed[[column]], current$participant_data[[column]]
    )) {
      stop("Protected imputation predictor `", column,
           "` changed in the completed data.", call. = FALSE)
    }
  }
  restored <- list()
  for (column in preparation$impute_columns) {
    restored[[column]] <- .ep_restore_completed_target(
      completed[[column]], current$participant_data[[column]], column,
      preparation$factor_level_contract
    )
    observed <- !is.na(current$participant_data[[column]])
    if (any(observed) && !.ep_column_equal(
      restored[[column]][observed],
      current$participant_data[[column]][observed],
      factor_levels = FALSE
    )) {
      stop("Observed baseline covariate `", column,
           "` changed during completion.", call. = FALSE)
    }
  }

  source <- .ep_select_marker(
    b_event_person_period, input$marker, input$marker_column
  )
  protected_columns <- setdiff(names(source), preparation$impute_columns)
  protected_before <- source[protected_columns]
  source_id <- as.character(source[[input$id]])
  participant_index <- match(source_id, expected_id)
  if (anyNA(participant_index)) {
    stop("A person-period row lacks a completed participant.", call. = FALSE)
  }
  output <- source
  for (column in preparation$impute_columns) {
    output[[column]] <- restored[[column]][participant_index]
  }
  if (!identical(protected_before, output[protected_columns])) {
    stop("A protected B-event spine field changed during attachment.",
         call. = FALSE)
  }
  if (nrow(output) != nrow(source) ||
      !identical(
        .ep_key(output[[input$id]], output[[input$period]]),
        .ep_key(source[[input$id]], source[[input$period]])
      ) ||
      any(vapply(output[preparation$impute_columns], anyNA, logical(1L))) ||
      !.ep_constant_within_id(
        output, preparation$impute_columns, input$id
      )) {
    stop("Completed B-event rows fail spine or covariate integrity checks.",
         call. = FALSE)
  }
  rownames(output) <- NULL
  output
}

#' Attach every safe completed set returned by run_locked_covariate_imputation.
attach_event_covariate_imputations <- function(
    b_event_person_period,
    imputation_result,
    preparation) {
  if (!inherits(imputation_result, "charls_covariate_imputation") ||
      !is.list(imputation_result) ||
      !is.list(imputation_result$completed) ||
      !length(imputation_result$completed) ||
      any(!vapply(imputation_result$completed, is.data.frame, logical(1L)))) {
    stop(
      "`imputation_result` must come from run_locked_covariate_imputation().",
      call. = FALSE
    )
  }
  output <- lapply(imputation_result$completed, function(completed) {
    attach_completed_event_covariates(
      b_event_person_period, completed, preparation
    )
  })
  class(output) <- c("charls_event_completed_imputations", "list")
  output
}

.ep_synthetic_event_data <- function(n = 240L) {
  ids <- sprintf("%012d", seq_len(n))
  first_pattern <- c("N", "C", "M", "U", "I", "D")
  second_pattern <- c("N", "I", "D", "C", "M", "U")
  first <- first_pattern[(seq_len(n) - 1L) %% length(first_pattern) + 1L]
  second <- second_pattern[
    ((seq_len(n) - 1L) %/% length(first_pattern)) %%
      length(second_pattern) + 1L
  ]
  rows <- vector("list", 2L * n)
  row_index <- 0L
  for (i in seq_len(n)) {
    periods <- if (first[i] %in% c("I", "D")) 1L else 1:2
    for (p in periods) {
      row_index <- row_index + 1L
      code <- if (p == 1L) first[i] else second[i]
      rows[[row_index]] <- data.frame(
        ID = ids[i], period_index = p, code = code,
        person_index = i, stringsAsFactors = FALSE
      )
    }
  }
  data <- do.call(rbind, rows[seq_len(row_index)])
  code_to_state <- stats::setNames(names(.ep_state_map), .ep_state_map)
  data$marker <- "CHG-WC"
  data$cohort <- "Cohort B-event"
  data$scheduled_start_wave <- ifelse(data$period_index == 1L, 2015L, 2018L)
  data$scheduled_end_wave <- ifelse(data$period_index == 1L, 2018L, 2020L)
  jitter <- ((data$person_index %% 13L) - 6L) / 120
  data$state_time_years <- ifelse(data$period_index == 1L, 3, 5) + jitter
  data$state_time_years[data$code == "U"] <- NA_real_
  data$wave_state <- unname(code_to_state[data$code])
  data$state_observed <- data$code != "U"
  data$known_alive_at_period_end <- ifelse(
    data$code == "D", FALSE, ifelse(data$code == "U", NA, TRUE)
  )
  data$tracking_status_available <- data$code != "U"
  data$cognition_score_available <- data$code %in% c("N", "I", "C")
  data$outcome_classification_available <- data$code %in% c("N", "I")
  data$analysis_interval_available <- data$code != "U"
  first_by_row <- first[data$person_index]
  data$ascertainment_interval_start_years <- ifelse(
    data$period_index == 1L, 0,
    ifelse(first_by_row == "N", 3, 0)
  )
  data$ascertainment_interval_start_years[
    !data$analysis_interval_available
  ] <- NA_real_
  data$ascertainment_interval_end_years <- data$state_time_years
  data$impairment_event <- data$code == "I"
  data$competing_death <- data$code == "D"
  data$terminal_event <- data$impairment_event | data$competing_death
  data$exact_event_time_assigned <- FALSE
  data$midpoint_event_time_assigned <- FALSE
  data$baseline_research_defined_cognitive_impairment <- FALSE
  data$exposure_values_available <- TRUE
  exposure <- 50 + 0.4 * seq_len(n) + sin(seq_len(n))
  cognition <- 14 + ((seq_len(n) %% 9L) - 4L) / 2
  data$marker_value_for_primary_model <- exposure[data$person_index]
  data$landmark_protocol_harmonized_cognition <-
    cognition[data$person_index]
  person <- data.frame(
    age_2011 = 52 + ((seq_len(n) * 11L + seq_len(n) %/% 17L) %% 27L),
    sex = factor(
      c("male", "female")[
        ((seq_len(n) * 7L + seq_len(n) %/% 5L) %% 2L) + 1L
      ],
      levels = c("male", "female")
    ),
    education_group = factor(
      c("no_formal", "primary", "middle_or_above")[
        ((seq_len(n) * 5L + seq_len(n) %/% 7L) %% 3L) + 1L
      ], levels = c("no_formal", "primary", "middle_or_above")
    ),
    urban_residence = factor(
      c("rural", "urban")[
        ((seq_len(n) * 13L + seq_len(n) %/% 11L) %% 2L) + 1L
      ],
      levels = c("rural", "urban")
    ),
    partnered = (seq_len(n) * 17L + seq_len(n) %/% 13L) %% 5L != 0L,
    smoking = factor(
      c("never", "former", "current")[
        ((seq_len(n) * 11L + seq_len(n) %/% 5L) %% 3L) + 1L
      ],
      levels = c("never", "former", "current")
    ),
    alcohol = factor(
      c("never", "former", "less_than_monthly", "more_than_monthly")[
        ((seq_len(n) * 19L + seq_len(n) %/% 7L) %% 4L) + 1L
      ],
      levels = c(
        "never", "former", "less_than_monthly", "more_than_monthly"
      )
    ),
    cesd10 = (seq_len(n) * 23L + seq_len(n) %/% 9L) %% 21L,
    adl_any_limitation =
      (seq_len(n) * 29L + seq_len(n) %/% 7L) %% 11L < 3L,
    hypertension =
      (seq_len(n) * 31L + seq_len(n) %/% 11L) %% 13L < 4L,
    diabetes =
      (seq_len(n) * 37L + seq_len(n) %/% 13L) %% 17L < 3L,
    heart_problems =
      (seq_len(n) * 41L + seq_len(n) %/% 17L) %% 19L < 3L,
    stroke =
      (seq_len(n) * 43L + seq_len(n) %/% 19L) %% 23L < 2L,
    stringsAsFactors = FALSE
  )
  person$age_2011[seq(5L, n, by = 19L)] <- NA_real_
  person$sex[seq(7L, n, by = 23L)] <- NA
  person$partnered[seq(9L, n, by = 29L)] <- NA
  person$cesd10[seq(11L, n, by = 31L)] <- NA_real_
  person$hypertension[seq(13L, n, by = 17L)] <- NA
  for (column in .ep_locked_covariates) {
    data[[column]] <- person[[column]][data$person_index]
  }
  data$code <- NULL
  data$person_index <- NULL
  rownames(data) <- NULL
  data
}

run_event_model_prep_self_tests <- function() {
  event <- .ep_synthetic_event_data()
  exposure <- event$marker_value_for_primary_model[event$period_index == 1L]
  standardization <- list(
    exposure = "marker_value_for_primary_model",
    marker = "CHG-WC",
    center = mean(exposure),
    scale = stats::sd(exposure),
    reference_n = length(exposure),
    source = "synthetic frozen B-landmark spine"
  )
  class(standardization) <- c("charls_exposure_standardization", "list")
  prepared <- prepare_b_event_imputation_frame(event, standardization)
  reordered <- event[rev(seq_len(nrow(event))), , drop = FALSE]
  prepared_reordered <- prepare_b_event_imputation_frame(
    reordered, standardization
  )
  stopifnot(
    inherits(prepared, "charls_event_imputation_prep"),
    identical(prepared$impute_columns, .ep_locked_covariates),
    identical(
      prepared$predictor_columns,
      c(
        "exposure_z", "landmark_cognition_2015",
        "event_state_history_trajectory",
        "visit_time_years_2018", "visit_time_years_2020"
      )
    ),
    .ep_frame_equal(
      prepared$participant_data, prepared_reordered$participant_data
    ),
    prepared$specification$targets_are_exactly_13_baseline_covariates,
    !prepared$specification$exposure_imputed,
    !prepared$specification$cognition_imputed,
    !prepared$specification$death_or_impairment_imputed,
    !prepared$specification$eligibility_imputed,
    inherits(
      prepared$factor_level_contract,
      "charls_event_factor_level_contract"
    ),
    identical(
      prepared$factor_level_contract$factor_levels$education_group,
      .ep_locked_factor_levels$education_group
    )
  )

  completed <- prepared$participant_data
  for (column in prepared$impute_columns) {
    missing <- is.na(completed[[column]])
    if (!any(missing)) next
    observed <- completed[[column]][!missing]
    fill <- if (is.factor(observed)) {
      levels(observed)[1L]
    } else if (is.logical(observed)) {
      FALSE
    } else {
      stats::median(as.numeric(observed))
    }
    completed[[column]][missing] <- fill
  }
  attached <- attach_completed_event_covariates(
    event, completed, prepared
  )
  source <- .ep_select_marker(event, "CHG-WC", "marker")
  protected <- setdiff(names(source), prepared$impute_columns)
  stopifnot(
    identical(source[protected], attached[protected]),
    !any(vapply(attached[prepared$impute_columns], anyNA, logical(1L))),
    .ep_constant_within_id(attached, prepared$impute_columns, "ID")
  )

  if (!exists("run_locked_covariate_imputation", mode = "function",
              inherits = TRUE)) {
    stop(
      "Source `imputation_helpers.R` before running the event-prep self-test.",
      call. = FALSE
    )
  }
  imputation_function <- get(
    "run_locked_covariate_imputation", mode = "function", inherits = TRUE
  )
  imputed <- do.call(imputation_function, list(
    participant_data = prepared$participant_data,
    impute_columns = prepared$impute_columns,
    predictor_columns = prepared$predictor_columns,
    id_column = prepared$id_column,
    id_columns = prepared$id_columns,
    m = 2L,
    maxit = 2L,
    seed = 20260818L,
    logged_events = "error",
    add_protected_missing_indicators =
      prepared$imputation_options$add_protected_missing_indicators,
    standardize_numeric_predictors =
      prepared$imputation_options$standardize_numeric_predictors
  ))
  completed_long <- attach_event_covariate_imputations(
    event, imputed, prepared
  )
  stopifnot(
    inherits(imputed, "charls_covariate_imputation"),
    imputed$diagnostics$logged_events_n == 0L,
    length(completed_long) == 2L,
    all(vapply(completed_long, function(x) {
      is.data.frame(x) && nrow(x) == nrow(event) &&
        !any(vapply(x[prepared$impute_columns], anyNA, logical(1L))) &&
        identical(x[protected], source[protected])
    }, logical(1L))),
    all(imputed$roles$role[
      imputed$roles$variable %in% prepared$predictor_columns
    ] == "protected_predictor")
  )

  duplicated <- rbind(event, event[1L, , drop = FALSE])
  duplicate_error <- try(
    prepare_b_event_imputation_frame(duplicated, standardization),
    silent = TRUE
  )
  nonterminal_id <- event$ID[
    event$period_index == 1L & !event$terminal_event
  ][1L]
  missing_followup <- event[
    !(event$ID == nonterminal_id & event$period_index == 2L), , drop = FALSE
  ]
  missing_followup_error <- try(
    prepare_b_event_imputation_frame(missing_followup, standardization),
    silent = TRUE
  )
  varying_exposure <- event
  varying_row <- which(
    varying_exposure$ID == nonterminal_id &
      varying_exposure$period_index == 2L
  )[1L]
  varying_exposure$marker_value_for_primary_model[varying_row] <-
    varying_exposure$marker_value_for_primary_model[varying_row] + 1
  varying_exposure_error <- try(
    prepare_b_event_imputation_frame(varying_exposure, standardization),
    silent = TRUE
  )
  midpoint <- event
  midpoint$midpoint_event_time_assigned[1L] <- TRUE
  midpoint_error <- try(
    prepare_b_event_imputation_frame(midpoint, standardization),
    silent = TRUE
  )
  wrong_standardization <- standardization
  wrong_standardization$marker <- "CHG-CVAI"
  standardization_error <- try(
    prepare_b_event_imputation_frame(event, wrong_standardization),
    silent = TRUE
  )
  missing_member <- completed[-1L, , drop = FALSE]
  coverage_error <- try(
    attach_completed_event_covariates(event, missing_member, prepared),
    silent = TRUE
  )
  changed_observed <- completed
  observed_age <- which(!is.na(prepared$participant_data$age_2011))[1L]
  changed_observed$age_2011[observed_age] <-
    changed_observed$age_2011[observed_age] + 1
  observed_change_error <- try(
    attach_completed_event_covariates(event, changed_observed, prepared),
    silent = TRUE
  )
  changed_protected <- completed
  changed_protected$exposure_z[1L] <- changed_protected$exposure_z[1L] + 1
  protected_change_error <- try(
    attach_completed_event_covariates(event, changed_protected, prepared),
    silent = TRUE
  )
  changed_spine <- event
  changed_spine$state_time_years[1L] <- changed_spine$state_time_years[1L] + 0.1
  spine_change_error <- try(
    attach_completed_event_covariates(changed_spine, completed, prepared),
    silent = TRUE
  )
  bad_levels <- completed
  bad_levels$sex <- as.character(bad_levels$sex)
  bad_levels$sex[1L] <- "invalid"
  factor_error <- try(
    attach_completed_event_covariates(event, bad_levels, prepared),
    silent = TRUE
  )
  stopifnot(
    inherits(duplicate_error, "try-error"),
    inherits(missing_followup_error, "try-error"),
    inherits(varying_exposure_error, "try-error"),
    inherits(midpoint_error, "try-error"),
    inherits(standardization_error, "try-error"),
    inherits(coverage_error, "try-error"),
    inherits(observed_change_error, "try-error"),
    inherits(protected_change_error, "try-error"),
    inherits(spine_change_error, "try-error"),
    inherits(factor_error, "try-error")
  )
  invisible(TRUE)
}
