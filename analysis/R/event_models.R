# Pure pooled visit-state multinomial models for the frozen B-event analysis.
#
# This module performs no participant-data file I/O or imputation and runs no
# model merely when sourced. It binds its own source-file SHA-256 so PSOCK
# workers can prove that they loaded the same implementation. Its callable
# bootstrap resamples whole sampling communities only, retaining all nested
# participants and their available period rows. It never
# creates or consumes midpoint/exact event times. The
# primary likelihood uses visit states N (reference), I, D, and M* (C + M);
# unresolved/lost U rows are excluded from the transition likelihood but may
# define the history of a later observed 2020 transition.

.em_module_source_binding <- local({
  frame_paths <- unlist(lapply(sys.frames(), function(frame) {
    value <- frame$ofile
    if (is.null(value) || !is.character(value) || length(value) != 1L ||
        is.na(value) || !nzchar(value)) character() else value
  }), use.names = FALSE)
  configured_path <- getOption("charls.event_models.source_path", "")
  analysis_path <- if (exists("analysis_dir", inherits = TRUE)) {
    file.path(get("analysis_dir", inherits = TRUE), "R", "event_models.R")
  } else {
    ""
  }
  candidates <- unique(c(
    configured_path,
    frame_paths[tolower(basename(frame_paths)) == "event_models.r"],
    analysis_path,
    file.path(getwd(), "analysis", "R", "event_models.R"),
    file.path(getwd(), "R", "event_models.R")
  ))
  candidates <- candidates[
    nzchar(candidates) & file.exists(candidates) &
      tolower(basename(candidates)) == "event_models.r"
  ]
  path <- if (length(candidates)) {
    tryCatch(
      normalizePath(candidates[1L], winslash = "/", mustWork = TRUE),
      error = function(error) ""
    )
  } else {
    ""
  }
  sha256 <- if (nzchar(path) &&
      suppressWarnings(requireNamespace("digest", quietly = TRUE))) {
    digest::digest(path, algo = "sha256", file = TRUE)
  } else {
    ""
  }
  list(path = path, sha256 = sha256)
})

.em_locked_covariates <- c(
  "age_2011", "sex", "education_group", "urban_residence",
  "partnered", "smoking", "alcohol", "cesd10",
  "adl_any_limitation", "hypertension", "diabetes", "heart_problems",
  "stroke"
)

.em_state_map <- c(
  observed_nonimpaired = "N",
  incident_impairment = "I",
  competing_death = "D",
  alive_score_observed_outcome_unclassifiable = "C",
  alive_cognition_unobserved = "M",
  unknown_or_lost = "U"
)

.em_history_levels <- c(
  "2015N_to_2018",
  "2018N_to_2020",
  "2015N_to_2020_after_C_M_U"
)

.em_require_columns <- function(data, columns, label = "data") {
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

.em_column <- function(x, argument) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    stop("`", argument, "` must name one nonblank column.", call. = FALSE)
  }
  x
}

.em_numeric <- function(x, label) {
  if (!is.numeric(x) || is.factor(x) ||
      (is.object(x) && !is.integer(x))) {
    stop("`", label, "` must be a plain numeric/integer vector.",
         call. = FALSE)
  }
  as.numeric(x)
}

.em_logical <- function(x, label) {
  if (is.logical(x)) return(x)
  if (is.numeric(x) || is.integer(x)) {
    if (any(!is.na(x) & !x %in% c(0, 1))) {
      stop("`", label, "` must contain only 0, 1, or NA.", call. = FALSE)
    }
    return(as.logical(x))
  }
  stop("`", label, "` must be logical or coded 0/1.", call. = FALSE)
}

.em_constant_within_id <- function(x, id) {
  vapply(split(seq_along(id), id), function(i) {
    value <- x[i]
    if (is.factor(value)) value <- as.character(value)
    key <- ifelse(is.na(value), "<EM_NA>", paste0("<EM_VALUE>", value))
    length(unique(key)) == 1L
  }, logical(1L))
}

.em_validate_covariate_type <- function(x, label) {
  allowed <- is.numeric(x) || is.integer(x) || is.logical(x) ||
    is.character(x) || is.factor(x)
  if (!allowed || is.list(x) || is.matrix(x) || is.data.frame(x) ||
      inherits(x, "Date") || inherits(x, "POSIXt") || is.ordered(x)) {
    stop("Covariate `", label,
         "` must be numeric, logical, character, or an unordered factor.",
         call. = FALSE)
  }
  if (is.numeric(x) && any(is.infinite(x))) {
    stop("Covariate `", label, "` contains an infinite value.",
         call. = FALSE)
  }
  invisible(TRUE)
}

.em_fingerprint_column <- function(x) {
  if (is.factor(x)) {
    return(list(
      storage = "factor",
      levels = unname(as.character(levels(x))),
      values = unname(as.character(x))
    ))
  }
  if (is.integer(x)) {
    return(list(storage = "integer", values = unname(as.integer(x))))
  }
  if (is.numeric(x)) {
    return(list(storage = "double", values = unname(as.numeric(x))))
  }
  if (is.logical(x)) {
    return(list(storage = "logical", values = unname(as.logical(x))))
  }
  if (is.character(x)) {
    return(list(storage = "character", values = unname(as.character(x))))
  }
  stop("An internal event-model fingerprint column has an invalid type.",
       call. = FALSE)
}

.em_predictor_data_fingerprint <- function(prepared) {
  if (!requireNamespace("digest", quietly = TRUE)) {
    stop(
      "Package `digest` is required for privacy-safe fit/data binding.",
      call. = FALSE
    )
  }
  data <- prepared$data
  key_id <- as.character(data$.em_id)
  key_period <- as.integer(data$.em_period)
  order_index <- order(key_id, key_period, method = "radix")
  if (anyDuplicated(paste(key_id, key_period, sep = "\r"))) {
    stop("Internal fitted predictor keys are duplicated.", call. = FALSE)
  }
  columns <- c(
    ".em_community", ".em_state_code", ".em_history", ".em_outcome",
    ".em_exposure_z",
    ".em_landmark_cognition", prepared$covariate_map$internal
  )
  canonical <- list(
    schema = "charls_event_fitted_predictors_v2",
    participant_key = unname(key_id[order_index]),
    period = unname(key_period[order_index]),
    columns = stats::setNames(lapply(columns, function(column) {
      .em_fingerprint_column(data[[column]][order_index])
    }), columns)
  )
  list(
    schema = canonical$schema,
    algorithm = "SHA-256",
    serialization_version = 3L,
    digest = digest::digest(
      canonical, algo = "sha256", serialize = TRUE, serializeVersion = 3L
    ),
    scope = paste(
      "canonical fitted outcome/history/predictor rows keyed by participant",
      "and period; only this non-reversible aggregate digest is retained"
    )
  )
}

.em_mi_core_fingerprint <- function(prepared) {
  if (!requireNamespace("digest", quietly = TRUE)) {
    stop(
      "Package `digest` is required for privacy-safe MI core binding.",
      call. = FALSE
    )
  }
  data <- prepared$data
  key_id <- as.character(data$.em_id)
  key_period <- as.integer(data$.em_period)
  order_index <- order(key_id, key_period, method = "radix")
  if (anyNA(key_id) || any(!nzchar(key_id)) || anyNA(key_period) ||
      anyDuplicated(paste(key_id, key_period, sep = "\r"))) {
    stop("Internal MI core keys are invalid or duplicated.", call. = FALSE)
  }
  # Deliberately exclude the 13 imputed covariates. This digest binds only the
  # invariant analytic membership and fixed, non-imputed event/exposure spine
  # so valid completed datasets share it while a cross-cohort/data mix cannot.
  columns <- c(
    ".em_community", ".em_state_code", ".em_history", ".em_outcome",
    ".em_exposure_z",
    ".em_landmark_cognition"
  )
  canonical <- list(
    schema = "charls_event_mi_core_v2",
    participant_key = unname(key_id[order_index]),
    period = unname(key_period[order_index]),
    columns = stats::setNames(lapply(columns, function(column) {
      .em_fingerprint_column(data[[column]][order_index])
    }), columns)
  )
  list(
    schema = canonical$schema,
    algorithm = "SHA-256",
    serialization_version = 3L,
    digest = digest::digest(
      canonical, algo = "sha256", serialize = TRUE, serializeVersion = 3L
    ),
    scope = paste(
      "sorted analytic participant-period keys plus fixed state, history,",
      "community, exposure, and landmark cognition; imputed covariates",
      "excluded; only",
      "this non-reversible aggregate digest is retained"
    ),
    participant_keys_returned = FALSE,
    participant_rows_returned = FALSE
  )
}

.em_build_community_spine_fingerprint <- function(id, community, period) {
  if (!requireNamespace("digest", quietly = TRUE)) {
    stop(
      "Package `digest` is required for privacy-safe community binding.",
      call. = FALSE
    )
  }
  id_value <- as.character(id)
  community_value <- as.character(community)
  period_value <- as.integer(period)
  if (anyNA(id_value) || any(!nzchar(id_value)) || anyNA(community_value) ||
      any(!nzchar(community_value)) || anyNA(period_value) ||
      anyDuplicated(paste(id_value, period_value, sep = "\r")) ||
      any(!.em_constant_within_id(community_value, id_value))) {
    stop("The input community-participant-period spine is invalid.",
         call. = FALSE)
  }
  participant_row <- !duplicated(id_value)
  participant_community <- community_value[participant_row]
  order_index <- order(
    community_value, id_value, period_value, method = "radix"
  )
  community_sizes <- table(participant_community)
  if (length(community_sizes) < 2L || any(community_sizes < 1L)) {
    stop("At least two nonempty input communities are required.",
         call. = FALSE)
  }
  canonical <- list(
    schema = "charls_event_community_spine_v1",
    community = unname(community_value[order_index]),
    participant_key = unname(id_value[order_index]),
    period = unname(period_value[order_index])
  )
  list(
    schema = canonical$schema,
    algorithm = "SHA-256",
    serialization_version = 3L,
    digest = digest::digest(
      canonical, algo = "sha256", serialize = TRUE, serializeVersion = 3L
    ),
    scope = paste(
      "sorted input community-participant-period spine; only this",
      "non-reversible aggregate digest and cluster-size range are retained"
    ),
    communities_n = as.integer(length(community_sizes)),
    participants_per_community_min_n = as.integer(min(community_sizes)),
    participants_per_community_max_n = as.integer(max(community_sizes)),
    community_labels_returned = FALSE,
    participant_keys_returned = FALSE,
    participant_rows_returned = FALSE
  )
}

.em_community_spine_fingerprint <- function(prepared) {
  value <- prepared$community_spine_fingerprint
  if (!is.list(value) ||
      !identical(value$schema, "charls_event_community_spine_v1")) {
    stop("The prepared community-spine binding is unavailable.",
         call. = FALSE)
  }
  value
}

#' Construct an externally frozen exposure-standardization object.
new_event_exposure_standardization <- function(
    exposure, marker, center, scale, reference_n = NA_integer_,
    source = paste(
      "marker-specific common B landmark spine after B4 and before",
      "B-continuous future-score selection"
    )) {
  exposure <- .em_column(exposure, "exposure")
  if (!is.character(marker) || length(marker) != 1L || is.na(marker) ||
      !nzchar(marker)) {
    stop("`marker` must be one nonblank marker label.", call. = FALSE)
  }
  if (!is.numeric(center) || length(center) != 1L || !is.finite(center) ||
      !is.numeric(scale) || length(scale) != 1L || !is.finite(scale) ||
      scale <= 0) {
    stop("Frozen exposure center/scale are invalid.", call. = FALSE)
  }
  if ((!is.numeric(reference_n) && !is.integer(reference_n)) ||
      length(reference_n) != 1L ||
      (!is.na(reference_n) && (!is.finite(reference_n) || reference_n < 1 ||
        reference_n > .Machine$integer.max || reference_n != floor(reference_n)))) {
    stop("`reference_n` must be NA or one positive integer.", call. = FALSE)
  }
  if (!is.character(source) || length(source) != 1L || is.na(source) ||
      !nzchar(source)) {
    stop("`source` must be one nonblank provenance label.", call. = FALSE)
  }
  output <- list(
    exposure = exposure,
    marker = marker,
    center = as.numeric(center),
    scale = as.numeric(scale),
    reference_n = as.integer(reference_n),
    source = source
  )
  class(output) <- c(
    "charls_event_exposure_standardization",
    "charls_exposure_standardization",
    "list"
  )
  output
}

.em_validate_standardization <- function(standardization, exposure, marker) {
  if (is.null(standardization)) {
    stop(
      "`standardization` is required and must be frozen externally in the ",
      "marker-specific common B landmark spine.", call. = FALSE
    )
  }
  accepted_class <-
    inherits(standardization, "charls_event_exposure_standardization") ||
    inherits(standardization, "charls_exposure_standardization")
  if (!accepted_class ||
      !is.list(standardization) ||
      !all(c("marker", "center", "scale") %in% names(standardization))) {
    stop(
      "`standardization` must come from the frozen B-landmark helper or ",
      "`new_event_exposure_standardization()`.", call. = FALSE
    )
  }
  validated <- new_event_exposure_standardization(
    exposure = exposure,
    marker = standardization$marker,
    center = standardization$center,
    scale = standardization$scale,
    reference_n = if (!is.null(standardization$reference_n)) {
      standardization$reference_n
    } else {
      NA_integer_
    },
    source = if (!is.null(standardization$source)) {
      standardization$source
    } else {
      "externally supplied"
    }
  )
  if (!is.null(standardization$exposure) &&
      !identical(as.character(standardization$exposure)[1L], exposure)) {
    stop("Frozen standardization belongs to another exposure column.",
         call. = FALSE)
  }
  if (!identical(validated$marker, marker)) {
    stop("Frozen standardization belongs to another marker.", call. = FALSE)
  }
  validated
}

#' Freeze factor levels/reference categories for reuse across imputations.
derive_event_factor_level_contract <- function(
    data, covariates = .em_locked_covariates) {
  if (!is.character(covariates) || length(covariates) != 13L ||
      anyNA(covariates) || any(!nzchar(covariates)) ||
      anyDuplicated(covariates)) {
    stop("The locked event adjustment set must contain 13 unique columns.",
         call. = FALSE)
  }
  .em_require_columns(data, covariates)
  types <- stats::setNames(character(length(covariates)), covariates)
  levels_list <- list()
  for (column in covariates) {
    .em_validate_covariate_type(data[[column]], column)
    x <- data[[column]]
    categorical <- is.factor(x) || is.character(x) || is.logical(x)
    types[column] <- if (categorical) "factor" else "numeric"
    if (categorical) {
      observed <- as.character(x[!is.na(x)])
      level <- if (is.factor(x)) levels(x) else sort(unique(observed))
      if (length(level) < 2L || anyNA(level) || any(!nzchar(level)) ||
          anyDuplicated(level)) {
        stop("Categorical covariate `", column,
             "` lacks two valid frozen levels.", call. = FALSE)
      }
      levels_list[[column]] <- as.character(level)
    }
  }
  output <- list(covariate_types = types, factor_levels = levels_list)
  class(output) <- c("charls_event_factor_level_contract", "list")
  output
}

.em_validate_factor_contract <- function(contract, data, covariates) {
  if (is.null(contract)) {
    return(derive_event_factor_level_contract(data, covariates))
  }
  if (!is.list(contract) ||
      !all(c("covariate_types", "factor_levels") %in% names(contract)) ||
      is.null(names(contract$covariate_types)) ||
      !setequal(names(contract$covariate_types), covariates)) {
    stop("`factor_level_contract` does not match the adjustment set.",
         call. = FALSE)
  }
  for (column in covariates) {
    x <- data[[column]]
    actual_type <- if (is.factor(x) || is.character(x) || is.logical(x)) {
      "factor"
    } else {
      "numeric"
    }
    if (!identical(unname(contract$covariate_types[column]), actual_type)) {
      stop("Covariate type changed across imputations for `", column, "`.",
           call. = FALSE)
    }
    if (actual_type == "factor") {
      level <- contract$factor_levels[[column]]
      observed <- unique(as.character(x[!is.na(x)]))
      if (!is.character(level) || length(level) < 2L || anyNA(level) ||
          any(!observed %in% level)) {
        stop("Factor levels changed across imputations for `", column, "`.",
             call. = FALSE)
      }
    }
  }
  contract
}

.em_state_code <- function(state) {
  state <- as.character(state)
  invalid <- !is.na(state) & !state %in% names(.em_state_map)
  if (any(invalid)) {
    stop("Unrecognized B-event wave state: ",
         paste(unique(state[invalid]), collapse = ", "), ".", call. = FALSE)
  }
  unname(.em_state_map[state])
}

.em_assert_no_invented_time <- function(data) {
  for (column in c("midpoint_event_time_assigned", "exact_event_time_assigned")) {
    if (column %in% names(data)) {
      value <- .em_logical(data[[column]], column)
      if (any(!is.na(value) & value)) {
        stop("Invented midpoint/exact event times are prohibited.",
             call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}

.em_prepare_data <- function(
    data, id, community, marker, period, state, exposure,
    landmark_cognition, covariates, standardization, factor_level_contract,
    missing_covariates) {
  id <- .em_column(id, "id")
  community <- .em_column(community, "community")
  marker <- .em_column(marker, "marker")
  period <- .em_column(period, "period")
  state <- .em_column(state, "state")
  exposure <- .em_column(exposure, "exposure")
  landmark_cognition <- .em_column(
    landmark_cognition, "landmark_cognition"
  )
  if (!identical(covariates, .em_locked_covariates)) {
    stop(
      "`covariates` must equal the locked 13-column 2011 adjustment set in ",
      "its frozen order.", call. = FALSE
    )
  }
  if (landmark_cognition %in% covariates) {
    stop("2015 cognition must enter once, outside the 2011 covariate set.",
         call. = FALSE)
  }
  required <- unique(c(
    id, community, marker, "cohort", period, state, exposure,
    landmark_cognition,
    covariates, "scheduled_start_wave", "scheduled_end_wave",
    "impairment_event", "competing_death", "terminal_event",
    "baseline_research_defined_cognitive_impairment",
    "exposure_values_available", "midpoint_event_time_assigned",
    "exact_event_time_assigned"
  ))
  .em_require_columns(data, required, "B-event person-period data")
  if (!nrow(data)) stop("B-event person-period data are empty.", call. = FALSE)
  .em_assert_no_invented_time(data)
  if (anyNA(data$cohort) ||
      any(as.character(data$cohort) != "Cohort B-event")) {
    stop("Input contains rows outside Cohort B-event.", call. = FALSE)
  }

  id_value <- as.character(data[[id]])
  community_value <- as.character(data[[community]])
  marker_value <- unique(as.character(data[[marker]]))
  if (length(marker_value) != 1L || is.na(marker_value) ||
      !nzchar(marker_value)) {
    stop("Input must contain exactly one nonblank marker.", call. = FALSE)
  }
  period_value <- .em_numeric(data[[period]], period)
  state_code <- .em_state_code(data[[state]])
  if (anyNA(id_value) || any(!nzchar(id_value)) ||
      anyNA(community_value) || any(!nzchar(community_value)) ||
      anyNA(period_value) || any(!period_value %in% c(1, 2)) ||
      anyNA(state_code)) {
    stop("B-event ID, community, period, or state is invalid.",
         call. = FALSE)
  }
  if (any(!.em_constant_within_id(community_value, id_value))) {
    stop("Each B-event participant must map to exactly one community.",
         call. = FALSE)
  }
  scheduled_start <- .em_numeric(
    data$scheduled_start_wave, "scheduled_start_wave"
  )
  scheduled_end <- .em_numeric(
    data$scheduled_end_wave, "scheduled_end_wave"
  )
  expected_start <- ifelse(period_value == 1, 2015, 2018)
  expected_end <- ifelse(period_value == 1, 2018, 2020)
  if (anyNA(scheduled_start) || anyNA(scheduled_end) ||
      any(scheduled_start != expected_start) ||
      any(scheduled_end != expected_end)) {
    stop("Period indices disagree with the locked 2018/2020 visit mapping.",
         call. = FALSE)
  }
  key <- paste(id_value, period_value, sep = "\r")
  if (anyDuplicated(key)) {
    stop("B-event person-period keys are duplicated.", call. = FALSE)
  }
  community_spine_fingerprint <- .em_build_community_spine_fingerprint(
    id_value, community_value, period_value
  )
  rows_by_id <- split(seq_along(id_value), id_value)
  valid_process <- vapply(rows_by_id, function(i) {
    periods <- period_value[i]
    codes <- state_code[i]
    has_first <- sum(periods == 1) == 1L
    terminal_first <- codes[periods == 1] %in% c("I", "D")
    has_second <- sum(periods == 2) == 1L
    expected_second <- length(terminal_first) == 1L && !terminal_first
    has_first && identical(has_second, expected_second)
  }, logical(1L))
  if (any(!valid_process)) {
    stop("B-event rows violate entry or absorbing-state chronology.",
         call. = FALSE)
  }
  event <- .em_logical(data$impairment_event, "impairment_event")
  if (anyNA(event) || any(event != (state_code == "I"))) {
    stop("Impairment-event flag disagrees with wave state.", call. = FALSE)
  }
  death <- .em_logical(data$competing_death, "competing_death")
  if (anyNA(death) || any(death != (state_code == "D"))) {
    stop("Competing-death flag disagrees with wave state.", call. = FALSE)
  }
  terminal <- .em_logical(data$terminal_event, "terminal_event")
  if (anyNA(terminal) || any(terminal != (event | death))) {
    stop("Terminal-event flag disagrees with wave state.", call. = FALSE)
  }
  baseline_impairment <- .em_logical(
    data$baseline_research_defined_cognitive_impairment,
    "baseline_research_defined_cognitive_impairment"
  )
  exposure_available <- .em_logical(
    data$exposure_values_available, "exposure_values_available"
  )
  if (anyNA(baseline_impairment) || any(baseline_impairment)) {
    stop("B-event input contains a baseline-impaired participant.",
         call. = FALSE)
  }
  if (anyNA(exposure_available) || any(!exposure_available)) {
    stop("B-event input contains an unavailable exposure window.",
         call. = FALSE)
  }

  first_state <- stats::setNames(
    state_code[period_value == 1], id_value[period_value == 1]
  )
  history <- rep(NA_character_, nrow(data))
  history[period_value == 1] <- .em_history_levels[1L]
  second <- period_value == 2
  prior <- first_state[id_value[second]]
  if (any(prior %in% c("I", "D")) || anyNA(prior)) {
    stop("A 2020 row has an invalid prior visit state.", call. = FALSE)
  }
  history[second] <- ifelse(
    prior == "N", .em_history_levels[2L], .em_history_levels[3L]
  )
  outcome <- ifelse(
    state_code %in% c("C", "M"), "Mstar", state_code
  )
  included <- outcome != "U"

  exposure_value <- .em_numeric(data[[exposure]], exposure)
  landmark_value <- .em_numeric(
    data[[landmark_cognition]], landmark_cognition
  )
  if (any(!is.finite(exposure_value)) ||
      any(!.em_constant_within_id(exposure_value, id_value))) {
    stop("Frozen event exposure must be finite and participant-constant.",
         call. = FALSE)
  }
  if (any(!is.finite(landmark_value)) ||
      any(landmark_value < 0 | landmark_value > 21) ||
      any(!.em_constant_within_id(landmark_value, id_value))) {
    stop("Exact 2015 cognition must be finite, 0-21, and participant-constant.",
         call. = FALSE)
  }
  for (column in covariates) {
    .em_validate_covariate_type(data[[column]], column)
    if (any(!.em_constant_within_id(data[[column]], id_value))) {
      stop("2011 covariate `", column,
           "` is not participant-constant.", call. = FALSE)
    }
  }
  standardization <- .em_validate_standardization(
    standardization, exposure, marker_value
  )
  factor_level_contract <- .em_validate_factor_contract(
    factor_level_contract, data, covariates
  )

  work <- data.frame(
    .em_id = factor(id_value),
    .em_community = factor(community_value),
    .em_period = as.integer(period_value),
    .em_state_code = state_code,
    .em_history = factor(history, levels = .em_history_levels),
    .em_outcome = factor(outcome, levels = c("N", "I", "D", "Mstar")),
    .em_exposure_z =
      (exposure_value - standardization$center) / standardization$scale,
    .em_landmark_cognition = landmark_value,
    .em_likelihood_row = included,
    stringsAsFactors = FALSE
  )
  covariate_map <- data.frame(
    internal = sprintf(".em_cov_%03d", seq_along(covariates)),
    original = covariates,
    stringsAsFactors = FALSE
  )
  for (i in seq_along(covariates)) {
    x <- data[[covariates[i]]]
    if (factor_level_contract$covariate_types[covariates[i]] == "factor") {
      x <- factor(
        as.character(x),
        levels = factor_level_contract$factor_levels[[covariates[i]]]
      )
    }
    work[[covariate_map$internal[i]]] <- x
  }
  covariate_complete <- stats::complete.cases(
    work[, covariate_map$internal, drop = FALSE]
  )
  if (any(!covariate_complete) && missing_covariates == "fail") {
    stop(
      "Baseline covariates are missing; impute upstream or request the ",
      "complete-case sensitivity.", call. = FALSE
    )
  }
  participant_complete <- tapply(
    covariate_complete, work$.em_id, function(x) all(x)
  )
  complete_person <- participant_complete[as.character(work$.em_id)]
  used <- work$.em_likelihood_row &
    (missing_covariates == "fail" | complete_person)
  analysis <- work[used, , drop = FALSE]
  rownames(analysis) <- NULL
  analysis$.em_id <- droplevels(analysis$.em_id)
  analysis$.em_community <- droplevels(analysis$.em_community)
  if (!nrow(analysis) || nlevels(analysis$.em_id) < 2L) {
    stop("Too few participants remain for the event model.", call. = FALSE)
  }
  if (nlevels(analysis$.em_community) < 2L) {
    stop("Too few communities remain for community-primary inference.",
         call. = FALSE)
  }
  fitted_participant_row <- !duplicated(as.character(analysis$.em_id))
  fitted_community_sizes <- table(
    analysis$.em_community[fitted_participant_row], useNA = "no"
  )
  input_participant_row <- !duplicated(id_value)
  input_community_sizes <- table(
    community_value[input_participant_row], useNA = "no"
  )
  if (any(fitted_community_sizes < 1L) || any(input_community_sizes < 1L)) {
    stop("The community cluster-size contract is invalid.", call. = FALSE)
  }
  outcome_counts <- table(analysis$.em_outcome)
  if (any(outcome_counts == 0L)) {
    stop("All N, I, D, and M* outcomes are required by the locked model.",
         call. = FALSE)
  }
  history_counts <- table(analysis$.em_history)
  if (any(history_counts == 0L)) {
    stop("All three locked history strata must be represented.",
         call. = FALSE)
  }
  for (i in seq_len(nrow(covariate_map))) {
    x <- analysis[[covariate_map$internal[i]]]
    variation <- if (is.factor(x)) {
      length(unique(as.character(x)))
    } else {
      length(unique(x))
    }
    if (variation < 2L) {
      stop("Covariate `", covariate_map$original[i],
           "` has no variation in the fitted rows.", call. = FALSE)
    }
  }
  formula <- stats::reformulate(
    c(
      ".em_history", ".em_exposure_z", ".em_landmark_cognition",
      covariate_map$internal
    ),
    response = ".em_outcome"
  )
  # Prevent the returned model terms from retaining this function frame, which
  # contains the participant-level source data and identifiers.
  environment(formula) <- baseenv()
  design <- stats::model.matrix(formula, data = analysis)
  if (qr(design)$rank < ncol(design) || nrow(design) <= ncol(design)) {
    stop("Locked event fixed-effect design is rank deficient or too large.",
         call. = FALSE)
  }
  state_qc <- as.data.frame(table(
    period_index = work$.em_period,
    history = work$.em_history,
    state = factor(work$.em_state_code, levels = c("N", "I", "D", "C", "M", "U")),
    likelihood_eligible = work$.em_likelihood_row,
    likelihood_row_used = used
  ), stringsAsFactors = FALSE, responseName = "rows_n")
  history_qc <- as.data.frame(table(
    history = analysis$.em_history,
    outcome = analysis$.em_outcome
  ), stringsAsFactors = FALSE, responseName = "rows_n")
  list(
    data = analysis,
    formula = formula,
    covariate_map = covariate_map,
    standardization = standardization,
    factor_level_contract = factor_level_contract,
    community_spine_fingerprint = community_spine_fingerprint,
    input_rows_n = nrow(data),
    input_participants_n = length(unique(id_value)),
    input_communities_n = as.integer(length(input_community_sizes)),
    input_participants_per_community_min_n =
      as.integer(min(input_community_sizes)),
    input_participants_per_community_max_n =
      as.integer(max(input_community_sizes)),
    fitted_rows_n = nrow(analysis),
    fitted_participants_n = nlevels(analysis$.em_id),
    fitted_communities_n = as.integer(length(fitted_community_sizes)),
    fitted_participants_per_community_min_n =
      as.integer(min(fitted_community_sizes)),
    fitted_participants_per_community_max_n =
      as.integer(max(fitted_community_sizes)),
    unresolved_rows_excluded_n = sum(!included),
    incomplete_covariate_participants_excluded_n =
      sum(!participant_complete),
    state_qc = state_qc,
    history_qc = history_qc
  )
}

.em_display_term <- function(term, exposure, landmark_cognition, map) {
  output <- gsub(".em_exposure_z", paste0(exposure, " (z)"), term,
                 fixed = TRUE)
  output <- gsub(".em_landmark_cognition", landmark_cognition, output,
                 fixed = TRUE)
  output <- gsub(".em_history", "history=", output, fixed = TRUE)
  for (i in seq_len(nrow(map))) {
    output <- gsub(map$internal[i], map$original[i], output, fixed = TRUE)
  }
  output
}

.em_tidy_coefficients <- function(
    fit, exposure, landmark_cognition, map, conf_level) {
  summary_fit <- summary(fit)
  coefficient <- summary_fit$coefficients
  standard_error <- summary_fit$standard.errors
  if (is.null(dim(coefficient))) {
    coefficient <- matrix(coefficient, nrow = 1L)
    standard_error <- matrix(standard_error, nrow = 1L)
  }
  rows <- list()
  index <- 0L
  critical <- stats::qnorm(1 - (1 - conf_level) / 2)
  for (outcome in rownames(coefficient)) {
    for (term in colnames(coefficient)) {
      estimate <- coefficient[outcome, term]
      se <- standard_error[outcome, term]
      statistic <- estimate / se
      index <- index + 1L
      rows[[index]] <- data.frame(
        outcome = if (outcome == "Mstar") "M*" else outcome,
        reference_outcome = "N",
        contrast = paste0(
          if (outcome == "Mstar") "M*" else outcome, " vs N"
        ),
        term = term,
        term_label = .em_display_term(
          term, exposure, landmark_cognition, map
        ),
        estimand = if (outcome == "I" && term == ".em_exposure_z") {
          "I_vs_N_exposure"
        } else {
          paste0(outcome, "_vs_N::", term)
        },
        estimate = estimate,
        variance = se^2,
        std_error = se,
        statistic = statistic,
        p_value = 2 * stats::pnorm(abs(statistic), lower.tail = FALSE),
        conf_low = estimate - critical * se,
        conf_high = estimate + critical * se,
        odds_ratio = exp(estimate),
        odds_ratio_conf_low = exp(estimate - critical * se),
        odds_ratio_conf_high = exp(estimate + critical * se),
        confidence_level = conf_level,
        variance_method = "multinom observed-Hessian model-based",
        stringsAsFactors = FALSE
      )
    }
  }
  output <- do.call(rbind, rows)
  rownames(output) <- NULL
  output
}

.em_community_cluster_robust_method <- paste(
  "sandwich::vcovCL one-way communityID-cluster HC1",
  "(cadjust=TRUE, fix=FALSE)"
)

.em_participant_cluster_robust_sensitivity_method <- paste(
  "sandwich::vcovCL one-way participant-cluster HC1 sensitivity",
  "(cadjust=TRUE, fix=FALSE)"
)

# Backward internal symbol retained only so the 05 driver can bind the current
# primary method without hard-coding it; its value is community-primary.
.em_cluster_robust_method <- .em_community_cluster_robust_method

.em_cluster_robust_inference <- function(
    fit, prepared, model_based_primary, conf_level,
    cluster_level = c("community", "participant")) {
  cluster_level <- match.arg(cluster_level)
  if (!suppressWarnings(requireNamespace("sandwich", quietly = TRUE))) {
    stop(
      "Package `sandwich` is required for cluster-robust ",
      "event-model inference.", call. = FALSE
    )
  }
  if (!is.data.frame(model_based_primary) ||
      nrow(model_based_primary) != 1L ||
      !identical(model_based_primary$estimand, "I_vs_N_exposure") ||
      !is.finite(model_based_primary$estimate) ||
      !is.finite(model_based_primary$variance) ||
      model_based_primary$variance <= 0) {
    stop("The model-based beta_I reference row is invalid.", call. = FALSE)
  }
  community_primary <- identical(cluster_level, "community")
  cluster <- if (community_primary) {
    as.character(prepared$data$.em_community)
  } else {
    as.character(prepared$data$.em_id)
  }
  clusters_n <- length(unique(cluster))
  expected_clusters_n <- if (community_primary) {
    prepared$fitted_communities_n
  } else {
    prepared$fitted_participants_n
  }
  cluster_label <- if (community_primary) "Community" else "Participant"
  if (length(cluster) != nrow(prepared$data) || anyNA(cluster) ||
      any(!nzchar(cluster)) || clusters_n < 2L ||
      clusters_n != expected_clusters_n) {
    stop(cluster_label, " clusters do not match the fitted event rows.",
         call. = FALSE)
  }

  # `multinom(model = FALSE)` does not retain its model frame. Supply a
  # temporary row-level frame only while vcovCL evaluates multinomial scores;
  # neither this frame, the cluster labels, nor score contributions are
  # retained in the returned fit object.
  fit_for_robust <- fit
  fit_for_robust$model <- stats::model.frame(
    prepared$formula, data = prepared$data, na.action = stats::na.fail
  )
  if (nrow(fit_for_robust$model) != length(cluster)) {
    stop("Temporary robust-inference model frame changed the fitted rows.",
         call. = FALSE)
  }
  robust_covariance <- tryCatch(
    withCallingHandlers(
      sandwich::vcovCL(
        fit_for_robust,
        cluster = cluster,
        type = "HC1",
        cadjust = TRUE,
        fix = FALSE
      ),
      warning = function(warning) {
        stop(
          cluster_label, "-cluster covariance emitted a warning: ",
          conditionMessage(warning), call. = FALSE
        )
      }
    ),
    error = function(error) {
      stop(
        cluster_label, "-cluster covariance failed: ",
        conditionMessage(error), call. = FALSE
      )
    }
  )
  robust_covariance <- as.matrix(robust_covariance)
  target <- "I:.em_exposure_z"
  valid_covariance <-
    nrow(robust_covariance) == ncol(robust_covariance) &&
    !is.null(rownames(robust_covariance)) &&
    !is.null(colnames(robust_covariance)) &&
    identical(rownames(robust_covariance), colnames(robust_covariance)) &&
    target %in% rownames(robust_covariance) &&
    all(is.finite(robust_covariance)) &&
    isTRUE(all.equal(
      robust_covariance, t(robust_covariance),
      tolerance = sqrt(.Machine$double.eps),
      check.attributes = FALSE
    ))
  if (!valid_covariance) {
    stop(cluster_label, "-cluster covariance failed its matrix contract.",
         call. = FALSE)
  }
  variance <- unname(robust_covariance[target, target])
  if (!is.finite(variance) || variance <= 0) {
    stop(cluster_label,
         "-cluster beta_I variance is not positive and finite.",
         call. = FALSE)
  }
  estimate <- model_based_primary$estimate
  se <- sqrt(variance)
  df <- clusters_n - 1
  statistic <- estimate / se
  critical <- stats::qt(1 - (1 - conf_level) / 2, df = df)
  low <- estimate - critical * se
  high <- estimate + critical * se
  output <- model_based_primary
  output$variance <- variance
  output$std_error <- se
  output$df <- as.numeric(df)
  output$statistic <- statistic
  output$p_value <- 2 * stats::pt(abs(statistic), df = df,
                                 lower.tail = FALSE)
  output$conf_low <- low
  output$conf_high <- high
  output$odds_ratio <- exp(estimate)
  output$odds_ratio_conf_low <- exp(low)
  output$odds_ratio_conf_high <- exp(high)
  output$variance_method <- if (community_primary) {
    .em_community_cluster_robust_method
  } else {
    .em_participant_cluster_robust_sensitivity_method
  }
  output$inference_role <- if (community_primary) "primary" else "sensitivity"
  output$inference_variant <- if (community_primary) {
    "community_cluster_robust_primary"
  } else {
    "participant_cluster_robust_sensitivity"
  }
  output$cluster_level <- cluster_level
  output$community_clusters_n <- if (community_primary) {
    as.integer(clusters_n)
  } else {
    NA_integer_
  }
  output$community_cluster_size_min_n <- if (community_primary) {
    prepared$fitted_participants_per_community_min_n
  } else {
    NA_integer_
  }
  output$community_cluster_size_max_n <- if (community_primary) {
    prepared$fitted_participants_per_community_max_n
  } else {
    NA_integer_
  }
  output$participant_clusters_n <- if (community_primary) {
    NA_integer_
  } else {
    as.integer(clusters_n)
  }
  output$complete_data_df <- as.numeric(df)
  output$cluster_variable <- if (community_primary) "communityID" else {
    "participant ID"
  }
  output$community_labels_returned <- FALSE
  output$participant_ids_returned <- FALSE
  output$participant_scores_returned <- FALSE
  output$participant_rows_returned <- FALSE
  output
}

.em_cluster_robust_primary <- function(
    fit, prepared, model_based_primary, conf_level) {
  .em_cluster_robust_inference(
    fit, prepared, model_based_primary, conf_level,
    cluster_level = "community"
  )
}

.em_participant_cluster_robust_sensitivity <- function(
    fit, prepared, model_based_primary, conf_level) {
  .em_cluster_robust_inference(
    fit, prepared, model_based_primary, conf_level,
    cluster_level = "participant"
  )
}

#' Fit the locked pooled multinomial B-event visit-state model.
fit_event_multinomial <- function(
    data,
    standardization,
    covariates = .em_locked_covariates,
    id = "ID",
    community = "communityID",
    marker = "marker",
    period = "period_index",
    state = "wave_state",
    exposure = "marker_value_for_primary_model",
    landmark_cognition = "landmark_protocol_harmonized_cognition",
    factor_level_contract = NULL,
    missing_covariates = c("fail", "complete_case"),
    conf_level = 0.95,
    maxit = 1000L,
    MaxNWts = 10000L,
    .compute_cluster_robust = TRUE) {
  missing_covariates <- match.arg(missing_covariates)
  if (!is.logical(.compute_cluster_robust) ||
      length(.compute_cluster_robust) != 1L ||
      is.na(.compute_cluster_robust)) {
    stop("`.compute_cluster_robust` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("`conf_level` must be strictly between 0 and 1.", call. = FALSE)
  }
  if (!is.numeric(maxit) || length(maxit) != 1L || !is.finite(maxit) ||
      maxit < 1 || maxit > .Machine$integer.max || maxit != floor(maxit) ||
      !is.numeric(MaxNWts) || length(MaxNWts) != 1L ||
      !is.finite(MaxNWts) || MaxNWts < 1 ||
      MaxNWts > .Machine$integer.max || MaxNWts != floor(MaxNWts)) {
    stop("`maxit` and `MaxNWts` must be positive integer-valued scalars.",
         call. = FALSE)
  }
  if (!requireNamespace("nnet", quietly = TRUE)) {
    stop("Package `nnet` is required for the event multinomial model.",
         call. = FALSE)
  }
  if (!requireNamespace("digest", quietly = TRUE)) {
    stop(
      "Package `digest` is required for privacy-safe fit/data binding.",
      call. = FALSE
    )
  }
  prepared <- .em_prepare_data(
    data = data, id = id, community = community, marker = marker,
    period = period, state = state, exposure = exposure,
    landmark_cognition = landmark_cognition, covariates = covariates,
    standardization = standardization,
    factor_level_contract = factor_level_contract,
    missing_covariates = missing_covariates
  )
  warning_messages <- character()
  fit <- tryCatch(
    withCallingHandlers(
      nnet::multinom(
        formula = prepared$formula,
        data = prepared$data,
        Hess = TRUE,
        trace = FALSE,
        maxit = as.integer(maxit),
        MaxNWts = as.integer(MaxNWts),
        model = FALSE
      ),
      warning = function(warning) {
        warning_messages <<- unique(c(
          warning_messages, conditionMessage(warning)
        ))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(error) {
      stop("Locked event multinomial model failed: ",
           conditionMessage(error), call. = FALSE)
    }
  )
  if (!identical(fit$lev, c("N", "I", "D", "Mstar"))) {
    stop("Multinomial outcome reference/order changed unexpectedly.",
         call. = FALSE)
  }
  coefficients <- .em_tidy_coefficients(
    fit, exposure, landmark_cognition, prepared$covariate_map, conf_level
  )
  coefficients$inference_role <- "sensitivity"
  primary_model_based <- coefficients[
    coefficients$estimand == "I_vs_N_exposure", , drop = FALSE
  ]
  if (nrow(primary_model_based) != 1L ||
      any(!is.finite(primary_model_based$estimate)) ||
      any(!is.finite(primary_model_based$variance)) ||
      any(primary_model_based$variance <= 0)) {
    stop("I-vs-N exposure coefficient is unavailable.", call. = FALSE)
  }
  primary_model_based$inference_role <- "sensitivity"
  primary_model_based$inference_variant <-
    "model_based_hessian_sensitivity"
  covariance <- tryCatch(
    as.matrix(stats::vcov(fit)),
    error = function(error) {
      stop("Event-model covariance failed: ", conditionMessage(error),
           call. = FALSE)
    }
  )
  if (any(!is.finite(covariance))) {
    stop("Event-model covariance contains nonfinite values.", call. = FALSE)
  }
  hessian_eigen <- eigen(
    (fit$Hessian + t(fit$Hessian)) / 2,
    symmetric = TRUE, only.values = TRUE
  )$values
  diagnostics <- data.frame(
    converged = identical(fit$convergence, 0L),
    convergence_code = fit$convergence,
    input_participants_n = prepared$input_participants_n,
    fitted_participants_n = prepared$fitted_participants_n,
    input_communities_n = prepared$input_communities_n,
    input_participants_per_community_min_n =
      prepared$input_participants_per_community_min_n,
    input_participants_per_community_max_n =
      prepared$input_participants_per_community_max_n,
    fitted_communities_n = prepared$fitted_communities_n,
    fitted_participants_per_community_min_n =
      prepared$fitted_participants_per_community_min_n,
    fitted_participants_per_community_max_n =
      prepared$fitted_participants_per_community_max_n,
    input_rows_n = prepared$input_rows_n,
    fitted_likelihood_rows_n = prepared$fitted_rows_n,
    unresolved_U_rows_excluded_n = prepared$unresolved_rows_excluded_n,
    incomplete_covariate_participants_excluded_n =
      prepared$incomplete_covariate_participants_excluded_n,
    parameters_n = nrow(coefficients),
    log_likelihood = as.numeric(stats::logLik(fit)),
    AIC = stats::AIC(fit),
    hessian_min_eigenvalue = min(hessian_eigen),
    hessian_condition_number =
      max(abs(hessian_eigen)) / min(abs(hessian_eigen)),
    possible_separation = any(abs(coefficients$estimate) > 20) ||
      any(coefficients$std_error > 10),
    warnings_n = length(warning_messages),
    stringsAsFactors = FALSE
  )
  if (!diagnostics$converged) {
    stop("Event multinomial model did not converge.", call. = FALSE)
  }
  primary_cluster_robust <- if (.compute_cluster_robust) {
    .em_cluster_robust_primary(
      fit = fit,
      prepared = prepared,
      model_based_primary = primary_model_based,
      conf_level = conf_level
    )
  } else {
    NULL
  }
  participant_cluster_sensitivity <- if (.compute_cluster_robust) {
    .em_participant_cluster_robust_sensitivity(
      fit = fit,
      prepared = prepared,
      model_based_primary = primary_model_based,
      conf_level = conf_level
    )
  } else {
    NULL
  }
  diagnostics$community_cluster_robust_beta_I_computed <-
    .compute_cluster_robust
  diagnostics$community_clusters_n <- if (.compute_cluster_robust) {
    primary_cluster_robust$community_clusters_n
  } else {
    NA_integer_
  }
  diagnostics$community_cluster_robust_method <- if (.compute_cluster_robust) {
    .em_community_cluster_robust_method
  } else {
    NA_character_
  }
  diagnostics$participant_cluster_robust_sensitivity_computed <-
    .compute_cluster_robust
  diagnostics$participant_clusters_n <- if (.compute_cluster_robust) {
    participant_cluster_sensitivity$participant_clusters_n
  } else {
    NA_integer_
  }
  diagnostics$participant_cluster_robust_sensitivity_method <-
    if (.compute_cluster_robust) {
      .em_participant_cluster_robust_sensitivity_method
    } else {
      NA_character_
    }
  standardization_table <- data.frame(
    marker = prepared$standardization$marker,
    exposure = exposure,
    center = prepared$standardization$center,
    scale = prepared$standardization$scale,
    reference_n = prepared$standardization$reference_n,
    source = prepared$standardization$source,
    frozen_external = TRUE,
    stringsAsFactors = FALSE
  )
  specification <- data.frame(
    model = "pooled multinomial logit",
    reference_state = "N",
    modeled_states = "I;D;M*",
    Mstar_definition = "C + M",
    unresolved_U_in_likelihood = FALSE,
    history_levels = paste(.em_history_levels, collapse = ";"),
    exposure_by_history_interaction = FALSE,
    covariate_by_history_interaction = FALSE,
    midpoint_or_exact_event_time_used = FALSE,
    participant_level_fit_components_returned = FALSE,
    community_cluster_robust_beta_I_primary_implemented = TRUE,
    community_cluster_robust_beta_I_primary_computed = .compute_cluster_robust,
    participant_cluster_robust_beta_I_sensitivity_implemented = TRUE,
    participant_cluster_robust_beta_I_sensitivity_computed =
      .compute_cluster_robust,
    model_based_Hessian_beta_I_retained_as_sensitivity = TRUE,
    whole_community_pairs_bootstrap_implemented = TRUE,
    standardized_2020_risk_implemented = TRUE,
    stringsAsFactors = FALSE
  )
  input_contract <- list(
    id = id,
    community = community,
    marker = marker,
    period = period,
    state = state,
    exposure = exposure,
    landmark_cognition = landmark_cognition,
    covariates = covariates,
    missing_covariates = missing_covariates
  )
  aggregate_fit <- fit
  aggregate_fit[c("model", "fitted.values", "residuals", "weights")] <- NULL
  output <- list(
    coefficients = coefficients,
    primary_I_vs_N_exposure = primary_cluster_robust,
    participant_I_vs_N_exposure_sensitivity = participant_cluster_sensitivity,
    primary_I_vs_N_exposure_model_based_sensitivity = primary_model_based,
    beta_I_inference_contract = list(
      estimand = "I_vs_N_exposure",
      primary_variance_method = .em_cluster_robust_method,
      primary_computed = .compute_cluster_robust,
      complete_data_df_method = "community clusters G minus 1",
      participant_cluster_sensitivity_method =
        .em_participant_cluster_robust_sensitivity_method,
      model_based_sensitivity_method =
        "multinom observed-Hessian model-based",
      community_labels_returned = FALSE,
      participant_ids_returned = FALSE,
      participant_scores_returned = FALSE,
      participant_rows_returned = FALSE
    ),
    fit_diagnostics = diagnostics,
    state_qc = prepared$state_qc,
    history_outcome_qc = prepared$history_qc,
    exposure_standardization = standardization_table,
    standardization_contract = prepared$standardization,
    factor_level_contract = prepared$factor_level_contract,
    input_contract = input_contract,
    mi_core_fingerprint = .em_mi_core_fingerprint(prepared),
    community_spine_fingerprint = .em_community_spine_fingerprint(prepared),
    predictor_data_fingerprint = .em_predictor_data_fingerprint(prepared),
    formula = paste(deparse(prepared$formula), collapse = " "),
    specification = specification,
    fit_warnings = warning_messages,
    model_based_Hessian_covariance_sensitivity = covariance,
    fit = aggregate_fit
  )
  class(output) <- c("charls_event_multinomial", "list")
  output
}

#' Rubin-pool one multinomial coefficient from estimates and variances.
pool_event_rubin_coefficient <- function(
    estimates, variances, coefficient, complete_data_df = Inf,
    conf_level = 0.95,
    variance_method = "Rubin pooling of supplied within-imputation variances",
    inference_role = "unspecified") {
  if (!is.character(coefficient) || length(coefficient) != 1L ||
      is.na(coefficient) || !nzchar(coefficient)) {
    stop("`coefficient` must be one nonblank name.", call. = FALSE)
  }
  for (argument in c("variance_method", "inference_role")) {
    value <- get(argument)
    if (!is.character(value) || length(value) != 1L || is.na(value) ||
        !nzchar(value)) {
      stop("`", argument, "` must be one nonblank label.", call. = FALSE)
    }
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("`conf_level` must be strictly between 0 and 1.", call. = FALSE)
  }
  if (!is.numeric(complete_data_df) || length(complete_data_df) != 1L ||
      is.na(complete_data_df) || complete_data_df <= 0) {
    stop("`complete_data_df` must be positive or Inf.", call. = FALSE)
  }
  if (!is.numeric(estimates) || !is.numeric(variances) ||
      length(estimates) != length(variances) || length(estimates) < 2L ||
      any(!is.finite(estimates)) || any(!is.finite(variances)) ||
      any(variances < 0)) {
    stop("Rubin pooling needs >=2 finite estimates and nonnegative variances.",
         call. = FALSE)
  }
  m <- length(estimates)
  estimate <- mean(estimates)
  within <- mean(variances)
  between <- stats::var(estimates)
  inflation <- (1 + 1 / m) * between
  total <- within + inflation
  if (!is.finite(total) || total <= 0) {
    stop("Rubin total variance must be finite and positive.", call. = FALSE)
  }
  lambda <- inflation / total
  large_sample_df <- if (lambda > 0) {
    (m - 1) / lambda^2
  } else {
    Inf
  }
  observed_df <- if (is.finite(complete_data_df)) {
    (complete_data_df + 1) / (complete_data_df + 3) *
      complete_data_df * (1 - lambda)
  } else {
    Inf
  }
  df <- if (is.finite(large_sample_df) && is.finite(observed_df)) {
    large_sample_df * observed_df / (large_sample_df + observed_df)
  } else if (is.finite(observed_df)) {
    observed_df
  } else {
    large_sample_df
  }
  if (is.na(df) || df <= 0) {
    stop("Barnard-Rubin degrees of freedom are invalid.", call. = FALSE)
  }
  se <- sqrt(total)
  statistic <- estimate / se
  critical <- if (is.finite(df)) {
    stats::qt(1 - (1 - conf_level) / 2, df)
  } else {
    stats::qnorm(1 - (1 - conf_level) / 2)
  }
  p <- if (is.finite(df)) {
    2 * stats::pt(abs(statistic), df, lower.tail = FALSE)
  } else {
    2 * stats::pnorm(abs(statistic), lower.tail = FALSE)
  }
  low <- estimate - critical * se
  high <- estimate + critical * se
  relative_increase <- if (within > 0) inflation / within else Inf
  fraction_missing_information <- if (is.finite(relative_increase)) {
    (relative_increase + 2 / (df + 3)) / (relative_increase + 1)
  } else {
    1
  }
  mi_monte_carlo_error <- sqrt(between / m)
  data.frame(
    coefficient = coefficient,
    imputations_m = m,
    estimate = estimate,
    within_variance = within,
    between_variance = between,
    total_variance = total,
    std_error = se,
    df = df,
    complete_data_df = complete_data_df,
    large_sample_rubin_df = large_sample_df,
    observed_data_df = observed_df,
    df_method = if (is.finite(complete_data_df)) {
      "Barnard-Rubin with conservative complete-data df"
    } else {
      "large-sample Rubin"
    },
    statistic = statistic,
    p_value = p,
    conf_low = low,
    conf_high = high,
    odds_ratio = exp(estimate),
    odds_ratio_conf_low = exp(low),
    odds_ratio_conf_high = exp(high),
    relative_increase_in_variance = relative_increase,
    lambda = lambda,
    fraction_missing_information = fraction_missing_information,
    relative_efficiency = 1 / (1 + fraction_missing_information / m),
    mi_monte_carlo_error = mi_monte_carlo_error,
    mi_monte_carlo_error_over_std_error =
      mi_monte_carlo_error / se,
    variance_method = variance_method,
    inference_role = inference_role,
    stringsAsFactors = FALSE
  )
}

#' Extract and Rubin-pool beta_I across imputed event fits.
pool_event_model_coefficient <- function(
    fits, coefficient = "I_vs_N_exposure", conf_level = 0.95,
    variance_type = c(
      "community_cluster_robust",
      "participant_cluster_robust_sensitivity",
      "model_based_hessian_sensitivity"
    )) {
  variance_type <- match.arg(variance_type)
  if (!is.list(fits) || length(fits) < 2L ||
      any(!vapply(fits, inherits, logical(1L),
                  "charls_event_multinomial"))) {
    stop("`fits` must contain at least two event-model results.",
         call. = FALSE)
  }
  if (!identical(coefficient, "I_vs_N_exposure")) {
    stop(
      "The locked event-model pooling API supports beta_I only ",
      "(`I_vs_N_exposure`).", call. = FALSE
    )
  }
  .em_validate_fit_collection(fits)
  extracted <- lapply(seq_along(fits), function(i) {
    fit <- fits[[i]]
    table <- if (variance_type == "community_cluster_robust") {
      fit$primary_I_vs_N_exposure
    } else if (variance_type == "participant_cluster_robust_sensitivity") {
      fit$participant_I_vs_N_exposure_sensitivity
    } else {
      fit$primary_I_vs_N_exposure_model_based_sensitivity
    }
    required <- c(
      "estimand", "estimate", "variance", "variance_method",
      "inference_role", "inference_variant"
    )
    if (!is.data.frame(table) || nrow(table) != 1L ||
        !all(required %in% names(table)) ||
        !identical(table$estimand, coefficient) ||
        !is.finite(table$estimate) || !is.finite(table$variance) ||
        table$variance <= 0) {
      stop("beta_I inference is invalid in imputed event fit ", i, ".",
           call. = FALSE)
    }
    coefficient_row <- fit$coefficients[
      fit$coefficients$estimand == coefficient, , drop = FALSE
    ]
    if (nrow(coefficient_row) != 1L ||
        abs(table$estimate - coefficient_row$estimate) >
          100 * .Machine$double.eps * max(1, abs(table$estimate))) {
      stop("beta_I estimate disagrees with the fitted model in imputation ",
           i, ".", call. = FALSE)
    }
    reference_units_n <- if (variance_type == "community_cluster_robust") {
      fit$fit_diagnostics$fitted_communities_n
    } else {
      fit$fit_diagnostics$fitted_participants_n
    }
    community_size_min_n <- if (variance_type ==
        "community_cluster_robust") {
      fit$fit_diagnostics$fitted_participants_per_community_min_n
    } else {
      NA_real_
    }
    community_size_max_n <- if (variance_type ==
        "community_cluster_robust") {
      fit$fit_diagnostics$fitted_participants_per_community_max_n
    } else {
      NA_real_
    }
    if (variance_type == "community_cluster_robust") {
      privacy_columns <- c(
        "community_labels_returned",
        "participant_ids_returned", "participant_scores_returned",
        "participant_rows_returned"
      )
      valid_robust <-
        isTRUE(fit$beta_I_inference_contract$primary_computed) &&
        identical(table$variance_method,
                  .em_community_cluster_robust_method) &&
        identical(table$inference_role, "primary") &&
        identical(table$inference_variant,
                  "community_cluster_robust_primary") &&
        identical(table$cluster_level, "community") &&
        all(privacy_columns %in% names(table)) &&
        all(!vapply(table[privacy_columns], isTRUE, logical(1L))) &&
        is.numeric(table$community_clusters_n) &&
        length(table$community_clusters_n) == 1L &&
        is.finite(table$community_clusters_n) &&
        table$community_clusters_n >= 2L &&
        table$community_clusters_n == reference_units_n &&
        table$community_cluster_size_min_n == community_size_min_n &&
        table$community_cluster_size_max_n == community_size_max_n &&
        is.numeric(table$complete_data_df) &&
        length(table$complete_data_df) == 1L &&
        table$complete_data_df == table$community_clusters_n - 1
      if (!valid_robust) {
        stop("Community-cluster beta_I contract failed in imputation ",
             i, ".", call. = FALSE)
      }
    } else if (variance_type == "participant_cluster_robust_sensitivity") {
      privacy_columns <- c(
        "community_labels_returned",
        "participant_ids_returned", "participant_scores_returned",
        "participant_rows_returned"
      )
      valid_participant_sensitivity <-
        isTRUE(fit$beta_I_inference_contract$primary_computed) &&
        identical(
          table$variance_method,
          .em_participant_cluster_robust_sensitivity_method
        ) &&
        identical(table$inference_role, "sensitivity") &&
        identical(table$inference_variant,
                  "participant_cluster_robust_sensitivity") &&
        identical(table$cluster_level, "participant") &&
        all(privacy_columns %in% names(table)) &&
        all(!vapply(table[privacy_columns], isTRUE, logical(1L))) &&
        is.numeric(table$participant_clusters_n) &&
        length(table$participant_clusters_n) == 1L &&
        is.finite(table$participant_clusters_n) &&
        table$participant_clusters_n >= 2L &&
        table$participant_clusters_n == reference_units_n &&
        table$complete_data_df == table$participant_clusters_n - 1
      if (!valid_participant_sensitivity) {
        stop(
          "Participant-cluster beta_I sensitivity contract failed in ",
          "imputation ", i, ".", call. = FALSE
        )
      }
    } else if (!identical(
      table$variance_method, "multinom observed-Hessian model-based"
    ) || !identical(table$inference_role, "sensitivity") ||
        !identical(table$inference_variant,
                   "model_based_hessian_sensitivity")) {
      stop("Model-based beta_I sensitivity contract failed in imputation ",
           i, ".", call. = FALSE)
    }
    c(
      estimate = table$estimate,
      variance = table$variance,
      reference_units_n = reference_units_n,
      community_size_min_n = community_size_min_n,
      community_size_max_n = community_size_max_n
    )
  })
  extracted <- do.call(rbind, extracted)
  if (any(!is.finite(extracted[, c(
      "estimate", "variance", "reference_units_n"
    ), drop = FALSE])) || any(extracted[, "reference_units_n"] < 2)) {
    stop("Cross-imputation beta_I inputs are nonfinite or underclustered.",
         call. = FALSE)
  }
  complete_data_df <- min(extracted[, "reference_units_n"] - 1)
  pooled <- pool_event_rubin_coefficient(
    extracted[, "estimate"], extracted[, "variance"],
    coefficient = coefficient,
    complete_data_df = complete_data_df,
    conf_level = conf_level,
    variance_method = if (variance_type == "community_cluster_robust") {
      paste(
        "Rubin pooling of community-cluster robust within-imputation",
        "variances"
      )
    } else if (variance_type == "participant_cluster_robust_sensitivity") {
      paste(
        "Rubin pooling of participant-cluster robust within-imputation",
        "variances (sensitivity)"
      )
    } else {
      paste(
        "Rubin pooling of multinom observed-Hessian model-based variances",
        "(sensitivity)"
      )
    },
    inference_role = if (variance_type == "community_cluster_robust") {
      "primary"
    } else {
      "sensitivity"
    }
  )
  pooled$within_imputation_variance_method <-
    if (variance_type == "community_cluster_robust") {
      .em_community_cluster_robust_method
    } else if (variance_type == "participant_cluster_robust_sensitivity") {
      .em_participant_cluster_robust_sensitivity_method
    } else {
      "multinom observed-Hessian model-based"
    }
  pooled$inference_variant <- if (variance_type ==
      "community_cluster_robust") {
    "community_cluster_robust_primary"
  } else {
    variance_type
  }
  pooled$cluster_level <- if (variance_type == "community_cluster_robust") {
    "community"
  } else if (variance_type == "participant_cluster_robust_sensitivity") {
    "participant"
  } else {
    "not_clustered"
  }
  pooled$community_clusters_min_n <- if (variance_type ==
      "community_cluster_robust") {
    as.integer(min(extracted[, "reference_units_n"]))
  } else {
    NA_integer_
  }
  pooled$community_clusters_max_n <- if (variance_type ==
      "community_cluster_robust") {
    as.integer(max(extracted[, "reference_units_n"]))
  } else {
    NA_integer_
  }
  pooled$community_cluster_size_min_n <- if (variance_type ==
      "community_cluster_robust") {
    as.integer(min(extracted[, "community_size_min_n"], na.rm = TRUE))
  } else {
    NA_integer_
  }
  pooled$community_cluster_size_max_n <- if (variance_type ==
      "community_cluster_robust") {
    as.integer(max(extracted[, "community_size_max_n"], na.rm = TRUE))
  } else {
    NA_integer_
  }
  pooled$participant_clusters_min_n <- if (variance_type ==
      "participant_cluster_robust_sensitivity") {
    as.integer(min(extracted[, "reference_units_n"]))
  } else {
    NA_integer_
  }
  pooled$participant_clusters_max_n <- if (variance_type ==
      "participant_cluster_robust_sensitivity") {
    as.integer(max(extracted[, "reference_units_n"]))
  } else {
    NA_integer_
  }
  pooled$complete_data_df_method <- if (variance_type ==
      "community_cluster_robust") {
    "minimum community-cluster count across imputations minus 1"
  } else if (variance_type == "participant_cluster_robust_sensitivity") {
    "minimum participant-cluster count across imputations minus 1 (sensitivity)"
  } else {
    "minimum fitted-participant count across imputations minus 1 (sensitivity)"
  }
  pooled$community_labels_returned <- FALSE
  pooled$participant_ids_returned <- FALSE
  pooled$participant_scores_returned <- FALSE
  pooled$participant_rows_returned <- FALSE
  pooled
}

#' Pool community-primary and two sensitivity beta_I inferences across MI fits.
pool_event_I_vs_N_exposure_inference <- function(fits, conf_level = 0.95) {
  output <- list(
    primary_community_cluster_robust = pool_event_model_coefficient(
      fits,
      coefficient = "I_vs_N_exposure",
      conf_level = conf_level,
      variance_type = "community_cluster_robust"
    ),
    participant_cluster_robust_sensitivity = pool_event_model_coefficient(
      fits,
      coefficient = "I_vs_N_exposure",
      conf_level = conf_level,
      variance_type = "participant_cluster_robust_sensitivity"
    ),
    model_based_hessian_sensitivity = pool_event_model_coefficient(
      fits,
      coefficient = "I_vs_N_exposure",
      conf_level = conf_level,
      variance_type = "model_based_hessian_sensitivity"
    ),
    privacy_contract = data.frame(
      community_labels_returned = FALSE,
      participant_ids_returned = FALSE,
      participant_scores_returned = FALSE,
      participant_rows_returned = FALSE,
      stringsAsFactors = FALSE
    )
  )
  class(output) <- c("charls_event_beta_I_mi_inference", "list")
  output
}

.em_validate_event_fit <- function(fit) {
  required <- c(
    "fit", "formula", "factor_level_contract", "standardization_contract",
    "exposure_standardization", "input_contract", "mi_core_fingerprint",
    "community_spine_fingerprint", "predictor_data_fingerprint",
    "coefficients", "primary_I_vs_N_exposure",
    "participant_I_vs_N_exposure_sensitivity",
    "primary_I_vs_N_exposure_model_based_sensitivity",
    "beta_I_inference_contract", "fit_diagnostics"
  )
  if (!inherits(fit, "charls_event_multinomial") ||
      !all(required %in% names(fit)) || !inherits(fit$fit, "multinom")) {
    stop("`fit` must be a current `fit_event_multinomial()` result.",
         call. = FALSE)
  }
  contract_names <- c(
    "id", "community", "marker", "period", "state", "exposure",
    "landmark_cognition", "covariates", "missing_covariates"
  )
  if (!is.list(fit$input_contract) ||
      !all(contract_names %in% names(fit$input_contract)) ||
      !identical(fit$input_contract$covariates, .em_locked_covariates)) {
    stop("The fitted event-model input contract is incomplete.",
         call. = FALSE)
  }
  fingerprint <- fit$predictor_data_fingerprint
  if (!is.list(fingerprint) ||
      !identical(fingerprint$schema, "charls_event_fitted_predictors_v2") ||
      !identical(fingerprint$algorithm, "SHA-256") ||
      !identical(fingerprint$serialization_version, 3L) ||
      !is.character(fingerprint$digest) || length(fingerprint$digest) != 1L ||
      is.na(fingerprint$digest) ||
      !grepl("^[[:xdigit:]]{64}$", fingerprint$digest)) {
    stop("The fitted event-model predictor-data fingerprint is invalid.",
         call. = FALSE)
  }
  mi_core <- fit$mi_core_fingerprint
  if (!is.list(mi_core) ||
      !identical(mi_core$schema, "charls_event_mi_core_v2") ||
      !identical(mi_core$algorithm, "SHA-256") ||
      !identical(mi_core$serialization_version, 3L) ||
      !is.character(mi_core$digest) || length(mi_core$digest) != 1L ||
      is.na(mi_core$digest) ||
      !grepl("^[[:xdigit:]]{64}$", mi_core$digest) ||
      !identical(mi_core$participant_keys_returned, FALSE) ||
      !identical(mi_core$participant_rows_returned, FALSE)) {
    stop("The fitted event-model MI core fingerprint is invalid.",
         call. = FALSE)
  }
  community_spine <- fit$community_spine_fingerprint
  valid_community_spine <-
    is.list(community_spine) &&
    identical(community_spine$schema, "charls_event_community_spine_v1") &&
    identical(community_spine$algorithm, "SHA-256") &&
    identical(community_spine$serialization_version, 3L) &&
    is.character(community_spine$digest) &&
    length(community_spine$digest) == 1L &&
    !is.na(community_spine$digest) &&
    grepl("^[[:xdigit:]]{64}$", community_spine$digest) &&
    is.numeric(community_spine$communities_n) &&
    length(community_spine$communities_n) == 1L &&
    is.finite(community_spine$communities_n) &&
    community_spine$communities_n >= 2L &&
    is.numeric(community_spine$participants_per_community_min_n) &&
    is.finite(community_spine$participants_per_community_min_n) &&
    community_spine$participants_per_community_min_n >= 1L &&
    is.numeric(community_spine$participants_per_community_max_n) &&
    is.finite(community_spine$participants_per_community_max_n) &&
    community_spine$participants_per_community_max_n >=
      community_spine$participants_per_community_min_n &&
    identical(community_spine$community_labels_returned, FALSE) &&
    identical(community_spine$participant_keys_returned, FALSE) &&
    identical(community_spine$participant_rows_returned, FALSE)
  if (!valid_community_spine) {
    stop("The fitted event-model community-spine fingerprint is invalid.",
         call. = FALSE)
  }
  if (any(c("model", "fitted.values", "residuals", "weights") %in%
          names(fit$fit))) {
    stop("The returned multinomial fit retains participant-level components.",
         call. = FALSE)
  }
  inference_contract <- fit$beta_I_inference_contract
  inference_names <- c(
    "estimand", "primary_variance_method", "primary_computed",
    "complete_data_df_method", "participant_cluster_sensitivity_method",
    "model_based_sensitivity_method", "community_labels_returned",
    "participant_ids_returned", "participant_scores_returned",
    "participant_rows_returned"
  )
  valid_inference_contract <-
    is.list(inference_contract) &&
    all(inference_names %in% names(inference_contract)) &&
    identical(inference_contract$estimand, "I_vs_N_exposure") &&
    identical(inference_contract$primary_variance_method,
              .em_community_cluster_robust_method) &&
    is.logical(inference_contract$primary_computed) &&
    length(inference_contract$primary_computed) == 1L &&
    !is.na(inference_contract$primary_computed) &&
    identical(
      inference_contract$complete_data_df_method,
      "community clusters G minus 1"
    ) &&
    identical(
      inference_contract$participant_cluster_sensitivity_method,
      .em_participant_cluster_robust_sensitivity_method
    ) &&
    identical(
      inference_contract$model_based_sensitivity_method,
      "multinom observed-Hessian model-based"
    ) &&
    !isTRUE(inference_contract$community_labels_returned) &&
    !isTRUE(inference_contract$participant_ids_returned) &&
    !isTRUE(inference_contract$participant_scores_returned) &&
    !isTRUE(inference_contract$participant_rows_returned)
  if (!valid_inference_contract) {
    stop("The fitted beta_I inference contract is invalid.", call. = FALSE)
  }
  model_based <- fit$primary_I_vs_N_exposure_model_based_sensitivity
  valid_model_based <-
    is.data.frame(model_based) && nrow(model_based) == 1L &&
    all(c("estimand", "estimate", "variance", "variance_method",
          "inference_role", "inference_variant") %in% names(model_based)) &&
    identical(model_based$estimand, "I_vs_N_exposure") &&
    is.finite(model_based$estimate) && is.finite(model_based$variance) &&
    model_based$variance > 0 &&
    identical(model_based$variance_method,
              "multinom observed-Hessian model-based") &&
    identical(model_based$inference_role, "sensitivity") &&
    identical(model_based$inference_variant,
              "model_based_hessian_sensitivity")
  if (!valid_model_based) {
    stop("The model-based beta_I sensitivity row is invalid.", call. = FALSE)
  }
  diagnostic_fields <- c(
    "input_communities_n", "input_participants_per_community_min_n",
    "input_participants_per_community_max_n",
    "fitted_participants_n", "fitted_communities_n",
    "fitted_participants_per_community_min_n",
    "fitted_participants_per_community_max_n",
    "community_cluster_robust_beta_I_computed", "community_clusters_n",
    "community_cluster_robust_method",
    "participant_cluster_robust_sensitivity_computed",
    "participant_clusters_n",
    "participant_cluster_robust_sensitivity_method"
  )
  if (!is.data.frame(fit$fit_diagnostics) ||
      nrow(fit$fit_diagnostics) != 1L ||
      !all(diagnostic_fields %in% names(fit$fit_diagnostics))) {
    stop("The beta_I fit diagnostics are incomplete.", call. = FALSE)
  }
  if (!is.data.frame(fit$coefficients) ||
      !all(c("estimand", "estimate", "variance") %in%
           names(fit$coefficients))) {
    stop("The fitted coefficient table is invalid.", call. = FALSE)
  }
  coefficient_row <- fit$coefficients[
    fit$coefficients$estimand == "I_vs_N_exposure", , drop = FALSE
  ]
  if (nrow(coefficient_row) != 1L ||
      abs(model_based$estimate - coefficient_row$estimate) >
        100 * .Machine$double.eps * max(1, abs(model_based$estimate))) {
    stop("The model-based beta_I row disagrees with fitted coefficients.",
         call. = FALSE)
  }
  diagnostics <- fit$fit_diagnostics
  community_counts_match <-
    diagnostics$input_communities_n == community_spine$communities_n &&
    diagnostics$input_participants_per_community_min_n ==
      community_spine$participants_per_community_min_n &&
    diagnostics$input_participants_per_community_max_n ==
      community_spine$participants_per_community_max_n
  if (!isTRUE(community_counts_match)) {
    stop("The fitted community count/range disagrees with its spine binding.",
         call. = FALSE)
  }
  if (isTRUE(inference_contract$primary_computed)) {
    robust <- fit$primary_I_vs_N_exposure
    privacy_columns <- c(
      "community_labels_returned",
      "participant_ids_returned", "participant_scores_returned",
      "participant_rows_returned"
    )
    valid_robust <-
      is.data.frame(robust) && nrow(robust) == 1L &&
      all(c(
        "estimand", "estimate", "variance", "variance_method",
        "inference_role", "inference_variant", "cluster_level",
        "community_clusters_n",
        "community_cluster_size_min_n", "community_cluster_size_max_n",
        "complete_data_df",
        privacy_columns
      ) %in% names(robust)) &&
      identical(robust$estimand, "I_vs_N_exposure") &&
      is.finite(robust$estimate) && is.finite(robust$variance) &&
      robust$variance > 0 &&
      abs(robust$estimate - model_based$estimate) <=
        100 * .Machine$double.eps * max(1, abs(robust$estimate)) &&
      identical(robust$variance_method,
                .em_community_cluster_robust_method) &&
      identical(robust$inference_role, "primary") &&
      identical(robust$inference_variant,
                "community_cluster_robust_primary") &&
      identical(robust$cluster_level, "community") &&
      all(!vapply(robust[privacy_columns], isTRUE, logical(1L))) &&
      is.finite(robust$community_clusters_n) &&
      robust$community_clusters_n >= 2L &&
      robust$community_clusters_n == diagnostics$fitted_communities_n &&
      robust$community_cluster_size_min_n ==
        diagnostics$fitted_participants_per_community_min_n &&
      robust$community_cluster_size_max_n ==
        diagnostics$fitted_participants_per_community_max_n &&
      robust$complete_data_df == robust$community_clusters_n - 1 &&
      isTRUE(diagnostics$community_cluster_robust_beta_I_computed) &&
      diagnostics$community_clusters_n == robust$community_clusters_n &&
      identical(
        diagnostics$community_cluster_robust_method,
        .em_community_cluster_robust_method
      )
    if (!valid_robust) {
      stop("The primary community-cluster beta_I row is invalid.",
           call. = FALSE)
    }
    participant <- fit$participant_I_vs_N_exposure_sensitivity
    valid_participant <-
      is.data.frame(participant) && nrow(participant) == 1L &&
      all(c(
        "estimand", "estimate", "variance", "variance_method",
        "inference_role", "inference_variant", "cluster_level",
        "participant_clusters_n",
        "complete_data_df", privacy_columns
      ) %in% names(participant)) &&
      identical(participant$estimand, "I_vs_N_exposure") &&
      is.finite(participant$estimate) && is.finite(participant$variance) &&
      participant$variance > 0 &&
      abs(participant$estimate - model_based$estimate) <=
        100 * .Machine$double.eps * max(1, abs(participant$estimate)) &&
      identical(
        participant$variance_method,
        .em_participant_cluster_robust_sensitivity_method
      ) &&
      identical(participant$inference_role, "sensitivity") &&
      identical(participant$inference_variant,
                "participant_cluster_robust_sensitivity") &&
      identical(participant$cluster_level, "participant") &&
      all(!vapply(participant[privacy_columns], isTRUE, logical(1L))) &&
      is.finite(participant$participant_clusters_n) &&
      participant$participant_clusters_n == diagnostics$fitted_participants_n &&
      participant$complete_data_df == participant$participant_clusters_n - 1 &&
      isTRUE(diagnostics$participant_cluster_robust_sensitivity_computed) &&
      diagnostics$participant_clusters_n == participant$participant_clusters_n &&
      identical(
        diagnostics$participant_cluster_robust_sensitivity_method,
        .em_participant_cluster_robust_sensitivity_method
      )
    if (!valid_participant) {
      stop("The participant-cluster beta_I sensitivity row is invalid.",
           call. = FALSE)
    }
  } else if (!is.null(fit$primary_I_vs_N_exposure) ||
             !is.null(fit$participant_I_vs_N_exposure_sensitivity) ||
             isTRUE(diagnostics$community_cluster_robust_beta_I_computed) ||
             isTRUE(diagnostics$participant_cluster_robust_sensitivity_computed) ||
             !is.na(diagnostics$community_clusters_n) ||
             !is.na(diagnostics$community_cluster_robust_method) ||
             !is.na(diagnostics$participant_clusters_n) ||
             !is.na(diagnostics$participant_cluster_robust_sensitivity_method)) {
    stop("A skipped cluster-robust inference has inconsistent output.",
         call. = FALSE)
  }
  invisible(TRUE)
}

.em_reprepare_from_fit <- function(fit, data) {
  .em_validate_event_fit(fit)
  input <- fit$input_contract
  prepared <- .em_prepare_data(
    data = data,
    id = input$id,
    community = input$community,
    marker = input$marker,
    period = input$period,
    state = input$state,
    exposure = input$exposure,
    landmark_cognition = input$landmark_cognition,
    covariates = input$covariates,
    standardization = fit$standardization_contract,
    factor_level_contract = fit$factor_level_contract,
    missing_covariates = input$missing_covariates
  )
  formula_text <- paste(deparse(prepared$formula), collapse = " ")
  if (!identical(formula_text, fit$formula)) {
    stop("Prediction data do not reproduce the fitted event formula.",
         call. = FALSE)
  }
  counts_match <-
    prepared$input_rows_n == fit$fit_diagnostics$input_rows_n &&
    prepared$input_participants_n ==
      fit$fit_diagnostics$input_participants_n &&
    prepared$fitted_rows_n ==
      fit$fit_diagnostics$fitted_likelihood_rows_n &&
    prepared$fitted_participants_n ==
      fit$fit_diagnostics$fitted_participants_n &&
    prepared$input_communities_n ==
      fit$fit_diagnostics$input_communities_n &&
    prepared$input_participants_per_community_min_n ==
      fit$fit_diagnostics$input_participants_per_community_min_n &&
    prepared$input_participants_per_community_max_n ==
      fit$fit_diagnostics$input_participants_per_community_max_n &&
    prepared$fitted_communities_n ==
      fit$fit_diagnostics$fitted_communities_n &&
    prepared$fitted_participants_per_community_min_n ==
      fit$fit_diagnostics$fitted_participants_per_community_min_n &&
    prepared$fitted_participants_per_community_max_n ==
      fit$fit_diagnostics$fitted_participants_per_community_max_n
  if (!counts_match || !identical(prepared$state_qc, fit$state_qc) ||
      !identical(prepared$history_qc, fit$history_outcome_qc)) {
    stop("Prediction data do not reproduce the fitted aggregate flow.",
         call. = FALSE)
  }
  mi_core <- .em_mi_core_fingerprint(prepared)
  if (!identical(mi_core$digest, fit$mi_core_fingerprint$digest)) {
    stop("Prediction data do not reproduce the fitted MI core fingerprint.",
         call. = FALSE)
  }
  community_spine <- .em_community_spine_fingerprint(prepared)
  if (!identical(
      community_spine$digest, fit$community_spine_fingerprint$digest
    )) {
    stop(
      "Prediction data do not reproduce the fitted community-spine fingerprint.",
      call. = FALSE
    )
  }
  fingerprint <- .em_predictor_data_fingerprint(prepared)
  if (!identical(fingerprint$digest,
                 fit$predictor_data_fingerprint$digest)) {
    stop(
      "Prediction data do not reproduce the fitted predictor-data fingerprint.",
      call. = FALSE
    )
  }
  prepared
}

.em_predict_state_probabilities <- function(model, newdata) {
  probability <- tryCatch(
    stats::predict(model, newdata = newdata, type = "probs"),
    error = function(error) {
      invisible(error)
      stop("Event-state probability prediction failed.", call. = FALSE)
    }
  )
  if (is.null(dim(probability))) {
    probability <- matrix(
      probability, nrow = 1L,
      dimnames = list(NULL, names(probability))
    )
  } else {
    probability <- as.matrix(probability)
  }
  required <- c("N", "I", "D", "Mstar")
  if (is.null(colnames(probability)) &&
      identical(model$lev, required) && ncol(probability) == length(required)) {
    colnames(probability) <- required
  }
  if (nrow(probability) != nrow(newdata) ||
      is.null(colnames(probability)) ||
      !setequal(colnames(probability), required)) {
    stop("Predicted event-state probabilities have an invalid shape.",
         call. = FALSE)
  }
  probability <- probability[, required, drop = FALSE]
  row_sum <- rowSums(probability)
  if (any(!is.finite(probability)) || any(probability < -1e-12) ||
      any(probability > 1 + 1e-12) ||
      any(!is.finite(row_sum)) || any(abs(row_sum - 1) > 1e-8)) {
    stop("Predicted event-state probabilities are invalid.", call. = FALSE)
  }
  probability[probability < 0] <- 0
  probability[probability > 1] <- 1
  probability / rowSums(probability)
}

.em_standardized_risk_for_z <- function(fit, participant_data, exposure_z) {
  predictions <- lapply(.em_history_levels, function(history) {
    newdata <- participant_data
    newdata$.em_history <- factor(history, levels = .em_history_levels)
    newdata$.em_exposure_z <- exposure_z
    .em_predict_state_probabilities(fit$fit, newdata)
  })
  p18 <- predictions[[1L]]
  p20_after_n <- predictions[[2L]]
  p20_after_m <- predictions[[3L]]
  final <- cbind(
    N = p18[, "N"] * p20_after_n[, "N"] +
      p18[, "Mstar"] * p20_after_m[, "N"],
    I = p18[, "I"] + p18[, "N"] * p20_after_n[, "I"] +
      p18[, "Mstar"] * p20_after_m[, "I"],
    D = p18[, "D"] + p18[, "N"] * p20_after_n[, "D"] +
      p18[, "Mstar"] * p20_after_m[, "D"],
    Mstar = p18[, "N"] * p20_after_n[, "Mstar"] +
      p18[, "Mstar"] * p20_after_m[, "Mstar"]
  )
  final_sum <- rowSums(final)
  if (any(!is.finite(final)) || any(final < -1e-12) ||
      any(final > 1 + 1e-12) || any(abs(final_sum - 1) > 1e-8)) {
    stop("Recursive 2020 event-state probabilities are invalid.",
         call. = FALSE)
  }
  risk <- colMeans(final)
  list(
    risk = risk,
    max_participant_probability_sum_error = max(abs(final_sum - 1)),
    min_participant_probability = min(final),
    max_participant_probability = max(final)
  )
}

#' Model-standardize cumulative 2020 state risks at exposure Z=0 and Z=1.
standardize_event_2020_risks <- function(fit, data) {
  prepared <- .em_reprepare_from_fit(fit, data)
  participant_row <- !duplicated(as.character(prepared$data$.em_id))
  participant_data <- prepared$data[participant_row, , drop = FALSE]
  rownames(participant_data) <- NULL
  if (nrow(participant_data) != prepared$fitted_participants_n) {
    stop("The event analysis distribution is not participant-unique.",
         call. = FALSE)
  }
  by_z <- lapply(c(0, 1), function(z) {
    .em_standardized_risk_for_z(fit, participant_data, z)
  })
  state_order <- c("I", "D", "Mstar", "N")
  state_risks <- do.call(rbind, lapply(seq_along(by_z), function(i) {
    risk <- by_z[[i]]$risk[state_order]
    data.frame(
      exposure_z = c(0, 1)[i],
      state = c("I", "D", "M*", "N"),
      risk = as.numeric(risk),
      participants_standardized_n = nrow(participant_data),
      stringsAsFactors = FALSE
    )
  }))
  rownames(state_risks) <- NULL
  risk_i <- state_risks$risk[state_risks$state == "I"]
  if (length(risk_i) != 2L || any(!is.finite(risk_i)) || risk_i[1L] <= 0) {
    stop("The standardized I-state risk cannot define the locked RD/RR.",
         call. = FALSE)
  }
  contrast <- data.frame(
    estimand = "2020 first-detected impairment",
    risk_z0 = risk_i[1L],
    risk_z1 = risk_i[2L],
    risk_difference_z1_minus_z0 = risk_i[2L] - risk_i[1L],
    risk_ratio_z1_over_z0 = risk_i[2L] / risk_i[1L],
    stringsAsFactors = FALSE
  )
  diagnostics <- do.call(rbind, lapply(seq_along(by_z), function(i) {
    data.frame(
      exposure_z = c(0, 1)[i],
      final_state_risk_sum = sum(by_z[[i]]$risk),
      max_participant_probability_sum_error =
        by_z[[i]]$max_participant_probability_sum_error,
      min_participant_probability = by_z[[i]]$min_participant_probability,
      max_participant_probability = by_z[[i]]$max_participant_probability,
      stringsAsFactors = FALSE
    )
  }))
  output <- list(
    state_risks = state_risks,
    impairment_contrast = contrast,
    diagnostics = diagnostics,
    specification = data.frame(
      target_visit = 2020L,
      exposure_settings = "Z=0;Z=1",
      recursion = paste(
        "2018 I/D absorbed; 2018 N uses history 2;",
        "2018 M* uses history 3"
      ),
      U_handling = paste(
        "U excluded from likelihood; returning U histories inform history 3;",
        "no separate U probability is manufactured"
      ),
      averaging_distribution =
        "one row per participant contributing >=1 fitted likelihood row",
      probability_scope =
        "four-state modeled non-U process; not an unconditional six-state risk",
      interpretation = "association under the modeled observed-visit process",
      midpoint_or_exact_event_time_used = FALSE,
      participant_rows_returned = FALSE,
      stringsAsFactors = FALSE
    )
  )
  class(output) <- c("charls_event_standardized_risk", "list")
  output
}

.em_validate_fit_collection <- function(fits) {
  if (!is.list(fits) || !length(fits) ||
      any(!vapply(fits, inherits, logical(1L),
                  "charls_event_multinomial"))) {
    stop("`fits` must be a nonempty list of event-model fits.",
         call. = FALSE)
  }
  lapply(fits, .em_validate_event_fit)
  reference <- fits[[1L]]
  compatible <- vapply(fits, function(fit) {
    identical(fit$formula, reference$formula) &&
      identical(fit$factor_level_contract,
                reference$factor_level_contract) &&
      identical(fit$exposure_standardization,
                reference$exposure_standardization) &&
      identical(fit$input_contract, reference$input_contract)
  }, logical(1L))
  if (any(!compatible)) {
    stop("Event fits do not share formula, levels, scaling, and inputs.",
         call. = FALSE)
  }
  core_compatible <- vapply(fits, function(fit) {
    identical(
      fit$mi_core_fingerprint$digest,
      reference$mi_core_fingerprint$digest
    )
  }, logical(1L))
  if (any(!core_compatible)) {
    stop(
      "Event fits do not share one analytic participant/fixed-event MI core.",
      call. = FALSE
    )
  }
  community_compatible <- vapply(fits, function(fit) {
    identical(
      fit$community_spine_fingerprint$digest,
      reference$community_spine_fingerprint$digest
    ) &&
      identical(
        fit$community_spine_fingerprint$communities_n,
        reference$community_spine_fingerprint$communities_n
      ) &&
      identical(
        fit$community_spine_fingerprint$participants_per_community_min_n,
        reference$community_spine_fingerprint$participants_per_community_min_n
      ) &&
      identical(
        fit$community_spine_fingerprint$participants_per_community_max_n,
        reference$community_spine_fingerprint$participants_per_community_max_n
      )
  }, logical(1L))
  if (any(!community_compatible)) {
    stop(
      "Event fits do not share one participant-to-community MI spine.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.em_normalize_datasets <- function(datasets) {
  if (is.data.frame(datasets)) datasets <- list(datasets)
  if (!is.list(datasets) || !length(datasets) ||
      any(!vapply(datasets, is.data.frame, logical(1L)))) {
    stop("`datasets` must be a data.frame or nonempty list of data.frames.",
         call. = FALSE)
  }
  datasets
}

.em_validate_mi_alignment <- function(datasets, input_contract) {
  datasets <- .em_normalize_datasets(datasets)
  id <- input_contract$id
  community <- input_contract$community
  period <- input_contract$period
  state <- input_contract$state
  exposure <- input_contract$exposure
  cognition <- input_contract$landmark_cognition
  required <- c(
    id, community, input_contract$marker, "cohort", period, state, exposure,
    cognition,
    "scheduled_start_wave", "scheduled_end_wave", "impairment_event",
    "competing_death", "terminal_event"
  )
  signatures <- lapply(datasets, function(data) {
    .em_require_columns(data, required, "imputed B-event data")
    id_value <- as.character(data[[id]])
    community_value <- as.character(data[[community]])
    period_value <- .em_numeric(data[[period]], period)
    if (anyNA(id_value) || any(!nzchar(id_value)) ||
        anyNA(community_value) || any(!nzchar(community_value)) ||
        anyNA(period_value) ||
        any(!.em_constant_within_id(community_value, id_value))) {
      stop("An imputed B-event dataset has invalid community/key mapping.",
           call. = FALSE)
    }
    if (anyDuplicated(paste(id_value, period_value, sep = "\r"))) {
      stop("An imputed B-event dataset has duplicate participant-period keys.",
           call. = FALSE)
    }
    order_index <- order(
      community_value, id_value, period_value, method = "radix"
    )
    data.frame(
      community = community_value[order_index],
      id = id_value[order_index],
      period = period_value[order_index],
      marker = as.character(data[[input_contract$marker]])[order_index],
      cohort = as.character(data$cohort)[order_index],
      state = as.character(data[[state]])[order_index],
      exposure = .em_numeric(data[[exposure]], exposure)[order_index],
      cognition = .em_numeric(data[[cognition]], cognition)[order_index],
      scheduled_start = data$scheduled_start_wave[order_index],
      scheduled_end = data$scheduled_end_wave[order_index],
      impairment = data$impairment_event[order_index],
      death = data$competing_death[order_index],
      terminal = data$terminal_event[order_index],
      stringsAsFactors = FALSE
    )
  })
  reference <- signatures[[1L]]
  aligned <- vapply(signatures, identical, logical(1L), y = reference)
  if (any(!aligned)) {
    stop(
      paste(
        "Imputed B-event datasets differ in community/participant/state/",
        "exposure spine."
      ),
      call. = FALSE
    )
  }
  participant_row <- !duplicated(reference$id)
  participant_map <- reference[
    participant_row, c("community", "id"), drop = FALSE
  ]
  if (anyDuplicated(participant_map$id) ||
      length(unique(participant_map$community)) < 2L) {
    stop("The aligned MI community spine is invalid or underclustered.",
         call. = FALSE)
  }
  ordered_communities <- sort(
    unique(participant_map$community), method = "radix"
  )
  community_sizes <- table(participant_map$community)
  list(
    ordered_ids = sort(unique(participant_map$id), method = "radix"),
    ordered_communities = ordered_communities,
    communities_n = as.integer(length(ordered_communities)),
    participants_per_community_min_n = as.integer(min(community_sizes)),
    participants_per_community_max_n = as.integer(max(community_sizes)),
    community_labels_returned = FALSE,
    participant_ids_returned = FALSE,
    participant_rows_returned = FALSE
  )
}

.em_extract_risk_estimands <- function(risk) {
  state <- risk$state_risks
  get_risk <- function(z, s) {
    value <- state$risk[state$exposure_z == z & state$state == s]
    if (length(value) != 1L || !is.finite(value)) {
      stop("A standardized state risk is unavailable.", call. = FALSE)
    }
    value
  }
  z0_i <- get_risk(0, "I")
  z1_i <- get_risk(1, "I")
  c(
    risk_z0_I = z0_i,
    risk_z0_D = get_risk(0, "D"),
    risk_z0_Mstar = get_risk(0, "M*"),
    risk_z0_N = get_risk(0, "N"),
    risk_z1_I = z1_i,
    risk_z1_D = get_risk(1, "D"),
    risk_z1_Mstar = get_risk(1, "M*"),
    risk_z1_N = get_risk(1, "N"),
    I_risk_difference = z1_i - z0_i,
    I_risk_ratio = z1_i / z0_i
  )
}

.em_combine_mi_risks <- function(risks) {
  estimates <- vapply(risks, .em_extract_risk_estimands, numeric(10L))
  if (is.null(dim(estimates))) estimates <- matrix(estimates, ncol = 1L)
  pooled_state <- rowMeans(estimates[1:8, , drop = FALSE])
  z0_i <- pooled_state["risk_z0_I"]
  z1_i <- pooled_state["risk_z1_I"]
  pooled <- c(
    pooled_state,
    I_risk_difference = unname(z1_i - z0_i),
    I_risk_ratio = unname(z1_i / z0_i)
  )
  if (any(!is.finite(pooled))) {
    stop("MI-combined standardized risks are nonfinite.", call. = FALSE)
  }
  pooled
}

#' Combine model-standardized 2020 risks across imputed event datasets.
standardize_event_2020_risks_mi <- function(fits, datasets) {
  datasets <- .em_normalize_datasets(datasets)
  .em_validate_fit_collection(fits)
  if (length(fits) != length(datasets)) {
    stop("`fits` and `datasets` must have the same length.", call. = FALSE)
  }
  alignment <- .em_validate_mi_alignment(
    datasets, fits[[1L]]$input_contract
  )
  risks <- Map(standardize_event_2020_risks, fits, datasets)
  standardized_n <- vapply(risks, function(x) {
    value <- unique(x$state_risks$participants_standardized_n)
    if (length(value) != 1L || !is.finite(value)) return(NA_real_)
    value
  }, numeric(1L))
  if (any(!is.finite(standardized_n)) ||
      length(unique(standardized_n)) != 1L) {
    stop("Imputed fits do not share one standardization population size.",
         call. = FALSE)
  }
  pooled <- .em_combine_mi_risks(risks)
  state_risks <- data.frame(
    exposure_z = rep(c(0, 1), each = 4L),
    state = rep(c("I", "D", "M*", "N"), times = 2L),
    risk = as.numeric(pooled[1:8]),
    imputations_m = length(fits),
    participants_standardized_n = as.integer(standardized_n[1L]),
    participants_in_aligned_spine_n = length(alignment$ordered_ids),
    communities_in_aligned_spine_n = alignment$communities_n,
    stringsAsFactors = FALSE
  )
  contrast <- data.frame(
    estimand = "2020 first-detected impairment",
    risk_z0 = unname(pooled["risk_z0_I"]),
    risk_z1 = unname(pooled["risk_z1_I"]),
    risk_difference_z1_minus_z0 =
      unname(pooled["I_risk_difference"]),
    risk_ratio_z1_over_z0 = unname(pooled["I_risk_ratio"]),
    imputations_m = length(fits),
    stringsAsFactors = FALSE
  )
  output <- list(
    state_risks = state_risks,
    impairment_contrast = contrast,
    diagnostics = data.frame(
      imputations_m = length(fits),
      aligned_participants_n = length(alignment$ordered_ids),
      aligned_communities_n = alignment$communities_n,
      participants_per_community_min_n =
        alignment$participants_per_community_min_n,
      participants_per_community_max_n =
        alignment$participants_per_community_max_n,
      participants_standardized_n = as.integer(standardized_n[1L]),
      aligned_participants_without_likelihood_n =
        length(alignment$ordered_ids) - as.integer(standardized_n[1L]),
      state_risk_sum_z0 = sum(state_risks$risk[state_risks$exposure_z == 0]),
      state_risk_sum_z1 = sum(state_risks$risk[state_risks$exposure_z == 1]),
      point_combination = paste(
        "mean state risks across imputations; RD from pooled risks;",
        "RR as pooled Z1 I risk / pooled Z0 I risk"
      ),
      uncertainty = paste(
        "whole-community pairs bootstrap required;",
        "no nonlinear Rubin CI"
      ),
      community_labels_returned = FALSE,
      participant_rows_returned = FALSE,
      stringsAsFactors = FALSE
    )
  )
  class(output) <- c("charls_event_standardized_risk_mi", "list")
  output
}

.em_with_preserved_seed <- function(seed, fun) {
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed < 0 || seed > .Machine$integer.max || seed != floor(seed)) {
    stop("`seed` must be one nonnegative integer.", call. = FALSE)
  }
  if (!is.function(fun)) stop("Internal RNG callback is invalid.", call. = FALSE)
  seed_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (seed_exists) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (seed_exists) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(as.integer(seed))
  fun()
}

.em_resample_communities <- function(
    data, id, community, period, ordered_communities, draw) {
  id_value <- as.character(data[[id]])
  community_value <- as.character(data[[community]])
  period_value <- .em_numeric(data[[period]], period)
  if (anyNA(id_value) || any(!nzchar(id_value)) ||
      anyNA(community_value) || any(!nzchar(community_value)) ||
      anyNA(period_value) ||
      any(!.em_constant_within_id(community_value, id_value))) {
    stop("Community bootstrap received an invalid nested data spine.",
         call. = FALSE)
  }
  canonical_row <- order(
    community_value, id_value, period_value, method = "radix"
  )
  positions <- split(
    canonical_row, community_value[canonical_row], drop = TRUE
  )
  selected <- positions[ordered_communities[draw]]
  if (any(lengths(selected) == 0L)) {
    stop("Community bootstrap could not preserve complete PSU row clusters.",
         call. = FALSE)
  }
  copies <- lapply(seq_along(selected), function(copy_index) {
    block <- data[selected[[copy_index]], , drop = FALSE]
    original_id <- as.character(block[[id]])
    participant_order <- sort(unique(original_id), method = "radix")
    participant_position <- match(original_id, participant_order)
    if (anyNA(participant_position)) {
      stop("Community bootstrap participant re-keying failed.",
           call. = FALSE)
    }
    block[[community]] <- rep(
      sprintf("bootstrap_community_copy_%08d", copy_index), nrow(block)
    )
    block[[id]] <- sprintf(
      "bootstrap_participant_copy_%08d_%08d",
      copy_index, participant_position
    )
    block
  })
  output <- do.call(rbind, copies)
  rownames(output) <- NULL
  output_id <- as.character(output[[id]])
  output_community <- as.character(output[[community]])
  output_period <- .em_numeric(output[[period]], period)
  if (nrow(output) != sum(lengths(selected)) ||
      anyDuplicated(paste(output_id, output_period, sep = "\r")) ||
      any(!.em_constant_within_id(output_community, output_id)) ||
      length(unique(output_community)) != length(draw)) {
    stop("Community bootstrap copy re-keying failed its collision contract.",
         call. = FALSE)
  }
  output
}

.em_bootstrap_estimand_metadata <- function() {
  data.frame(
    estimand = c(
      "risk_z0_I", "risk_z0_D", "risk_z0_Mstar", "risk_z0_N",
      "risk_z1_I", "risk_z1_D", "risk_z1_Mstar", "risk_z1_N",
      "I_risk_difference", "I_risk_ratio"
    ),
    estimand_type = c(rep("state risk", 8L), "risk difference", "risk ratio"),
    exposure_z = c(rep(0, 4L), rep(1, 4L), NA, NA),
    state = c(
      "I", "D", "M*", "N", "I", "D", "M*", "N", "I", "I"
    ),
    stringsAsFactors = FALSE
  )
}

.em_bootstrap_summary <- function(
    point, replicates, conf_level, mc_conf_level,
    min_success_fraction, min_success_n) {
  success <- stats::complete.cases(replicates)
  successful <- replicates[success, , drop = FALSE]
  success_n <- nrow(successful)
  alpha <- (1 - conf_level) / 2
  mc_critical <- stats::qnorm(1 - (1 - mc_conf_level) / 2)
  reliable <- success_n >= min_success_n &&
    success_n / nrow(replicates) >= min_success_fraction
  quantile_value <- function(x, probability) {
    as.numeric(stats::quantile(
      x, probs = pmin(1, pmax(0, probability)),
      names = FALSE, type = 6, na.rm = TRUE
    ))
  }
  rows <- lapply(seq_along(point), function(j) {
    x <- if (success_n) successful[, j] else numeric()
    if (success_n >= 2L) {
      bootstrap_mean <- mean(x)
      bootstrap_se <- stats::sd(x)
      conf_low <- quantile_value(x, alpha)
      conf_high <- quantile_value(x, 1 - alpha)
      mcse_mean <- bootstrap_se / sqrt(success_n)
      mcse_se <- bootstrap_se / sqrt(2 * (success_n - 1))
      lower_probability_se <- sqrt(alpha * (1 - alpha) / success_n)
      upper_probability_se <- sqrt(alpha * (1 - alpha) / success_n)
      conf_low_mc_lower <- quantile_value(
        x, alpha - mc_critical * lower_probability_se
      )
      conf_low_mc_upper <- quantile_value(
        x, alpha + mc_critical * lower_probability_se
      )
      conf_high_mc_lower <- quantile_value(
        x, 1 - alpha - mc_critical * upper_probability_se
      )
      conf_high_mc_upper <- quantile_value(
        x, 1 - alpha + mc_critical * upper_probability_se
      )
    } else {
      bootstrap_mean <- if (success_n == 1L) x else NA_real_
      bootstrap_se <- conf_low <- conf_high <- mcse_mean <- mcse_se <-
        conf_low_mc_lower <- conf_low_mc_upper <-
        conf_high_mc_lower <- conf_high_mc_upper <- NA_real_
    }
    data.frame(
      estimand = names(point)[j],
      point_estimate = unname(point[j]),
      bootstrap_mean = bootstrap_mean,
      bootstrap_bias = bootstrap_mean - unname(point[j]),
      bootstrap_std_error = bootstrap_se,
      percentile_conf_low = conf_low,
      percentile_conf_high = conf_high,
      mcse_bootstrap_mean = mcse_mean,
      mcse_bootstrap_std_error = mcse_se,
      percentile_low_mc_lower = conf_low_mc_lower,
      percentile_low_mc_upper = conf_low_mc_upper,
      percentile_high_mc_lower = conf_high_mc_lower,
      percentile_high_mc_upper = conf_high_mc_upper,
      successful_replicates_n = success_n,
      confidence_interval_available = success_n >= 2L,
      confidence_level = conf_level,
      mc_confidence_level = mc_conf_level,
      inference_reliability_threshold_met = reliable,
      stringsAsFactors = FALSE
    )
  })
  summary <- do.call(rbind, rows)
  rownames(summary) <- NULL
  metadata <- .em_bootstrap_estimand_metadata()
  summary <- merge(metadata, summary, by = "estimand", sort = FALSE)
  summary <- summary[match(names(point), summary$estimand), , drop = FALSE]
  rownames(summary) <- NULL
  list(summary = summary, success = success, reliable = reliable)
}

.em_fit_bootstrap_dataset <- function(
    data, standardization, factor_level_contract, input_contract,
    conf_level, maxit, MaxNWts) {
  fit_event_multinomial(
    data = data,
    standardization = standardization,
    covariates = input_contract$covariates,
    id = input_contract$id,
    community = input_contract$community,
    marker = input_contract$marker,
    period = input_contract$period,
    state = input_contract$state,
    exposure = input_contract$exposure,
    landmark_cognition = input_contract$landmark_cognition,
    factor_level_contract = factor_level_contract,
    missing_covariates = input_contract$missing_covariates,
    conf_level = conf_level,
    maxit = maxit,
    MaxNWts = MaxNWts,
    .compute_cluster_robust = FALSE
  )
}

.em_bootstrap_module_binding <- function() {
  if (!suppressWarnings(requireNamespace("digest", quietly = TRUE))) {
    stop("Package `digest` is required for bootstrap audit hashes.",
         call. = FALSE)
  }
  binding <- .em_module_source_binding
  if (!is.list(binding) ||
      !identical(sort(names(binding)), c("path", "sha256")) ||
      !is.character(binding$path) || length(binding$path) != 1L ||
      !nzchar(binding$path) || !file.exists(binding$path) ||
      !is.character(binding$sha256) || length(binding$sha256) != 1L ||
      !grepl("^[0-9a-f]{64}$", binding$sha256)) {
    stop("The event-model module source cannot be SHA-256 bound.",
         call. = FALSE)
  }
  current <- digest::digest(binding$path, algo = "sha256", file = TRUE)
  if (!identical(current, binding$sha256)) {
    stop("The event-model module changed after it was sourced.",
         call. = FALSE)
  }
  binding
}

.em_bootstrap_runtime_binding <- function() {
  required_packages <- c("nnet", "digest", "parallel")
  thread_variables <- c(
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"
  )
  available <- vapply(required_packages, requireNamespace, logical(1L),
                      quietly = TRUE)
  if (any(!available)) {
    stop("The bootstrap runtime is missing a required package.",
         call. = FALSE)
  }
  contract <- list(
    schema = "charls_event_psock_runtime_v1",
    r_version = R.version.string,
    r_platform = R.version$platform,
    package_versions = stats::setNames(vapply(
      required_packages,
      function(package) as.character(utils::packageVersion(package)),
      character(1L)
    ), required_packages),
    psock_worker_thread_environment = stats::setNames(
      rep("1", length(thread_variables)), thread_variables
    )
  )
  list(
    contract = contract,
    sha256 = digest::digest(
      contract, algo = "sha256", serialize = TRUE, serializeVersion = 3L
    )
  )
}

.em_precompute_bootstrap_draws <- function(B, communities_n) {
  draws <- lapply(seq_len(as.integer(B)), function(b) {
    as.integer(sample.int(
      as.integer(communities_n), as.integer(communities_n), replace = TRUE
    ))
  })
  if (length(draws) != as.integer(B) || any(vapply(draws, function(draw) {
    length(draw) != as.integer(communities_n) || anyNA(draw) ||
      any(draw < 1L | draw > as.integer(communities_n))
  }, logical(1L)))) {
    stop("Master community-bootstrap draw precomputation failed.",
         call. = FALSE)
  }
  draws
}

.em_bootstrap_draw_fingerprint <- function(
    draws, communities_n, B, community_spine_sha256) {
  if (!suppressWarnings(requireNamespace("digest", quietly = TRUE))) {
    stop("Package `digest` is required for bootstrap draw hashing.",
         call. = FALSE)
  }
  if (!is.character(community_spine_sha256) ||
      length(community_spine_sha256) != 1L ||
      !grepl("^[0-9a-f]{64}$", community_spine_sha256)) {
    stop("The community-bootstrap spine SHA-256 is invalid.",
         call. = FALSE)
  }
  digest::digest(
    list(
      schema = "charls_event_community_position_draws_v1",
      resampling_unit = "community",
      communities_n = as.integer(communities_n),
      community_spine_sha256 = community_spine_sha256,
      replicates_B = as.integer(B),
      draws = lapply(draws, as.integer)
    ),
    algo = "sha256", serialize = TRUE, serializeVersion = 3L
  )
}

.em_bootstrap_worker_task <- function(task, context) {
  if (isTRUE(task$force_worker_error)) {
    stop("Injected PSOCK worker failure for a synthetic fail-close test.",
         call. = FALSE)
  }
  required_context <- c(
    "datasets", "ordered_communities", "community_spine_sha256",
    "input_contract", "standardization", "factor_level_contract",
    "conf_level", "maxit", "MaxNWts", "point_names"
  )
  if (!is.list(task) || !all(c("b", "draw") %in% names(task)) ||
      !is.list(context) || !all(required_context %in% names(context))) {
    stop("A bootstrap worker received an invalid task contract.",
         call. = FALSE)
  }
  if (!is.numeric(task$b) || length(task$b) != 1L ||
      !is.finite(task$b) || task$b != floor(task$b) ||
      !is.integer(task$draw)) {
    stop("A bootstrap worker received a malformed position task.",
         call. = FALSE)
  }
  b <- as.integer(task$b)
  draw <- task$draw
  communities_n <- length(context$ordered_communities)
  if (length(b) != 1L || is.na(b) || b < 1L ||
      length(draw) != communities_n || anyNA(draw) ||
      any(draw < 1L | draw > communities_n)) {
    stop("A bootstrap worker received an invalid precomputed draw.",
         call. = FALSE)
  }
  rng_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  rng_before <- if (rng_exists) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else {
    NULL
  }
  rng_kind_before <- RNGkind()
  stage <- "resample"
  fit_attempts <- 0L
  separation <- FALSE
  warning_fit <- FALSE
  estimate_template <- stats::setNames(
    rep(NA_real_, length(context$point_names)), context$point_names
  )
  result <- tryCatch({
    sampled <- lapply(
      context$datasets, .em_resample_communities,
      id = context$input_contract$id,
      community = context$input_contract$community,
      period = context$input_contract$period,
      ordered_communities = context$ordered_communities,
      draw = draw
    )
    stage <- "fit"
    sampled_fits <- vector("list", length(sampled))
    for (m in seq_along(sampled)) {
      fit_attempts <- fit_attempts + 1L
      sampled_fits[[m]] <- .em_fit_bootstrap_dataset(
        sampled[[m]],
        standardization = context$standardization,
        factor_level_contract = context$factor_level_contract,
        input_contract = context$input_contract,
        conf_level = context$conf_level,
        maxit = context$maxit,
        MaxNWts = context$MaxNWts
      )
    }
    separation <- any(vapply(sampled_fits, function(x) {
      isTRUE(x$fit_diagnostics$possible_separation)
    }, logical(1L)))
    warning_fit <- any(vapply(sampled_fits, function(x) {
      x$fit_diagnostics$warnings_n > 0
    }, logical(1L)))
    stage <- "standardize"
    sampled_risk <- standardize_event_2020_risks_mi(
      sampled_fits, sampled
    )
    estimate <- .em_extract_risk_estimands(sampled_risk)
    if (!identical(names(estimate), context$point_names)) {
      condition <- simpleError(
        "Bootstrap estimand schema changed; failing closed."
      )
      class(condition) <- c(
        "charls_event_bootstrap_contract_error", class(condition)
      )
      stop(condition)
    }
    if (any(!is.finite(estimate))) {
      stage <- "nonfinite"
      stop("Nonfinite bootstrap estimate.", call. = FALSE)
    }
    list(
      estimate = estimate,
      failure_stage = "none",
      separation = separation,
      warning_fit = warning_fit,
      fit_attempts = fit_attempts
    )
  }, error = function(error) {
    if (inherits(error, "charls_event_bootstrap_contract_error")) {
      stop(error)
    }
    invisible(error)
    list(
      estimate = estimate_template,
      failure_stage = stage,
      separation = separation,
      warning_fit = warning_fit,
      fit_attempts = fit_attempts
    )
  })
  rng_exists_after <- exists(
    ".Random.seed", envir = .GlobalEnv, inherits = FALSE
  )
  rng_unchanged <- identical(rng_exists, rng_exists_after) &&
    identical(rng_kind_before, RNGkind()) &&
    (!rng_exists || identical(
      rng_before, get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    ))
  if (!rng_unchanged) {
    stop("A bootstrap worker consumed or changed RNG state; failing closed.",
         call. = FALSE)
  }
  list(
    b = b,
    estimate = result$estimate,
    failure_stage = result$failure_stage,
    separation = result$separation,
    warning_fit = result$warning_fit,
    fit_attempts = as.integer(result$fit_attempts),
    worker_rng_used = FALSE
  )
}

.em_collect_bootstrap_results <- function(
    results, B, point_names, imputations_m) {
  required <- c(
    "b", "estimate", "failure_stage", "separation", "warning_fit",
    "fit_attempts", "worker_rng_used"
  )
  if (!is.numeric(B) || length(B) != 1L || !is.finite(B) ||
      B < 1L || B != floor(B) ||
      !is.numeric(imputations_m) || length(imputations_m) != 1L ||
      !is.finite(imputations_m) || imputations_m < 1L ||
      imputations_m != floor(imputations_m) ||
      !is.character(point_names) || !length(point_names) ||
      anyNA(point_names) || any(!nzchar(point_names)) ||
      anyDuplicated(point_names) ||
      !is.list(results) || length(results) != B ||
      any(!vapply(results, is.list, logical(1L)))) {
    stop("Bootstrap execution returned an incomplete result set.",
         call. = FALSE)
  }
  B <- as.integer(B)
  imputations_m <- as.integer(imputations_m)
  valid <- vapply(results, function(result) {
    identical(sort(names(result)), sort(required)) &&
      is.numeric(result$b) && length(result$b) == 1L &&
      is.finite(result$b) && result$b == floor(result$b) &&
      is.numeric(result$estimate) &&
      identical(names(result$estimate), point_names) &&
      length(result$estimate) == length(point_names) &&
      is.character(result$failure_stage) &&
      length(result$failure_stage) == 1L &&
      result$failure_stage %in% c(
        "none", "resample", "fit", "standardize", "nonfinite"
      ) &&
      is.logical(result$separation) && length(result$separation) == 1L &&
      !is.na(result$separation) &&
      is.logical(result$warning_fit) && length(result$warning_fit) == 1L &&
      !is.na(result$warning_fit) &&
      is.numeric(result$fit_attempts) && length(result$fit_attempts) == 1L &&
      is.finite(result$fit_attempts) && result$fit_attempts >= 0 &&
      result$fit_attempts == floor(result$fit_attempts) &&
      identical(result$worker_rng_used, FALSE) &&
      if (identical(result$failure_stage, "none")) {
        all(is.finite(result$estimate)) &&
          result$fit_attempts == imputations_m
      } else if (identical(result$failure_stage, "resample")) {
        all(is.na(result$estimate)) && result$fit_attempts == 0L
      } else if (identical(result$failure_stage, "fit")) {
        all(is.na(result$estimate)) && result$fit_attempts >= 1L &&
          result$fit_attempts <= imputations_m
      } else {
        all(is.na(result$estimate)) &&
          result$fit_attempts == imputations_m
      }
  }, logical(1L))
  if (any(!valid)) {
    stop("A bootstrap task result violates its aggregate-only contract.",
         call. = FALSE)
  }
  b <- vapply(results, function(result) as.integer(result$b), integer(1L))
  if (!setequal(b, seq_len(B)) || anyDuplicated(b)) {
    stop("Bootstrap task indices are missing or duplicated.", call. = FALSE)
  }
  input_order_was_canonical <- identical(b, seq_len(B))
  order_index <- order(b, method = "radix")
  ordered <- results[order_index]
  estimates <- do.call(rbind, lapply(ordered, `[[`, "estimate"))
  colnames(estimates) <- point_names
  storage.mode(estimates) <- "double"
  list(
    estimates = estimates,
    failure_stage = vapply(
      ordered, `[[`, character(1L), "failure_stage"
    ),
    separation = vapply(ordered, `[[`, logical(1L), "separation"),
    warning_fit = vapply(ordered, `[[`, logical(1L), "warning_fit"),
    fit_attempts = sum(vapply(
      ordered, function(result) as.integer(result$fit_attempts), integer(1L)
    )),
    result_input_order_was_canonical = input_order_was_canonical,
    result_order_restored_by_b = TRUE,
    worker_rng_used = FALSE
  )
}

.em_run_bootstrap_psock <- function(
    tasks, context, workers, module_binding, runtime_binding) {
  if (identical(
    Sys.getenv("CHARLS_EVENT_BOOTSTRAP_WORKER", unset = "0"), "1"
  )) {
    stop("Nested PSOCK event bootstrap is prohibited.", call. = FALSE)
  }
  thread_environment <- runtime_binding$contract$
    psock_worker_thread_environment
  if (!is.character(thread_environment) ||
      !identical(names(thread_environment), c(
        "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"
      )) || any(thread_environment != "1")) {
    stop("The PSOCK worker thread contract is invalid.", call. = FALSE)
  }
  cluster <- tryCatch(
    local({
      variable_names <- names(thread_environment)
      old_values <- Sys.getenv(variable_names, unset = NA_character_)
      on.exit({
        present <- !is.na(old_values)
        if (any(present)) {
          do.call(Sys.setenv, as.list(old_values[present]))
        }
        if (any(!present)) Sys.unsetenv(variable_names[!present])
      }, add = TRUE)
      do.call(Sys.setenv, as.list(thread_environment))
      parallel::makePSOCKcluster(as.integer(workers))
    }),
    error = function(error) {
      invisible(error)
      stop("PSOCK bootstrap cluster creation failed closed.", call. = FALSE)
    }
  )
  on.exit(try(parallel::stopCluster(cluster), silent = TRUE), add = TRUE)
  initialized <- tryCatch(
    parallel::clusterCall(
      cluster,
       function(module_path, expected_sha256, expected_runtime) {
        options(
          warn = 2,
          charls.event_models.source_path = module_path
        )
        required_packages <- c("nnet", "digest", "parallel")
        if (any(!vapply(
          required_packages, requireNamespace, logical(1L), quietly = TRUE
        ))) {
          stop("required package unavailable")
        }
        thread_environment <- Sys.getenv(
          names(expected_runtime$contract$psock_worker_thread_environment),
          unset = NA_character_
        )
        if (!identical(
          thread_environment,
          expected_runtime$contract$psock_worker_thread_environment
        )) {
          stop("worker thread environment mismatch")
        }
        runtime <- list(
          schema = "charls_event_psock_runtime_v1",
          r_version = R.version.string,
          r_platform = R.version$platform,
          package_versions = stats::setNames(vapply(
            required_packages,
            function(package) {
              as.character(utils::packageVersion(package))
            },
            character(1L)
          ), required_packages),
          psock_worker_thread_environment = thread_environment
        )
        if (!identical(runtime, expected_runtime$contract)) {
          stop("runtime contract mismatch")
        }
        runtime_sha256 <- digest::digest(
          runtime, algo = "sha256", serialize = TRUE,
          serializeVersion = 3L
        )
        if (!identical(runtime_sha256, expected_runtime$sha256)) {
          stop("runtime SHA mismatch")
        }
        before <- digest::digest(
          module_path, algo = "sha256", file = TRUE
        )
        if (!identical(before, expected_sha256)) stop("module SHA mismatch")
        sys.source(module_path, envir = .GlobalEnv)
        binding <- get(
          ".em_module_source_binding", envir = .GlobalEnv,
          inherits = FALSE
        )
        if (!identical(binding$sha256, expected_sha256)) {
          stop("loaded module SHA mismatch")
        }
        Sys.setenv(CHARLS_EVENT_BOOTSTRAP_WORKER = "1")
        list(
          module_sha256 = binding$sha256,
          runtime_sha256 = runtime_sha256,
          initialized = TRUE
        )
      },
      module_path = module_binding$path,
      expected_sha256 = module_binding$sha256,
      expected_runtime = runtime_binding
    ),
    error = function(error) {
      invisible(error)
      stop("PSOCK worker initialization failed closed.", call. = FALSE)
    }
  )
  initialized_ok <- length(initialized) == as.integer(workers) &&
    all(vapply(initialized, function(value) {
      is.list(value) && identical(value$initialized, TRUE) &&
        identical(value$module_sha256, module_binding$sha256) &&
        identical(value$runtime_sha256, runtime_binding$sha256)
    }, logical(1L)))
  if (!initialized_ok) {
    stop("PSOCK workers did not prove one common module SHA-256.",
         call. = FALSE)
  }
  export_environment <- new.env(parent = emptyenv())
  assign(
    ".em_bootstrap_worker_context", context,
    envir = export_environment
  )
  tryCatch(
    parallel::clusterExport(
      cluster, ".em_bootstrap_worker_context", envir = export_environment
    ),
    error = function(error) {
      invisible(error)
      stop("PSOCK bootstrap context export failed closed.", call. = FALSE)
    }
  )
  results <- tryCatch(
    parallel::parLapplyLB(cluster, tasks, function(task) {
      context <- get(
        ".em_bootstrap_worker_context", envir = .GlobalEnv,
        inherits = FALSE
      )
      .em_bootstrap_worker_task(task, context)
    }),
    error = function(error) {
      invisible(error)
      stop(
        "PSOCK bootstrap worker failure; no aggregate result was produced.",
        call. = FALSE
      )
    }
  )
  list(
    results = results,
    workers_initialized_n = as.integer(length(initialized)),
    worker_module_sha256_verified = TRUE,
    worker_runtime_sha256_verified = TRUE
  )
}

#' Whole-community pairs-bootstrap MI-standardized 2020 event-state risks.
bootstrap_event_2020_risks <- function(
    datasets,
    standardization,
    factor_level_contract = NULL,
    fits = NULL,
    B = 500L,
    seed = 20260818L,
    conf_level = 0.95,
    mc_conf_level = 0.95,
    min_success_fraction = 0.90,
    min_success_n = 40L,
    covariates = .em_locked_covariates,
    id = "ID",
    community = "communityID",
    marker = "marker",
    period = "period_index",
    state = "wave_state",
    exposure = "marker_value_for_primary_model",
    landmark_cognition = "landmark_protocol_harmonized_cognition",
    missing_covariates = c("fail", "complete_case"),
    maxit = 1000L,
    MaxNWts = 10000L,
    workers = 1L,
    backend = c("serial", "psock")) {
  entry_seed_exists <- exists(
    ".Random.seed", envir = .GlobalEnv, inherits = FALSE
  )
  entry_seed <- if (entry_seed_exists) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else {
    NULL
  }
  entry_rng_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(entry_rng_kind))
    if (entry_seed_exists) {
      assign(".Random.seed", entry_seed, envir = .GlobalEnv)
    } else if (exists(
      ".Random.seed", envir = .GlobalEnv, inherits = FALSE
    )) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  datasets <- .em_normalize_datasets(datasets)
  missing_covariates <- match.arg(missing_covariates)
  backend <- match.arg(backend)
  integer_scalar <- function(x, minimum) {
    is.numeric(x) && length(x) == 1L && is.finite(x) &&
      x >= minimum && x <= .Machine$integer.max && x == floor(x)
  }
  probability_scalar <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0 && x < 1
  }
  if (!integer_scalar(B, 2L)) {
    stop("`B` must be an integer >=2; the locked production target is 500.",
         call. = FALSE)
  }
  if (!integer_scalar(seed, 0L)) {
    stop("`seed` must be one nonnegative integer.", call. = FALSE)
  }
  if (!integer_scalar(maxit, 1L) || !integer_scalar(MaxNWts, 1L)) {
    stop("`maxit` and `MaxNWts` must be positive integers.", call. = FALSE)
  }
  if (!integer_scalar(workers, 1L) || workers > B) {
    stop("`workers` must be an integer from 1 through B.", call. = FALSE)
  }
  workers <- as.integer(workers)
  if (backend == "serial" && workers != 1L) {
    stop("The serial bootstrap backend requires `workers=1`.",
         call. = FALSE)
  }
  if (backend == "psock" && identical(
    Sys.getenv("CHARLS_EVENT_BOOTSTRAP_WORKER", unset = "0"), "1"
  )) {
    stop("Nested PSOCK event bootstrap is prohibited.", call. = FALSE)
  }
  if (!integer_scalar(min_success_n, 2L) ||
      !probability_scalar(conf_level) ||
      !probability_scalar(mc_conf_level) ||
      !is.numeric(min_success_fraction) ||
      length(min_success_fraction) != 1L ||
      !is.finite(min_success_fraction) || min_success_fraction <= 0 ||
      min_success_fraction > 1) {
    stop("Bootstrap confidence and success thresholds are invalid.",
         call. = FALSE)
  }
  input_contract <- list(
    id = .em_column(id, "id"),
    community = .em_column(community, "community"),
    marker = .em_column(marker, "marker"),
    period = .em_column(period, "period"),
    state = .em_column(state, "state"),
    exposure = .em_column(exposure, "exposure"),
    landmark_cognition = .em_column(
      landmark_cognition, "landmark_cognition"
    ),
    covariates = covariates,
    missing_covariates = missing_covariates
  )
  if (!identical(covariates, .em_locked_covariates)) {
    stop("Bootstrap requires the locked 13-column adjustment set.",
         call. = FALSE)
  }
  fits_were_supplied <- !is.null(fits)
  if (is.null(factor_level_contract) && fits_were_supplied) {
    .em_validate_fit_collection(fits)
    factor_level_contract <- fits[[1L]]$factor_level_contract
  }
  if (length(datasets) > 1L && is.null(factor_level_contract)) {
    stop("MI bootstrap requires one externally frozen factor-level contract.",
         call. = FALSE)
  }
  if (length(datasets) > 1L && missing_covariates != "fail") {
    stop("MI bootstrap requires covariates completed upstream in every set.",
         call. = FALSE)
  }
  if (is.null(factor_level_contract)) {
    factor_level_contract <- derive_event_factor_level_contract(
      datasets[[1L]], covariates
    )
  }
  marker_value <- unique(as.character(datasets[[1L]][[input_contract$marker]]))
  if (length(marker_value) != 1L || is.na(marker_value)) {
    stop("Bootstrap input must contain exactly one marker.", call. = FALSE)
  }
  standardization <- .em_validate_standardization(
    standardization, input_contract$exposure, marker_value
  )
  alignment <- .em_validate_mi_alignment(datasets, input_contract)
  point_fits_supplied <- fits_were_supplied
  if (is.null(fits)) {
    fits <- lapply(datasets, .em_fit_bootstrap_dataset,
      standardization = standardization,
      factor_level_contract = factor_level_contract,
      input_contract = input_contract,
      conf_level = conf_level,
      maxit = maxit,
      MaxNWts = MaxNWts
    )
  } else {
    .em_validate_fit_collection(fits)
    if (length(fits) != length(datasets) ||
        !identical(fits[[1L]]$input_contract, input_contract) ||
        !identical(fits[[1L]]$factor_level_contract,
                   factor_level_contract) ||
        !identical(fits[[1L]]$standardization_contract,
                   standardization)) {
      stop("Supplied fits do not match the bootstrap input contracts.",
           call. = FALSE)
    }
  }
  community_spine_sha256 <- fits[[1L]]$community_spine_fingerprint$digest
  if (!is.character(community_spine_sha256) ||
      length(community_spine_sha256) != 1L ||
      !grepl("^[0-9a-f]{64}$", community_spine_sha256) ||
      fits[[1L]]$community_spine_fingerprint$communities_n !=
        alignment$communities_n ||
      fits[[1L]]$community_spine_fingerprint$
        participants_per_community_min_n !=
          alignment$participants_per_community_min_n ||
      fits[[1L]]$community_spine_fingerprint$
        participants_per_community_max_n !=
          alignment$participants_per_community_max_n) {
    stop("Bootstrap data do not match the fitted community spine.",
         call. = FALSE)
  }
  point_risk <- standardize_event_2020_risks_mi(fits, datasets)
  point <- .em_extract_risk_estimands(point_risk)
  module_binding <- .em_bootstrap_module_binding()
  runtime_binding <- .em_bootstrap_runtime_binding()
  bootstrap_run <- .em_with_preserved_seed(seed, function() {
    draws <- .em_precompute_bootstrap_draws(B, alignment$communities_n)
    draw_sha256 <- .em_bootstrap_draw_fingerprint(
      draws, alignment$communities_n, B, community_spine_sha256
    )
    tasks <- lapply(seq_len(as.integer(B)), function(b) {
      list(b = as.integer(b), draw = draws[[b]])
    })
    context <- list(
      datasets = datasets,
      ordered_communities = alignment$ordered_communities,
      community_spine_sha256 = community_spine_sha256,
      input_contract = input_contract,
      standardization = standardization,
      factor_level_contract = factor_level_contract,
      conf_level = conf_level,
      maxit = as.integer(maxit),
      MaxNWts = as.integer(MaxNWts),
      point_names = names(point)
    )
    execution <- if (backend == "serial") {
      list(
        results = lapply(
          tasks, .em_bootstrap_worker_task, context = context
        ),
        workers_initialized_n = 0L,
        worker_module_sha256_verified = TRUE,
        worker_runtime_sha256_verified = TRUE
      )
    } else {
      .em_run_bootstrap_psock(
        tasks = tasks,
        context = context,
        workers = workers,
        module_binding = module_binding,
        runtime_binding = runtime_binding
      )
    }
    collected <- .em_collect_bootstrap_results(
      execution$results, B, names(point), length(datasets)
    )
    if (collected$fit_attempts > as.integer(B) * length(datasets)) {
      stop("Bootstrap fit-attempt accounting exceeded its plan.",
           call. = FALSE)
    }
    c(collected, list(
      draw_sha256 = draw_sha256,
      workers_initialized_n = execution$workers_initialized_n,
      worker_module_sha256_verified =
        execution$worker_module_sha256_verified,
      worker_runtime_sha256_verified =
        execution$worker_runtime_sha256_verified
    ))
  })
  replicate_estimates <- bootstrap_run$estimates
  failure_stage <- bootstrap_run$failure_stage
  separation <- bootstrap_run$separation
  warning_fit <- bootstrap_run$warning_fit
  fit_attempts <- bootstrap_run$fit_attempts
  unclassified_failure <- !stats::complete.cases(replicate_estimates) &
    failure_stage == "none"
  failure_stage[unclassified_failure] <- "unknown"
  summarized <- .em_bootstrap_summary(
    point, replicate_estimates, conf_level, mc_conf_level,
    min_success_fraction, as.integer(min_success_n)
  )
  success <- summarized$success
  failure_levels <- c(
    "resample", "fit", "standardize", "nonfinite", "unknown"
  )
  failure_counts <- data.frame(
    failure_stage = failure_levels,
    failed_replicates_n = vapply(failure_levels, function(x) {
      sum(failure_stage == x)
    }, integer(1L)),
    stringsAsFactors = FALSE
  )
  rownames(failure_counts) <- NULL
  fits_planned <- as.integer(B) * length(datasets)
  fit_attempts_closed <- fit_attempts <= fits_planned &&
    fit_attempts >= sum(success) * length(datasets) &&
    (!all(success) || fit_attempts == fits_planned)
  diagnostics <- data.frame(
    requested_replicates_B = as.integer(B),
    successful_replicates_n = sum(success),
    failed_replicates_n = sum(!success),
    success_rate = mean(success),
    confidence_intervals_available = sum(success) >= 2L,
    min_success_fraction = min_success_fraction,
    min_success_n = as.integer(min_success_n),
    inference_reliability_threshold_met = summarized$reliable,
    locked_production_target_500_met = as.integer(B) >= 500L,
    imputations_m = length(datasets),
    locked_primary_imputations_30_met = length(datasets) == 30L,
    point_multinomial_fits_performed_n = if (point_fits_supplied) {
      0L
    } else {
      length(datasets)
    },
    bootstrap_multinomial_fits_planned_n = fits_planned,
    bootstrap_multinomial_fit_attempts_n = fit_attempts,
    bootstrap_multinomial_fit_attempts_closed = fit_attempts_closed,
    successful_replicates_with_separation_flag_n = sum(separation & success),
    successful_replicates_with_fit_warning_n = sum(warning_fit & success),
    resampling_unit = "community",
    whole_community_resampling = TRUE,
    communities_in_sampling_spine_n = alignment$communities_n,
    participants_per_community_min_n =
      alignment$participants_per_community_min_n,
    participants_per_community_max_n =
      alignment$participants_per_community_max_n,
    communities_sampled_per_replicate_n = alignment$communities_n,
    all_participants_and_period_rows_within_sampled_community_retained = TRUE,
    paired_draw_reused_across_imputations = length(datasets) > 1L,
    frozen_exposure_standardization_reused = TRUE,
    frozen_factor_levels_reused = TRUE,
    unresolved_U_rows_enter_likelihood = FALSE,
    returning_U_history_retained = TRUE,
    midpoint_or_exact_event_time_used = FALSE,
    participant_ids_returned = FALSE,
    participant_rows_returned = FALSE,
    community_labels_returned = FALSE,
    replicate_estimates_returned = FALSE,
    community_draw_positions_returned = FALSE,
    task_level_results_returned = FALSE,
    bootstrap_backend = backend,
    bootstrap_workers_requested_n = workers,
    bootstrap_workers_used_n = if (backend == "serial") 1L else workers,
    backend_implementation = if (backend == "serial") {
      "base::lapply"
    } else {
      "parallel::makePSOCKcluster + parallel::parLapplyLB"
    },
    default_backend_is_serial = TRUE,
    nested_parallel_used = FALSE,
    master_precomputed_all_community_position_draws = TRUE,
    precomputed_draws_n = as.integer(B),
    result_b_index_carried_internally = TRUE,
    result_order_restored_by_b = bootstrap_run$result_order_restored_by_b,
    result_input_order_was_canonical =
      bootstrap_run$result_input_order_was_canonical,
    worker_rng_used = bootstrap_run$worker_rng_used,
    psock_workers_initialized_n = bootstrap_run$workers_initialized_n,
    execution_module_sha256_verified =
      bootstrap_run$worker_module_sha256_verified,
    execution_runtime_sha256_verified =
      bootstrap_run$worker_runtime_sha256_verified,
    runtime_contract_schema = "charls_event_psock_runtime_v1",
    runtime_contract_sha256 = runtime_binding$sha256,
    psock_worker_numeric_thread_environment_forced_one =
      backend == "psock",
    draw_fingerprint_schema =
      "charls_event_community_position_draws_v1",
    draw_fingerprint_algorithm = "SHA-256",
    draw_sha256 = bootstrap_run$draw_sha256,
    community_spine_sha256 = community_spine_sha256,
    bootstrap_module_sha256 = module_binding$sha256,
    bootstrap_module_sha256_scope =
      "analysis/R/event_models.R source bytes loaded by master/workers",
    module_source_path_returned = FALSE,
    seed = as.integer(seed),
    rng = "Mersenne-Twister/Inversion/Rejection",
    caller_rng_state_preserved_on_success_and_error = TRUE,
    confidence_level = conf_level,
    mc_confidence_level = mc_conf_level,
    interval_method = "successful-replicate percentile, quantile type 6",
    endpoint_mc_method =
      "normal binomial approximation on quantile-probability scale",
    stringsAsFactors = FALSE
  )
  output <- list(
    point_state_risks = point_risk$state_risks,
    point_impairment_contrast = point_risk$impairment_contrast,
    point_standardization_diagnostics = point_risk$diagnostics,
    bootstrap_summary = summarized$summary,
    bootstrap_diagnostics = diagnostics,
    failure_counts = failure_counts,
    combination_rule = data.frame(
      order = paste(
        "master precomputes community positions once per replicate;",
        "retain every participant and period row in each selected community;",
        "re-key duplicate community and participant copies;",
        "reuse each draw across M; restore task results by b;",
        "refit each imputation; recursively standardize; average state risks",
        "across M; derive RD/RR; percentile across successful replicates"
      ),
      imputation_regeneration_inside_bootstrap = FALSE,
      note = paste(
        "MI-then-bootstrap conditional on supplied imputations;",
        "a bootstrap-then-impute analysis requires rerunning imputation"
      ),
      stringsAsFactors = FALSE
    )
  )
  class(output) <- c("charls_event_risk_bootstrap", "list")
  output
}

.em_sample_state <- function(logits, u) {
  weights <- c(1, exp(logits))
  probability <- weights / sum(weights)
  c("N", "I", "D", "Mstar", "U")[
    which(u <= cumsum(probability))[1L]
  ]
}

# Synthetic integration tests. No real data are used and no file is read or
# written. The generating I-vs-N exposure coefficient is 0.55 log-odds/SD.
run_event_models_self_tests <- function() {
  old_warn <- getOption("warn")
  options(warn = 2)
  on.exit(options(warn = old_warn), add = TRUE)
  if (!suppressWarnings(requireNamespace("nnet", quietly = TRUE))) {
    stop("Package `nnet` is required for event-model self-tests.",
         call. = FALSE)
  }
  if (!suppressWarnings(requireNamespace("digest", quietly = TRUE))) {
    stop("Package `digest` is required for event-model self-tests.",
         call. = FALSE)
  }
  if (!suppressWarnings(requireNamespace("sandwich", quietly = TRUE))) {
    stop("Package `sandwich` is required for event-model self-tests.",
         call. = FALSE)
  }
  set.seed(20260817)
  n <- 900L
  ids <- sprintf("%012d", seq_len(n))
  community_sizes <- rep(c(8L, 10L, 12L), 30L)
  community_labels <- sprintf("synthetic_community_%03d", seq_along(
    community_sizes
  ))
  communities <- factor(
    rep(community_labels, community_sizes), levels = community_labels
  )
  raw_exposure <- stats::rnorm(n, 50, 8)
  center <- mean(raw_exposure)
  scale <- stats::sd(raw_exposure)
  z <- (raw_exposure - center) / scale
  age <- stats::rnorm(n, 64, 6)
  sex <- factor(sample(c("male", "female"), n, TRUE),
                levels = c("male", "female"))
  education <- factor(
    sample(c("no_formal", "primary", "middle_or_above"), n, TRUE),
    levels = c("no_formal", "primary", "middle_or_above")
  )
  binary <- function() factor(sample(c("no", "yes"), n, TRUE),
                              levels = c("no", "yes"))
  person <- data.frame(
    ID = ids,
    communityID = communities,
    marker_value_for_primary_model = raw_exposure,
    landmark_protocol_harmonized_cognition =
      pmin(20, pmax(4, 14 + stats::rnorm(n, 0, 2))),
    age_2011 = age,
    sex = sex,
    education_group = education,
    urban_residence = binary(),
    partnered = binary(),
    smoking = factor(sample(c("never", "former", "current"), n, TRUE),
                     levels = c("never", "former", "current")),
    alcohol = binary(),
    cesd10 = pmin(30, pmax(0, stats::rnorm(n, 8, 4))),
    adl_any_limitation = binary(),
    hypertension = binary(),
    diabetes = binary(),
    heart_problems = binary(),
    stroke = binary(),
    stringsAsFactors = FALSE
  )
  rows <- list()
  row_n <- 0L
  first_code <- character(n)
  for (i in seq_len(n)) {
    logits1 <- c(
      I = -2.2 + 0.55 * z[i],
      D = -3.2 + 0.10 * z[i],
      Mstar = -1.35 - 0.10 * z[i],
      U = -3.0
    )
    first <- .em_sample_state(logits1, stats::runif(1L))
    first_code[i] <- first
    row_n <- row_n + 1L
    rows[[row_n]] <- data.frame(
      ID = ids[i], period_index = 1L, code = first,
      stringsAsFactors = FALSE
    )
    if (!first %in% c("I", "D")) {
      history_shift <- if (first == "N") 0 else 0.35
      logits2 <- c(
        I = -1.8 + history_shift + 0.55 * z[i],
        D = -3.0 + 0.10 * z[i],
        Mstar = -1.2 + history_shift - 0.10 * z[i],
        U = -3.1
      )
      second <- .em_sample_state(logits2, stats::runif(1L))
      row_n <- row_n + 1L
      rows[[row_n]] <- data.frame(
        ID = ids[i], period_index = 2L, code = second,
        stringsAsFactors = FALSE
      )
    }
  }
  event <- do.call(rbind, rows)
  person_index <- match(event$ID, person$ID)
  event <- cbind(
    event[, c("ID", "period_index"), drop = FALSE],
    person[person_index, setdiff(names(person), "ID"), drop = FALSE]
  )
  code <- do.call(rbind, rows)$code
  event$wave_state <- c(
    N = "observed_nonimpaired",
    I = "incident_impairment",
    D = "competing_death",
    Mstar = "alive_cognition_unobserved",
    U = "unknown_or_lost"
  )[code]
  # Deterministically preserve the separate C state in a subset of M* rows.
  mstar <- which(code == "Mstar")
  event$wave_state[mstar[seq(1L, length(mstar), by = 4L)]] <-
    "alive_score_observed_outcome_unclassifiable"
  event$cohort <- "Cohort B-event"
  event$marker <- "CHG-WC"
  event$scheduled_start_wave <- ifelse(event$period_index == 1L, 2015L, 2018L)
  event$scheduled_end_wave <- ifelse(event$period_index == 1L, 2018L, 2020L)
  event$impairment_event <- code == "I"
  event$competing_death <- code == "D"
  event$terminal_event <- event$impairment_event | event$competing_death
  event$baseline_research_defined_cognitive_impairment <- FALSE
  event$exposure_values_available <- TRUE
  event$midpoint_event_time_assigned <- FALSE
  event$exact_event_time_assigned <- FALSE

  standardization <- new_event_exposure_standardization(
    "marker_value_for_primary_model", "CHG-WC", center, scale,
    reference_n = n
  )
  contract <- derive_event_factor_level_contract(event)
  fit <- fit_event_multinomial(
    event, standardization = standardization,
    factor_level_contract = contract
  )
  upstream_standardization <- standardization
  class(upstream_standardization) <- c(
    "charls_exposure_standardization", "list"
  )
  upstream_fit <- fit_event_multinomial(
    event, standardization = upstream_standardization,
    factor_level_contract = contract
  )
  reordered_event <- event[sample.int(nrow(event)), , drop = FALSE]
  reordered_event$sex <- factor(
    as.character(reordered_event$sex), levels = rev(levels(event$sex))
  )
  reordered_fit <- fit_event_multinomial(
    reordered_event, standardization = upstream_standardization,
    factor_level_contract = contract
  )
  shifted_event <- event
  shifted_event$age_2011 <- shifted_event$age_2011 + 2
  shifted_fit <- fit_event_multinomial(
    shifted_event, standardization = upstream_standardization,
    factor_level_contract = contract
  )
  core_member <- event$ID[
    event$wave_state != "unknown_or_lost"
  ][1L]
  core_mismatch_event <- event
  core_mismatch_event$ID[core_mismatch_event$ID == core_member] <-
    "synthetic_changed_analytic_member"
  core_mismatch_fit <- fit_event_multinomial(
    core_mismatch_event, standardization = upstream_standardization,
    factor_level_contract = contract
  )
  analytic_mapping <- unique(event[
    event$wave_state != "unknown_or_lost",
    c("ID", "communityID"), drop = FALSE
  ])
  analytic_mapping$communityID <- as.character(analytic_mapping$communityID)
  drift_pair <- analytic_mapping[
    !duplicated(analytic_mapping$communityID), , drop = FALSE
  ][1:2, , drop = FALSE]
  community_drift_event <- event
  community_drift_event$communityID <- as.character(
    community_drift_event$communityID
  )
  community_drift_event$communityID[
    community_drift_event$ID == drift_pair$ID[1L]
  ] <- drift_pair$communityID[2L]
  community_drift_event$communityID[
    community_drift_event$ID == drift_pair$ID[2L]
  ] <- drift_pair$communityID[1L]
  community_drift_event$communityID <- factor(
    community_drift_event$communityID, levels = levels(event$communityID)
  )
  community_drift_fit <- fit_event_multinomial(
    community_drift_event, standardization = upstream_standardization,
    factor_level_contract = contract
  )
  correctly_paired_shifted_mi <- standardize_event_2020_risks_mi(
    list(fit, shifted_fit), list(event, shifted_event)
  )
  prepared <- .em_prepare_data(
    data = event,
    id = "ID",
    community = "communityID",
    marker = "marker",
    period = "period_index",
    state = "wave_state",
    exposure = "marker_value_for_primary_model",
    landmark_cognition = "landmark_protocol_harmonized_cognition",
    covariates = .em_locked_covariates,
    standardization = standardization,
    factor_level_contract = contract,
    missing_covariates = "fail"
  )
  first_input <- event[event$period_index == 1L, c("ID", "wave_state")]
  first_input$prior_code <- .em_state_code(first_input$wave_state)
  prior_for_fitted <- first_input$prior_code[
    match(as.character(prepared$data$.em_id), first_input$ID)
  ]
  effect <- fit$primary_I_vs_N_exposure$estimate
  standardized_risk <- standardize_event_2020_risks(fit, event)
  standardized_reordered <- standardize_event_2020_risks(
    reordered_fit, reordered_event
  )
  standardized_risk_mi <- standardize_event_2020_risks_mi(
    list(fit, reordered_fit), list(event, reordered_event)
  )
  combined_risk_estimands <- .em_combine_mi_risks(list(
    standardized_risk, standardized_reordered
  ))
  set.seed(7001L)
  seed_before_bootstrap <- get(
    ".Random.seed", envir = .GlobalEnv, inherits = FALSE
  )
  bootstrap_risk <- bootstrap_event_2020_risks(
    datasets = list(event, reordered_event),
    standardization = upstream_standardization,
    factor_level_contract = contract,
    fits = list(fit, reordered_fit),
    B = 2L,
    seed = 3L,
    min_success_fraction = 0.5,
    min_success_n = 2L
  )
  seed_after_supplied_bootstrap <- get(
    ".Random.seed", envir = .GlobalEnv, inherits = FALSE
  )
  bootstrap_single <- bootstrap_event_2020_risks(
    datasets = event,
    standardization = upstream_standardization,
    factor_level_contract = contract,
    B = 2L,
    seed = 4L,
    min_success_fraction = 0.5,
    min_success_n = 2L
  )
  seed_after_bootstrap <- get(
    ".Random.seed", envir = .GlobalEnv, inherits = FALSE
  )
  bootstrap_common_fields <- function(x) {
    provenance <- c(
      "bootstrap_backend", "bootstrap_workers_requested_n",
      "bootstrap_workers_used_n", "backend_implementation",
      "psock_workers_initialized_n",
      "psock_worker_numeric_thread_environment_forced_one"
    )
    list(
      point_state_risks = x$point_state_risks,
      point_impairment_contrast = x$point_impairment_contrast,
      point_standardization_diagnostics =
        x$point_standardization_diagnostics,
      bootstrap_summary = x$bootstrap_summary,
      bootstrap_diagnostics = x$bootstrap_diagnostics[
        , setdiff(names(x$bootstrap_diagnostics), provenance), drop = FALSE
      ],
      failure_counts = x$failure_counts,
      combination_rule = x$combination_rule
    )
  }
  psock_runs <- local({
    thread_variables <- names(
      .em_bootstrap_runtime_binding()$contract$
        psock_worker_thread_environment
    )
    thread_environment_before <- Sys.getenv(
      thread_variables, unset = NA_character_
    )
    old_kind <- RNGkind()
    old_seed_exists <- exists(
      ".Random.seed", envir = .GlobalEnv, inherits = FALSE
    )
    old_seed <- if (old_seed_exists) {
      get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    } else {
      NULL
    }
    on.exit({
      do.call(RNGkind, as.list(old_kind))
      if (old_seed_exists) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(
        ".Random.seed", envir = .GlobalEnv, inherits = FALSE
      )) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
    one <- bootstrap_event_2020_risks(
      datasets = list(event, reordered_event),
      standardization = upstream_standardization,
      factor_level_contract = contract,
      fits = list(fit, reordered_fit),
      B = 2L, seed = 3L,
      min_success_fraction = 0.5, min_success_n = 2L,
      backend = "psock", workers = 1L
    )
    absent_preserved <- !exists(
      ".Random.seed", envir = .GlobalEnv, inherits = FALSE
    ) && identical(RNGkind(), c("L'Ecuyer-CMRG", "Inversion", "Rejection"))
    set.seed(7101L)
    present_before <- get(
      ".Random.seed", envir = .GlobalEnv, inherits = FALSE
    )
    kind_before <- RNGkind()
    two <- bootstrap_event_2020_risks(
      datasets = list(event, reordered_event),
      standardization = upstream_standardization,
      factor_level_contract = contract,
      fits = list(fit, reordered_fit),
      B = 2L, seed = 3L,
      min_success_fraction = 0.5, min_success_n = 2L,
      backend = "psock", workers = 2L
    )
    present_preserved <- identical(
      present_before,
      get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    ) && identical(kind_before, RNGkind())
    rm(".Random.seed", envir = .GlobalEnv)
    invalid_error <- try(
      bootstrap_event_2020_risks(
        datasets = list(event, reordered_event),
        standardization = upstream_standardization,
        factor_level_contract = contract,
        fits = list(fit, reordered_fit),
        B = 1L, seed = 3L,
        backend = "psock", workers = 1L
      ),
      silent = TRUE
    )
    error_absent_preserved <- inherits(invalid_error, "try-error") &&
      !exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE) &&
      identical(RNGkind(), c("L'Ecuyer-CMRG", "Inversion", "Rejection"))
    list(
      one = one, two = two,
      absent_preserved = absent_preserved,
      present_preserved = present_preserved,
      error_absent_preserved = error_absent_preserved,
      thread_environment_preserved = identical(
        thread_environment_before,
        Sys.getenv(thread_variables, unset = NA_character_)
      )
    )
  })
  point_names <- names(.em_extract_risk_estimands(standardized_risk_mi))
  mock_success <- function(b, attempts = 2L) {
    list(
      b = as.integer(b),
      estimate = stats::setNames(rep(as.numeric(b), length(point_names)),
                                 point_names),
      failure_stage = "none", separation = FALSE, warning_fit = FALSE,
      fit_attempts = as.integer(attempts), worker_rng_used = FALSE
    )
  }
  mock_results <- lapply(seq_len(10L), mock_success)
  mock_shuffled <- mock_results[c(1L, 10L, 2:9)]
  mock_collected <- .em_collect_bootstrap_results(
    mock_shuffled, 10L, point_names, 2L
  )
  mock_na_success <- mock_results[1:2]
  mock_na_success[[1L]]$estimate[1L] <- NA_real_
  mock_na_success_error <- try(
    .em_collect_bootstrap_results(mock_na_success, 2L, point_names, 2L),
    silent = TRUE
  )
  mock_attempts <- mock_results[1:2]
  mock_attempts[[1L]]$fit_attempts <- 99L
  mock_attempts_error <- try(
    .em_collect_bootstrap_results(mock_attempts, 2L, point_names, 2L),
    silent = TRUE
  )
  mock_failed_finite <- mock_results[1:2]
  mock_failed_finite[[1L]]$failure_stage <- "fit"
  mock_failed_finite[[1L]]$fit_attempts <- 1L
  mock_failed_finite_error <- try(
    .em_collect_bootstrap_results(
      mock_failed_finite, 2L, point_names, 2L
    ),
    silent = TRUE
  )
  mock_duplicate <- mock_results[1:2]
  mock_duplicate[[2L]]$b <- 1L
  mock_duplicate_error <- try(
    .em_collect_bootstrap_results(mock_duplicate, 2L, point_names, 2L),
    silent = TRUE
  )
  draw_hash_probe <- .em_with_preserved_seed(3L, function() {
    communities_n <- fit$community_spine_fingerprint$communities_n
    spine_sha256 <- fit$community_spine_fingerprint$digest
    draws <- .em_precompute_bootstrap_draws(2L, communities_n)
    original <- .em_bootstrap_draw_fingerprint(
      draws, communities_n, 2L, spine_sha256
    )
    altered <- draws
    altered[[1L]][1L] <- if (altered[[1L]][1L] == 1L) 2L else 1L
    altered_spine_sha256 <- digest::digest(
      "synthetic altered community spine", algo = "sha256",
      serialize = FALSE
    )
    list(
      original = original,
      altered = .em_bootstrap_draw_fingerprint(
        altered, communities_n, 2L, spine_sha256
      ),
      altered_spine = .em_bootstrap_draw_fingerprint(
        draws, communities_n, 2L, altered_spine_sha256
      )
    )
  })
  alignment_probe <- .em_validate_mi_alignment(
    list(event, reordered_event), fit$input_contract
  )
  repeated_community_draw <- rep.int(
    1L, alignment_probe$communities_n
  )
  duplicated_community_sample <- .em_resample_communities(
    event,
    id = fit$input_contract$id,
    community = fit$input_contract$community,
    period = fit$input_contract$period,
    ordered_communities = alignment_probe$ordered_communities,
    draw = repeated_community_draw
  )
  first_community_rows_n <- sum(
    as.character(event$communityID) ==
      alignment_probe$ordered_communities[1L]
  )
  duplicated_sample_id <- as.character(duplicated_community_sample$ID)
  duplicated_sample_community <- as.character(
    duplicated_community_sample$communityID
  )
  duplicated_sample_period <- duplicated_community_sample$period_index
  forced_worker_failure <- local({
    thread_variables <- names(
      .em_bootstrap_runtime_binding()$contract$
        psock_worker_thread_environment
    )
    thread_environment_before <- Sys.getenv(
      thread_variables, unset = NA_character_
    )
    set.seed(7201L)
    before <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    kind <- RNGkind()
    error <- try(
      .em_with_preserved_seed(5L, function() {
        .em_run_bootstrap_psock(
          tasks = list(list(force_worker_error = TRUE)),
          context = list(), workers = 1L,
          module_binding = .em_bootstrap_module_binding(),
          runtime_binding = .em_bootstrap_runtime_binding()
        )
      }),
      silent = TRUE
    )
    list(
      error = error,
      rng_preserved = identical(
        before, get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      ) && identical(kind, RNGkind()),
      thread_environment_preserved = identical(
        thread_environment_before,
        Sys.getenv(thread_variables, unset = NA_character_)
      )
    )
  })
  contains_private_bootstrap_payload <- function(x) {
    if (inherits(x, c("multinom", "nnet")) || is.matrix(x)) return(TRUE)
    if (is.data.frame(x) && any(names(x) %in% c(
      "ID", ".em_id", ".em_community", "participant_id",
      "participant_ids", "community_id", "community_ids",
      "community_labels", "draw", "draws"
    ))) return(TRUE)
    if (is.character(x) && any(grepl(
      paste0(
        "(^|[^0-9])[0-9]{12}([^0-9]|$)|",
        "bootstrap_(community|participant)_copy_"
      ), x,
      perl = TRUE
    ))) return(TRUE)
    if (is.list(x)) {
      return(any(vapply(x, contains_private_bootstrap_payload, logical(1L))))
    }
    FALSE
  }
  stopifnot(
    abs(effect - 0.55) < 0.16,
    identical(
      upstream_fit$primary_I_vs_N_exposure$estimate,
      fit$primary_I_vs_N_exposure$estimate
    ),
    abs(
      reordered_fit$primary_I_vs_N_exposure$estimate -
        fit$primary_I_vs_N_exposure$estimate
    ) < 1e-8,
    identical(
      reordered_fit$predictor_data_fingerprint$digest,
      fit$predictor_data_fingerprint$digest
    ),
    !identical(
      shifted_fit$predictor_data_fingerprint$digest,
      fit$predictor_data_fingerprint$digest
    ),
    identical(
      reordered_fit$mi_core_fingerprint$digest,
      fit$mi_core_fingerprint$digest
    ),
    identical(
      shifted_fit$mi_core_fingerprint$digest,
      fit$mi_core_fingerprint$digest
    ),
    identical(
      reordered_fit$community_spine_fingerprint$digest,
      fit$community_spine_fingerprint$digest
    ),
    identical(
      shifted_fit$community_spine_fingerprint$digest,
      fit$community_spine_fingerprint$digest
    ),
    !identical(
      community_drift_fit$community_spine_fingerprint$digest,
      fit$community_spine_fingerprint$digest
    ),
    !identical(
      core_mismatch_fit$mi_core_fingerprint$digest,
      fit$mi_core_fingerprint$digest
    ),
    identical(fit$mi_core_fingerprint$participant_keys_returned, FALSE),
    identical(fit$mi_core_fingerprint$participant_rows_returned, FALSE),
    !grepl(
      ids[1L], paste(unlist(fit$mi_core_fingerprint), collapse = " "),
      fixed = TRUE
    ),
    inherits(correctly_paired_shifted_mi,
             "charls_event_standardized_risk_mi"),
    !grepl(
      ids[1L],
      paste(unlist(fit$predictor_data_fingerprint), collapse = " "),
      fixed = TRUE
    ),
    fit$primary_I_vs_N_exposure$contrast == "I vs N",
    is.finite(fit$primary_I_vs_N_exposure$variance),
    fit$primary_I_vs_N_exposure$variance > 0,
    identical(
      fit$primary_I_vs_N_exposure$variance_method,
      .em_cluster_robust_method
    ),
    identical(fit$primary_I_vs_N_exposure$inference_role, "primary"),
    identical(
      fit$primary_I_vs_N_exposure$inference_variant,
      "community_cluster_robust_primary"
    ),
    identical(fit$primary_I_vs_N_exposure$cluster_level, "community"),
    fit$primary_I_vs_N_exposure$community_clusters_n ==
      nlevels(prepared$data$.em_community),
    fit$primary_I_vs_N_exposure$complete_data_df ==
      fit$primary_I_vs_N_exposure$community_clusters_n - 1,
    identical(
      fit$participant_I_vs_N_exposure_sensitivity$variance_method,
      .em_participant_cluster_robust_sensitivity_method
    ),
    identical(
      fit$participant_I_vs_N_exposure_sensitivity$inference_role,
      "sensitivity"
    ),
    identical(
      fit$participant_I_vs_N_exposure_sensitivity$inference_variant,
      "participant_cluster_robust_sensitivity"
    ),
    fit$participant_I_vs_N_exposure_sensitivity$participant_clusters_n ==
      nlevels(prepared$data$.em_id),
    abs(
      fit$primary_I_vs_N_exposure$p_value -
        2 * stats::pt(
          abs(fit$primary_I_vs_N_exposure$statistic),
          df = fit$primary_I_vs_N_exposure$complete_data_df,
          lower.tail = FALSE
        )
    ) < 1e-14,
    abs(
      reordered_fit$primary_I_vs_N_exposure$variance -
        fit$primary_I_vs_N_exposure$variance
    ) < 1e-8 * max(1, fit$primary_I_vs_N_exposure$variance),
    identical(
      fit$primary_I_vs_N_exposure_model_based_sensitivity$variance_method,
      "multinom observed-Hessian model-based"
    ),
    identical(
      fit$primary_I_vs_N_exposure_model_based_sensitivity$inference_role,
      "sensitivity"
    ),
    fit$primary_I_vs_N_exposure_model_based_sensitivity$estimate ==
      fit$primary_I_vs_N_exposure$estimate,
    isTRUE(fit$beta_I_inference_contract$primary_computed),
    !fit$primary_I_vs_N_exposure$participant_ids_returned,
    !fit$primary_I_vs_N_exposure$participant_scores_returned,
    !fit$primary_I_vs_N_exposure$participant_rows_returned,
    fit$specification$reference_state == "N",
    !fit$specification$unresolved_U_in_likelihood,
    !fit$specification$midpoint_or_exact_event_time_used,
    fit$fit_diagnostics$unresolved_U_rows_excluded_n == sum(code == "U"),
    all(c("I", "D", "M*") %in% fit$coefficients$outcome),
    !grepl(":", fit$formula, fixed = TRUE),
    identical(environment(fit$fit$terms), baseenv()),
    !any(c("model", "fitted.values", "residuals", "weights") %in%
         names(fit$fit)),
    all(prepared$data$.em_state_code != "U"),
    all(as.character(prepared$data$.em_outcome[
      prepared$data$.em_state_code %in% c("C", "M")
    ]) == "Mstar"),
    all(as.character(prepared$data$.em_history[
      prepared$data$.em_period == 1L
    ]) == .em_history_levels[1L]),
    all(as.character(prepared$data$.em_history[
      prepared$data$.em_period == 2L & prior_for_fitted == "N"
    ]) == .em_history_levels[2L]),
    all(as.character(prepared$data$.em_history[
      prepared$data$.em_period == 2L &
        prior_for_fitted %in% c("C", "M", "U")
    ]) == .em_history_levels[3L]),
    all(abs(tapply(
      standardized_risk$state_risks$risk,
      standardized_risk$state_risks$exposure_z,
      sum
    ) - 1) < 1e-10),
    all(standardized_risk$state_risks$risk >= 0 &
          standardized_risk$state_risks$risk <= 1),
    standardized_risk$impairment_contrast$risk_z1 >
      standardized_risk$impairment_contrast$risk_z0,
    max(abs(
      standardized_reordered$state_risks$risk -
        standardized_risk$state_risks$risk
    )) < 1e-10,
    all(abs(tapply(
      standardized_risk_mi$state_risks$risk,
      standardized_risk_mi$state_risks$exposure_z,
      sum
    ) - 1) < 1e-10),
    identical(
      names(combined_risk_estimands),
      .em_bootstrap_estimand_metadata()$estimand
    ),
    !anyDuplicated(names(combined_risk_estimands)),
    is.finite(
      standardized_risk_mi$impairment_contrast$
        risk_difference_z1_minus_z0
    ),
    is.finite(
      standardized_risk_mi$impairment_contrast$risk_ratio_z1_over_z0
    ),
    abs(
      standardized_risk_mi$impairment_contrast$
        risk_difference_z1_minus_z0 -
        (standardized_risk_mi$impairment_contrast$risk_z1 -
           standardized_risk_mi$impairment_contrast$risk_z0)
    ) < 1e-14,
    abs(
      standardized_risk_mi$impairment_contrast$risk_ratio_z1_over_z0 -
        standardized_risk_mi$impairment_contrast$risk_z1 /
          standardized_risk_mi$impairment_contrast$risk_z0
    ) < 1e-14,
    standardized_risk_mi$diagnostics$participant_rows_returned == FALSE,
    standardized_risk_mi$diagnostics$community_labels_returned == FALSE,
    identical(seed_before_bootstrap, seed_after_supplied_bootstrap),
    identical(seed_before_bootstrap, seed_after_bootstrap),
    psock_runs$absent_preserved,
    psock_runs$present_preserved,
    psock_runs$error_absent_preserved,
    psock_runs$thread_environment_preserved,
    identical(
      bootstrap_common_fields(bootstrap_risk),
      bootstrap_common_fields(psock_runs$one)
    ),
    identical(
      bootstrap_common_fields(bootstrap_risk),
      bootstrap_common_fields(psock_runs$two)
    ),
    psock_runs$one$bootstrap_diagnostics$bootstrap_backend == "psock",
    psock_runs$one$bootstrap_diagnostics$bootstrap_workers_used_n == 1L,
    psock_runs$two$bootstrap_diagnostics$bootstrap_workers_used_n == 2L,
    psock_runs$two$bootstrap_diagnostics$psock_workers_initialized_n == 2L,
    !psock_runs$two$bootstrap_diagnostics$worker_rng_used,
    psock_runs$two$bootstrap_diagnostics$
      master_precomputed_all_community_position_draws,
    psock_runs$two$bootstrap_diagnostics$result_order_restored_by_b,
    psock_runs$two$bootstrap_diagnostics$
      bootstrap_multinomial_fit_attempts_closed,
    identical(
      bootstrap_risk$bootstrap_diagnostics$draw_sha256,
      psock_runs$two$bootstrap_diagnostics$draw_sha256
    ),
    identical(
      bootstrap_risk$bootstrap_diagnostics$bootstrap_module_sha256,
      psock_runs$two$bootstrap_diagnostics$bootstrap_module_sha256
    ),
    identical(
      bootstrap_risk$bootstrap_diagnostics$runtime_contract_sha256,
      psock_runs$two$bootstrap_diagnostics$runtime_contract_sha256
    ),
    identical(
      draw_hash_probe$original,
      bootstrap_risk$bootstrap_diagnostics$draw_sha256
    ),
    !identical(draw_hash_probe$original, draw_hash_probe$altered),
    !identical(draw_hash_probe$original, draw_hash_probe$altered_spine),
    nrow(duplicated_community_sample) ==
      first_community_rows_n * alignment_probe$communities_n,
    length(unique(duplicated_sample_community)) ==
      alignment_probe$communities_n,
    !anyDuplicated(paste(
      duplicated_sample_id, duplicated_sample_period, sep = "\r"
    )),
    all(.em_constant_within_id(
      duplicated_sample_community, duplicated_sample_id
    )),
    identical(mock_collected$estimates[, 1L], as.numeric(seq_len(10L))),
    !mock_collected$result_input_order_was_canonical,
    mock_collected$result_order_restored_by_b,
    inherits(mock_na_success_error, "try-error"),
    inherits(mock_attempts_error, "try-error"),
    inherits(mock_failed_finite_error, "try-error"),
    inherits(mock_duplicate_error, "try-error"),
    inherits(forced_worker_failure$error, "try-error"),
    forced_worker_failure$rng_preserved,
    forced_worker_failure$thread_environment_preserved,
    !contains_private_bootstrap_payload(bootstrap_risk),
    !contains_private_bootstrap_payload(psock_runs$two),
    bootstrap_risk$bootstrap_diagnostics$successful_replicates_n == 2L,
    bootstrap_risk$bootstrap_diagnostics$failed_replicates_n == 0L,
    bootstrap_risk$bootstrap_diagnostics$success_rate == 1,
    identical(
      bootstrap_risk$bootstrap_diagnostics$resampling_unit, "community"
    ),
    bootstrap_risk$bootstrap_diagnostics$whole_community_resampling,
    bootstrap_risk$bootstrap_diagnostics$
      all_participants_and_period_rows_within_sampled_community_retained,
    bootstrap_risk$bootstrap_diagnostics$communities_in_sampling_spine_n ==
      alignment_probe$communities_n,
    bootstrap_risk$bootstrap_diagnostics$
      communities_sampled_per_replicate_n == alignment_probe$communities_n,
    identical(
      bootstrap_risk$bootstrap_diagnostics$draw_fingerprint_schema,
      "charls_event_community_position_draws_v1"
    ),
    identical(
      bootstrap_risk$bootstrap_diagnostics$community_spine_sha256,
      fit$community_spine_fingerprint$digest
    ),
    bootstrap_risk$bootstrap_diagnostics$
      paired_draw_reused_across_imputations,
    !bootstrap_risk$bootstrap_diagnostics$
      locked_production_target_500_met,
    !bootstrap_risk$bootstrap_diagnostics$participant_ids_returned,
    !bootstrap_risk$bootstrap_diagnostics$participant_rows_returned,
    !bootstrap_risk$bootstrap_diagnostics$community_labels_returned,
    !bootstrap_risk$bootstrap_diagnostics$community_draw_positions_returned,
    !bootstrap_risk$bootstrap_diagnostics$replicate_estimates_returned,
    all(is.finite(bootstrap_risk$bootstrap_summary$percentile_conf_low)),
    all(is.finite(bootstrap_risk$bootstrap_summary$percentile_conf_high)),
    sum(bootstrap_risk$failure_counts$failed_replicates_n) == 0L,
    !bootstrap_risk$combination_rule$
      imputation_regeneration_inside_bootstrap,
    bootstrap_single$bootstrap_diagnostics$
      point_multinomial_fits_performed_n == 1L,
    bootstrap_single$bootstrap_diagnostics$successful_replicates_n == 2L,
    !bootstrap_single$bootstrap_diagnostics$
      paired_draw_reused_across_imputations,
    !any(vapply(bootstrap_risk, function(x) {
      is.data.frame(x) && any(names(x) %in% c("ID", ".em_id"))
    }, logical(1L)))
  )

  duplicated_event <- rbind(event, event[1L, , drop = FALSE])
  duplicated_error <- try(
    fit_event_multinomial(
      duplicated_event, standardization, factor_level_contract = contract
    ),
    silent = TRUE
  )
  terminal_row <- which(event$period_index == 1L &
                          event$wave_state == "incident_impairment")[1L]
  post_terminal <- event[terminal_row, , drop = FALSE]
  post_terminal$period_index <- 2L
  chronology_error <- try(
    fit_event_multinomial(
      rbind(event, post_terminal), standardization,
      factor_level_contract = contract
    ),
    silent = TRUE
  )
  midpoint <- event
  midpoint$midpoint_event_time_assigned[1L] <- TRUE
  midpoint_error <- try(
    fit_event_multinomial(
      midpoint, standardization, factor_level_contract = contract
    ),
    silent = TRUE
  )
  missing_standardization_error <- try(
    fit_event_multinomial(
      event, standardization = NULL, factor_level_contract = contract
    ),
    silent = TRUE
  )
  nonterminal_id <- event$ID[
    event$period_index == 1L & !event$terminal_event
  ][1L]
  missing_followup <- event[
    !(event$ID == nonterminal_id & event$period_index == 2L), , drop = FALSE
  ]
  missing_followup_error <- try(
    fit_event_multinomial(
      missing_followup, standardization,
      factor_level_contract = contract
    ),
    silent = TRUE
  )
  baseline_impaired <- event
  baseline_impaired$baseline_research_defined_cognitive_impairment[1L] <- TRUE
  baseline_impaired_error <- try(
    fit_event_multinomial(
      baseline_impaired, standardization,
      factor_level_contract = contract
    ),
    silent = TRUE
  )
  wrong_marker_standardization <- new_event_exposure_standardization(
    "marker_value_for_primary_model", "CHG-CVAI", center, scale,
    reference_n = n
  )
  marker_mismatch_error <- try(
    fit_event_multinomial(
      event, standardization = wrong_marker_standardization,
      factor_level_contract = contract
    ),
    silent = TRUE
  )
  mismatched_mi <- event
  first_id <- mismatched_mi$ID[1L]
  mismatched_mi$ID[mismatched_mi$ID == first_id] <-
    "synthetic_misaligned_member"
  mi_alignment_error <- try(
    standardize_event_2020_risks_mi(
      list(fit, fit), list(event, mismatched_mi)
    ),
    silent = TRUE
  )
  fit_data_pairing_error <- try(
    standardize_event_2020_risks_mi(
      list(fit, shifted_fit), list(shifted_event, event)
    ),
    silent = TRUE
  )
  split_community <- event
  split_community$communityID <- as.character(split_community$communityID)
  split_rows <- which(split_community$ID == nonterminal_id)
  split_community$communityID[split_rows[2L]] <-
    alignment_probe$ordered_communities[
      alignment_probe$ordered_communities !=
        split_community$communityID[split_rows[1L]]
    ][1L]
  split_community_error <- try(
    fit_event_multinomial(
      split_community, standardization, factor_level_contract = contract
    ),
    silent = TRUE
  )
  missing_community <- event
  missing_community$communityID <- as.character(missing_community$communityID)
  missing_community$communityID[1L] <- NA_character_
  missing_community_error <- try(
    fit_event_multinomial(
      missing_community, standardization, factor_level_contract = contract
    ),
    silent = TRUE
  )
  blank_community <- event
  blank_community$communityID <- as.character(blank_community$communityID)
  blank_community$communityID[1L] <- ""
  blank_community_error <- try(
    fit_event_multinomial(
      blank_community, standardization, factor_level_contract = contract
    ),
    silent = TRUE
  )
  one_community <- event
  one_community$communityID <- "synthetic_single_community"
  one_community_error <- try(
    fit_event_multinomial(
      one_community, standardization, factor_level_contract = contract
    ),
    silent = TRUE
  )
  community_mapping_pool_error <- try(
    pool_event_model_coefficient(list(fit, community_drift_fit)),
    silent = TRUE
  )
  community_mapping_alignment_error <- try(
    standardize_event_2020_risks_mi(
      list(fit, community_drift_fit),
      list(event, community_drift_event)
    ),
    silent = TRUE
  )
  stopifnot(
    inherits(duplicated_error, "try-error"),
    inherits(chronology_error, "try-error"),
    inherits(midpoint_error, "try-error"),
    inherits(missing_standardization_error, "try-error"),
    inherits(missing_followup_error, "try-error"),
    inherits(baseline_impaired_error, "try-error"),
    inherits(marker_mismatch_error, "try-error"),
    inherits(mi_alignment_error, "try-error"),
    inherits(fit_data_pairing_error, "try-error"),
    inherits(split_community_error, "try-error"),
    inherits(missing_community_error, "try-error"),
    inherits(blank_community_error, "try-error"),
    inherits(one_community_error, "try-error"),
    inherits(community_mapping_pool_error, "try-error"),
    inherits(community_mapping_alignment_error, "try-error")
  )

  estimates <- c(0.50, 0.56, 0.54, 0.58)
  variances <- c(0.020, 0.021, 0.019, 0.020)
  pooled <- pool_event_rubin_coefficient(
    estimates, variances, "I_vs_N_exposure",
    complete_data_df = 120,
    variance_method = "synthetic robust variance",
    inference_role = "test"
  )
  expected_total <- mean(variances) +
    (1 + 1 / length(estimates)) * stats::var(estimates)
  expected_lambda <-
    ((1 + 1 / length(estimates)) * stats::var(estimates)) /
      expected_total
  expected_large_df <- (length(estimates) - 1) / expected_lambda^2
  expected_observed_df <-
    (120 + 1) / (120 + 3) * 120 * (1 - expected_lambda)
  expected_br_df <- expected_large_df * expected_observed_df /
    (expected_large_df + expected_observed_df)
  expected_mc_error <- sqrt(stats::var(estimates) / length(estimates))
  stopifnot(
    abs(pooled$estimate - mean(estimates)) < 1e-12,
    abs(pooled$total_variance - expected_total) < 1e-12,
    abs(pooled$df - expected_br_df) < 1e-12,
    pooled$complete_data_df == 120,
    identical(
      pooled$df_method,
      "Barnard-Rubin with conservative complete-data df"
    ),
    abs(pooled$mi_monte_carlo_error - expected_mc_error) < 1e-12,
    abs(
      pooled$mi_monte_carlo_error_over_std_error -
        expected_mc_error / sqrt(expected_total)
    ) < 1e-12,
    pooled$fraction_missing_information >= 0,
    pooled$fraction_missing_information <= 1,
    pooled$odds_ratio == exp(pooled$estimate),
    pooled$odds_ratio_conf_low == exp(pooled$conf_low),
    pooled$odds_ratio_conf_high == exp(pooled$conf_high)
  )
  pooled_fits <- pool_event_model_coefficient(list(fit, reordered_fit))
  pooled_model_based <- pool_event_model_coefficient(
    list(fit, reordered_fit),
    variance_type = "model_based_hessian_sensitivity"
  )
  pooled_participant_sensitivity <- pool_event_model_coefficient(
    list(fit, reordered_fit),
    variance_type = "participant_cluster_robust_sensitivity"
  )
  pooled_bundle <- pool_event_I_vs_N_exposure_inference(
    list(fit, reordered_fit)
  )
  pooled_imputed_covariate_change <- pool_event_model_coefficient(
    list(fit, shifted_fit)
  )
  expected_complete_df <- min(
    fit$primary_I_vs_N_exposure$community_clusters_n,
    reordered_fit$primary_I_vs_N_exposure$community_clusters_n
  ) - 1
  stopifnot(
    pooled_fits$coefficient == "I_vs_N_exposure",
    pooled_fits$inference_role == "primary",
    pooled_fits$complete_data_df == expected_complete_df,
    pooled_fits$df <= pooled_fits$complete_data_df,
    pooled_fits$within_imputation_variance_method ==
      .em_cluster_robust_method,
    pooled_fits$inference_variant == "community_cluster_robust_primary",
    pooled_fits$community_clusters_min_n ==
      min(
        fit$primary_I_vs_N_exposure$community_clusters_n,
        reordered_fit$primary_I_vs_N_exposure$community_clusters_n
      ),
    is.na(pooled_fits$participant_clusters_min_n),
    pooled_participant_sensitivity$inference_role == "sensitivity",
    pooled_participant_sensitivity$inference_variant ==
      "participant_cluster_robust_sensitivity",
    pooled_participant_sensitivity$within_imputation_variance_method ==
      .em_participant_cluster_robust_sensitivity_method,
    !pooled_fits$participant_ids_returned,
    !pooled_fits$participant_scores_returned,
    !pooled_fits$participant_rows_returned,
    pooled_model_based$inference_role == "sensitivity",
    pooled_model_based$within_imputation_variance_method ==
      "multinom observed-Hessian model-based",
    inherits(pooled_bundle, "charls_event_beta_I_mi_inference"),
    identical(
      pooled_bundle$primary_community_cluster_robust,
      pooled_fits
    ),
    identical(
      pooled_bundle$participant_cluster_robust_sensitivity,
      pooled_participant_sensitivity
    ),
    identical(
      pooled_bundle$model_based_hessian_sensitivity,
      pooled_model_based
    ),
    pooled_imputed_covariate_change$coefficient == "I_vs_N_exposure",
    !pooled_bundle$privacy_contract$community_labels_returned,
    !pooled_bundle$privacy_contract$participant_ids_returned,
    !pooled_bundle$privacy_contract$participant_scores_returned,
    !pooled_bundle$privacy_contract$participant_rows_returned
  )

  tampered_variance <- fit
  tampered_variance$primary_I_vs_N_exposure$variance <- -1
  tampered_variance_error <- try(
    pool_event_model_coefficient(list(tampered_variance, reordered_fit)),
    silent = TRUE
  )
  tampered_method <- fit
  tampered_method$primary_I_vs_N_exposure$variance_method <- "HC0"
  tampered_method_error <- try(
    pool_event_model_coefficient(list(tampered_method, reordered_fit)),
    silent = TRUE
  )
  tampered_clusters <- fit
  tampered_clusters$primary_I_vs_N_exposure$community_clusters_n <- 1L
  tampered_clusters_error <- try(
    pool_event_model_coefficient(list(tampered_clusters, reordered_fit)),
    silent = TRUE
  )
  tampered_estimate <- fit
  tampered_estimate$primary_I_vs_N_exposure$estimate <-
    tampered_estimate$primary_I_vs_N_exposure$estimate + 0.01
  tampered_estimate_error <- try(
    pool_event_model_coefficient(list(tampered_estimate, reordered_fit)),
    silent = TRUE
  )
  skipped_robust <- fit
  skipped_robust$primary_I_vs_N_exposure <- NULL
  skipped_robust$participant_I_vs_N_exposure_sensitivity <- NULL
  skipped_robust$beta_I_inference_contract$primary_computed <- FALSE
  skipped_robust$fit_diagnostics$
    community_cluster_robust_beta_I_computed <- FALSE
  skipped_robust$fit_diagnostics$community_clusters_n <- NA_integer_
  skipped_robust$fit_diagnostics$community_cluster_robust_method <-
    NA_character_
  skipped_robust$fit_diagnostics$
    participant_cluster_robust_sensitivity_computed <- FALSE
  skipped_robust$fit_diagnostics$participant_clusters_n <- NA_integer_
  skipped_robust$fit_diagnostics$participant_cluster_robust_sensitivity_method <-
    NA_character_
  skipped_robust_error <- try(
    pool_event_model_coefficient(list(skipped_robust, reordered_fit)),
    silent = TRUE
  )
  wrong_coefficient_error <- try(
    pool_event_model_coefficient(
      list(fit, reordered_fit), coefficient = ".em_exposure_z"
    ),
    silent = TRUE
  )
  invalid_complete_df_error <- try(
    pool_event_rubin_coefficient(
      estimates, variances, "I_vs_N_exposure", complete_data_df = 0
    ),
    silent = TRUE
  )
  core_mismatch_error <- try(
    pool_event_model_coefficient(list(fit, core_mismatch_fit)),
    silent = TRUE
  )
  stopifnot(
    inherits(tampered_variance_error, "try-error"),
    inherits(tampered_method_error, "try-error"),
    inherits(tampered_clusters_error, "try-error"),
    inherits(tampered_estimate_error, "try-error"),
    inherits(skipped_robust_error, "try-error"),
    inherits(wrong_coefficient_error, "try-error"),
    inherits(invalid_complete_df_error, "try-error"),
    inherits(core_mismatch_error, "try-error")
  )
  invisible(TRUE)
}
