# Pure construction of in-memory model inputs from the frozen cohort flags.
#
# This module performs no file I/O and fits no model.  Participant identifiers
# exist only in the three returned in-memory analysis tables.  All QC and
# invariant tables are aggregate and identifier-free.

.mi_require_columns <- function(data, columns, label) {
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

.mi_numeric <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  output <- suppressWarnings(as.numeric(x))
  output[!is.finite(output)] <- NA_real_
  output
}

.mi_logical <- function(x, label) {
  if (is.logical(x)) return(x)
  if (is.numeric(x) || is.integer(x)) {
    invalid <- !is.na(x) & !(x %in% c(0, 1))
    if (any(invalid)) {
      stop("`", label, "` must contain only 0, 1, or NA.", call. = FALSE)
    }
    return(as.logical(x))
  }
  stop("`", label, "` must be logical or coded 0/1.", call. = FALSE)
}

.mi_assert_unique_id <- function(data, label) {
  .mi_require_columns(data, "ID", label)
  id <- as.character(data$ID)
  if (anyNA(id) || any(!nzchar(id)) || anyDuplicated(id)) {
    stop("`", label, "` must have complete unique IDs.", call. = FALSE)
  }
  invisible(TRUE)
}

.mi_assert_long_key <- function(data, label) {
  .mi_require_columns(data, c("ID", "wave"), label)
  id <- as.character(data$ID)
  wave <- .mi_numeric(data$wave)
  key <- paste(wave, id, sep = "::")
  if (anyNA(id) || any(!nzchar(id)) || anyNA(wave) || anyDuplicated(key)) {
    stop("`", label, "` must have complete unique wave-person keys.",
         call. = FALSE)
  }
  invisible(TRUE)
}

.mi_observed <- function(x) {
  output <- !is.na(x)
  if (is.character(x)) output <- output & nzchar(trimws(x))
  output
}

.mi_month_index <- function(year, month) {
  year <- .mi_numeric(year)
  month <- .mi_numeric(month)
  valid <- !is.na(year) & !is.na(month) & month %in% 1:12
  output <- rep(NA_real_, length(year))
  output[valid] <- year[valid] * 12 + month[valid] - 1
  output
}

.mi_default_covariates <- c(
  "age_2011", "sex", "education_group", "urban_residence",
  "partnered", "smoking", "alcohol", "cesd10",
  "adl_any_limitation", "hypertension", "diabetes", "heart_problems",
  "stroke"
)

.mi_marker_specs <- list(
  `CHG-WC` = c(
    early = "chg_wc_2011", late = "chg_wc_2015",
    twa = "chg_wc_twa", cumulative = "chg_wc_cumulative",
    annual = "chg_wc_annual_change", pattern = "chg_wc_pattern"
  ),
  `CHG-CVAI` = c(
    early = "chg_cvai_2011", late = "chg_cvai_2015",
    twa = "chg_cvai_twa", cumulative = "chg_cvai_cumulative",
    annual = "chg_cvai_annual_change", pattern = "chg_cvai_pattern"
  )
)

.mi_cognition_valid <- function(data) {
  score <- .mi_numeric(data$protocol_harmonized_cognition)
  score_available <- .mi_logical(
    data$protocol_score_available, "protocol_score_available"
  )
  date_valid <- .mi_logical(data$date_valid, "date_valid")
  proxy <- if ("proxy_excluded" %in% names(data)) {
    .mi_logical(data$proxy_excluded, "proxy_excluded")
  } else {
    rep(NA, nrow(data))
  }
  valid <- !is.na(score_available) & score_available &
    !is.na(date_valid) & date_valid & is.finite(score) &
    score >= 0 & score <= 21 &
    is.finite(.mi_numeric(data$interview_month_index))
  if (any(valid & !is.na(proxy) & proxy)) {
    stop("A proxy-excluded row cannot be a valid direct cognitive observation.",
         call. = FALSE)
  }
  valid
}

.mi_assert_cognition_death_chronology <- function(
    ids, cognition_panel, tracking_panel) {
  ids <- unique(as.character(ids))
  death_seen_before <- rep(FALSE, length(ids))
  for (wave in c(2015L, 2018L, 2020L)) {
    cognition_source <- cognition_panel[
      cognition_panel$wave == wave, , drop = FALSE
    ]
    cognition_index <- match(ids, as.character(cognition_source$ID))
    score_valid <- rep(FALSE, length(ids))
    matched_cognition <- !is.na(cognition_index)
    if (any(matched_cognition)) {
      score_valid[matched_cognition] <- .mi_cognition_valid(
        cognition_source[cognition_index[matched_cognition], , drop = FALSE]
      )
    }
    tracking_source <- tracking_panel[
      tracking_panel$wave == wave, , drop = FALSE
    ]
    tracking_index <- match(ids, as.character(tracking_source$ID))
    died <- rep(NA, length(ids))
    matched_tracking <- !is.na(tracking_index)
    if (any(matched_tracking)) {
      died[matched_tracking] <- .mi_logical(
        tracking_source$died[tracking_index[matched_tracking]],
        paste0(wave, " died")
      )
    }
    known_alive <- !is.na(died) & !died
    if (any(score_valid & !is.na(died) & died)) {
      stop("A valid cognitive score co-occurs with death in wave ", wave,
           ".", call. = FALSE)
    }
    if (any(score_valid & death_seen_before)) {
      stop("A valid cognitive score occurs after an earlier recorded death.",
           call. = FALSE)
    }
    if (any(known_alive & death_seen_before)) {
      stop("A participant is recorded alive after an earlier recorded death.",
           call. = FALSE)
    }
    death_seen_before <- death_seen_before | (!is.na(died) & died)
  }
  invisible(TRUE)
}

.mi_lookup <- function(panel, ids, wave, column) {
  source <- panel[panel$wave == wave, , drop = FALSE]
  index <- match(ids, as.character(source$ID))
  source[[column]][index]
}

.mi_attach_covariates <- function(data, covariate_panel, covariate_columns) {
  index <- match(as.character(data$ID), as.character(covariate_panel$ID))
  data$covariate_panel_matched <- !is.na(index)
  availability_columns <- character()
  if (length(covariate_columns)) {
    for (column in covariate_columns) {
      data[[column]] <- covariate_panel[[column]][index]
      availability <- paste0("covariate_available__", column)
      data[[availability]] <- .mi_observed(data[[column]])
      availability_columns <- c(availability_columns, availability)
    }
    matrix <- as.matrix(data[, availability_columns, drop = FALSE])
    storage.mode(matrix) <- "logical"
    data$covariates_observed_n <- rowSums(matrix)
    data$covariates_complete <- rowSums(matrix) == length(covariate_columns)
    data$covariate_missing_fields <- vapply(
      seq_len(nrow(data)),
      function(i) {
        missing <- covariate_columns[!matrix[i, ]]
        if (length(missing)) paste(missing, collapse = ";") else NA_character_
      },
      character(1L)
    )
  } else {
    data$covariates_observed_n <- rep(0L, nrow(data))
    data$covariates_complete <- rep(TRUE, nrow(data))
    data$covariate_missing_fields <- rep(NA_character_, nrow(data))
  }
  data$covariates_required_n <- length(covariate_columns)
  data
}

.mi_attach_b_exposure <- function(data, exposure_panel, marker) {
  specification <- .mi_marker_specs[[marker]]
  index <- match(as.character(data$ID), as.character(exposure_panel$ID))
  if (anyNA(index)) {
    stop(marker, " eligible B members are missing from exposure_panel.",
         call. = FALSE)
  }
  numeric_roles <- c("early", "late", "twa", "cumulative", "annual")
  values <- lapply(numeric_roles, function(role) {
    .mi_numeric(exposure_panel[[specification[[role]]]][index])
  })
  names(values) <- numeric_roles
  if (any(!vapply(values, function(x) all(is.finite(x)), logical(1L)))) {
    stop(marker, " eligible B members lack complete exposure-window values.",
         call. = FALSE)
  }
  interval <- .mi_numeric(exposure_panel$exposure_interval_years[index])
  if (any(!is.finite(interval) | interval <= 0)) {
    stop(marker, " eligible B members lack a positive exposure interval.",
         call. = FALSE)
  }
  data$marker_2011 <- values$early
  data$marker_2015 <- values$late
  data$marker_twa <- values$twa
  data$marker_cumulative <- values$cumulative
  data$marker_annual_change <- values$annual
  data$marker_pattern <- if (specification[["pattern"]] %in%
      names(exposure_panel)) {
    as.character(exposure_panel[[specification[["pattern"]]]][index])
  } else {
    rep(NA_character_, nrow(data))
  }
  data$exposure_interval_years <- interval
  data$marker_value_for_primary_model <- data$marker_twa
  data$exposure_values_available <- TRUE
  data
}

.mi_attach_wave_outcome <- function(data, cognitive_outcome_panel) {
  key <- paste(data$wave, data$ID, sep = "::")
  source_key <- paste(
    cognitive_outcome_panel$wave, cognitive_outcome_panel$ID, sep = "::"
  )
  index <- match(key, source_key)
  data$research_defined_cognitive_impairment <- .mi_logical(
    cognitive_outcome_panel$research_defined_cognitive_impairment[index],
    "research_defined_cognitive_impairment"
  )
  available <- .mi_logical(
    cognitive_outcome_panel$classification_available[index],
    "classification_available"
  )
  available[is.na(available)] <- FALSE
  if (any(available != !is.na(data$research_defined_cognitive_impairment))) {
    stop("Outcome classification availability is internally inconsistent.",
         call. = FALSE)
  }
  data$outcome_classification_available <- available
  data
}

.mi_build_continuous <- function(
    membership, marker, cohort, baseline_marker_panel, exposure_panel,
    cognition_panel, cognitive_outcome_panel, covariate_panel,
    covariate_columns) {
  eligibility_column <- if (cohort == "Cohort A") {
    "cohort_a_eligible"
  } else {
    "b_continuous_eligible"
  }
  member <- membership[membership$marker == marker, , drop = FALSE]
  eligible <- .mi_logical(member[[eligibility_column]], eligibility_column)
  eligible[is.na(eligible)] <- FALSE
  eligible_ids <- as.character(member$ID[eligible])
  waves <- if (cohort == "Cohort A") {
    c(2011L, 2013L, 2015L, 2018L, 2020L)
  } else {
    c(2015L, 2018L, 2020L)
  }
  rows <- cognition_panel$wave %in% waves &
    as.character(cognition_panel$ID) %in% eligible_ids &
    .mi_cognition_valid(cognition_panel)
  cognition <- cognition_panel[rows, , drop = FALSE]
  cognition$ID <- as.character(cognition$ID)
  cognition$wave <- as.integer(cognition$wave)
  baseline_wave <- if (cohort == "Cohort A") 2011L else 2015L
  baseline_source <- cognition[
    cognition$wave == baseline_wave,
    c("ID", "interview_month_index"), drop = FALSE
  ]
  if (anyDuplicated(baseline_source$ID)) {
    stop(cohort, " has duplicated time-zero observations.", call. = FALSE)
  }
  baseline_index <- match(cognition$ID, baseline_source$ID)
  baseline_month <- .mi_numeric(
    baseline_source$interview_month_index[baseline_index]
  )
  cognition$analysis_time_months <-
    .mi_numeric(cognition$interview_month_index) - baseline_month
  cognition$analysis_time_years <- cognition$analysis_time_months / 12
  if (any(!is.finite(cognition$analysis_time_years)) ||
      any(cognition$analysis_time_years < 0)) {
    stop(cohort, " contains invalid cognition timing.", call. = FALSE)
  }
  cognition <- cognition[order(cognition$ID, cognition$wave), , drop = FALSE]
  rownames(cognition) <- NULL
  monotone_time <- vapply(
    split(cognition$analysis_time_years, cognition$ID),
    function(time) length(time) < 2L || all(diff(time) > 0),
    logical(1L)
  )
  if (any(!monotone_time)) {
    stop(cohort, " contains non-increasing cognitive assessment times.",
         call. = FALSE)
  }
  observed_ids <- unique(cognition$ID)
  if (!setequal(observed_ids, eligible_ids)) {
    stop(cohort, " model input does not cover every eligible member.",
         call. = FALSE)
  }
  observations <- table(cognition$ID)
  baseline_counts <- table(cognition$ID[cognition$wave == baseline_wave])
  observation_count <- as.integer(observations[eligible_ids])
  baseline_count <- as.integer(baseline_counts[eligible_ids])
  observation_count[is.na(observation_count)] <- 0L
  baseline_count[is.na(baseline_count)] <- 0L
  if (any(observation_count < 2L) || any(baseline_count != 1L)) {
    stop(cohort, " eligibility is inconsistent with repeated-score input.",
         call. = FALSE)
  }

  output <- data.frame(
    ID = cognition$ID,
    marker = marker,
    cohort = cohort,
    wave = cognition$wave,
    interview_year = .mi_numeric(cognition$interview_year),
    interview_month = .mi_numeric(cognition$interview_month),
    interview_month_index = .mi_numeric(cognition$interview_month_index),
    analysis_time_months = cognition$analysis_time_months,
    analysis_time_years = cognition$analysis_time_years,
    baseline_observation = cognition$wave == baseline_wave,
    postbaseline_observation = cognition$wave != baseline_wave,
    protocol_harmonized_cognition = .mi_numeric(
      cognition$protocol_harmonized_cognition
    ),
    protocol_score_available = TRUE,
    cognition_date_available = TRUE,
    analysis_observation_available = TRUE,
    proxy_excluded = if ("proxy_excluded" %in% names(cognition)) {
      .mi_logical(cognition$proxy_excluded, "proxy_excluded")
    } else {
      rep(NA, nrow(cognition))
    },
    proxy_status_known = if ("proxy_status_known" %in% names(cognition)) {
      .mi_logical(cognition$proxy_status_known, "proxy_status_known")
    } else {
      rep(NA, nrow(cognition))
    },
    observation_state = "observed_direct_cognition",
    stringsAsFactors = FALSE
  )
  output$observation_number <- ave(
    seq_len(nrow(output)), output$ID, FUN = seq_along
  )
  if (cohort == "Cohort A") {
    specification <- .mi_marker_specs[[marker]]
    .mi_require_columns(
      baseline_marker_panel, c("ID", specification[["early"]]),
      "baseline_marker_panel"
    )
    index <- match(output$ID, as.character(baseline_marker_panel$ID))
    marker_value <- .mi_numeric(
      baseline_marker_panel[[specification[["early"]]]][index]
    )
    if (anyNA(index) || any(!is.finite(marker_value))) {
      stop(marker, " eligible Cohort A members lack baseline marker values.",
           call. = FALSE)
    }
    output$marker_2011 <- marker_value
    output$marker_2015 <- NA_real_
    output$marker_twa <- NA_real_
    output$marker_cumulative <- NA_real_
    output$marker_annual_change <- NA_real_
    output$marker_pattern <- NA_character_
    output$exposure_interval_years <- NA_real_
    output$marker_value_for_primary_model <- marker_value
    output$exposure_values_available <- TRUE
    output$exposure_definition <- "2011 baseline marker"
  } else {
    output <- .mi_attach_b_exposure(output, exposure_panel, marker)
    output$exposure_definition <-
      "two-wave 2011/12-2015 exposure window; TWA primary"
  }
  output <- .mi_attach_wave_outcome(output, cognitive_outcome_panel)
  landmark <- cognitive_outcome_panel[
    cognitive_outcome_panel$wave == 2015L, , drop = FALSE
  ]
  landmark_index <- match(output$ID, as.character(landmark$ID))
  output$landmark_research_defined_cognitive_impairment <- .mi_logical(
    landmark$research_defined_cognitive_impairment[landmark_index],
    "landmark_research_defined_cognitive_impairment"
  )
  output <- .mi_attach_covariates(
    output, covariate_panel, covariate_columns
  )
  output
}

.mi_build_event <- function(
    membership, marker, exposure_panel, cognition_panel,
    cognitive_outcome_panel, tracking_panel, covariate_panel,
    covariate_columns) {
  member <- membership[membership$marker == marker, , drop = FALSE]
  eligible <- .mi_logical(member$b_event_eligible, "b_event_eligible")
  eligible[is.na(eligible)] <- FALSE
  ids <- as.character(member$ID[eligible])
  if (!length(ids)) {
    stop(marker, " B-event risk set is empty; model input is not estimable.",
         call. = FALSE)
  }
  membership_impairment <- .mi_logical(
    member$baseline_research_defined_cognitive_impairment[eligible],
    "membership baseline impairment"
  )
  if (anyNA(membership_impairment) || any(membership_impairment)) {
    stop(marker, " B-event membership is not landmark nonimpaired.",
         call. = FALSE)
  }
  baseline_score <- .mi_numeric(
    .mi_lookup(
      cognition_panel, ids, 2015L, "protocol_harmonized_cognition"
    )
  )
  baseline_month <- .mi_numeric(
    .mi_lookup(cognition_panel, ids, 2015L, "interview_month_index")
  )
  baseline_source <- cognition_panel[
    cognition_panel$wave == 2015L, , drop = FALSE
  ]
  baseline_index <- match(ids, as.character(baseline_source$ID))
  baseline_valid <- rep(FALSE, length(ids))
  matched_baseline <- !is.na(baseline_index)
  if (any(matched_baseline)) {
    baseline_valid[matched_baseline] <- .mi_cognition_valid(
      baseline_source[baseline_index[matched_baseline], , drop = FALSE]
    )
  }
  baseline_impairment <- .mi_logical(
    .mi_lookup(
      cognitive_outcome_panel, ids, 2015L,
      "research_defined_cognitive_impairment"
    ),
    "2015 impairment"
  )
  baseline_classification_available <- .mi_logical(
    .mi_lookup(
      cognitive_outcome_panel, ids, 2015L, "classification_available"
    ),
    "2015 classification_available"
  )
  baseline_classification_available[
    is.na(baseline_classification_available)
  ] <- FALSE
  if (any(
    baseline_classification_available != !is.na(baseline_impairment)
  )) {
    stop("Landmark outcome classification availability is inconsistent.",
         call. = FALSE)
  }
  if (any(!baseline_valid) || anyNA(baseline_impairment) ||
      any(baseline_impairment)) {
    stop(marker, " B-event entry is inconsistent with the landmark risk set.",
         call. = FALSE)
  }
  landmark_age <- .mi_numeric(
    .mi_lookup(cognitive_outcome_panel, ids, 2015L, "assessment_age")
  )
  landmark_education <- as.character(
    .mi_lookup(
      cognitive_outcome_panel, ids, 2015L, "fixed_2011_education"
    )
  )
  if (any(!is.finite(landmark_age) | landmark_age < 45) ||
      anyNA(landmark_education) ||
      any(!nzchar(trimws(landmark_education)))) {
    stop(marker, " B-event members lack valid landmark age or education.",
         call. = FALSE)
  }
  covariate_index <- match(ids, as.character(covariate_panel$ID))
  covariate_education <- as.character(
    covariate_panel$education_group[covariate_index]
  )
  if (anyNA(covariate_index) || anyNA(covariate_education) ||
      any(!nzchar(trimws(covariate_education))) ||
      any(covariate_education != landmark_education)) {
    stop(
      marker,
      " B-event cutoff education is inconsistent with baseline covariates.",
      call. = FALSE
    )
  }
  landmark_died <- .mi_logical(
    .mi_lookup(tracking_panel, ids, 2015L, "died"), "2015 died"
  )
  if (anyNA(landmark_died) || any(landmark_died)) {
    stop(marker, " B-event members must be known alive at the landmark.",
         call. = FALSE)
  }

  visits <- c(2018L, 2020L)
  impairment <- sapply(visits, function(wave) {
    .mi_logical(
      .mi_lookup(
        cognitive_outcome_panel, ids, wave,
        "research_defined_cognitive_impairment"
      ),
      paste0(wave, " impairment")
    )
  })
  classification_available <- sapply(visits, function(wave) {
    .mi_logical(
      .mi_lookup(
        cognitive_outcome_panel, ids, wave, "classification_available"
      ),
      paste0(wave, " classification_available")
    )
  })
  classification_available[is.na(classification_available)] <- FALSE
  died <- sapply(visits, function(wave) {
    .mi_logical(
      .mi_lookup(tracking_panel, ids, wave, "died"),
      paste0(wave, " died")
    )
  })
  if (is.null(dim(impairment))) impairment <- matrix(impairment, ncol = 2L)
  if (is.null(dim(classification_available))) {
    classification_available <- matrix(
      classification_available, ncol = 2L
    )
  }
  if (is.null(dim(died))) died <- matrix(died, ncol = 2L)
  colnames(impairment) <- colnames(died) <- as.character(visits)
  colnames(classification_available) <- as.character(visits)
  if (any(classification_available != !is.na(impairment))) {
    stop("Follow-up outcome classification availability is inconsistent.",
         call. = FALSE)
  }

  cognition_month <- sapply(visits, function(wave) {
    .mi_numeric(.mi_lookup(
      cognition_panel, ids, wave, "interview_month_index"
    ))
  })
  cognition_valid <- sapply(visits, function(wave) {
    score <- .mi_numeric(.mi_lookup(
      cognition_panel, ids, wave, "protocol_harmonized_cognition"
    ))
    available <- .mi_logical(.mi_lookup(
      cognition_panel, ids, wave, "protocol_score_available"
    ), paste0(wave, " protocol_score_available"))
    date <- .mi_logical(.mi_lookup(
      cognition_panel, ids, wave, "date_valid"
    ), paste0(wave, " date_valid"))
    month <- .mi_numeric(.mi_lookup(
      cognition_panel, ids, wave, "interview_month_index"
    ))
    !is.na(available) & available & !is.na(date) & date &
      is.finite(score) & score >= 0 & score <= 21 & is.finite(month)
  })
  tracking_month <- sapply(visits, function(wave) {
    .mi_month_index(
      .mi_lookup(tracking_panel, ids, wave, "interview_year"),
      .mi_lookup(tracking_panel, ids, wave, "interview_month")
    )
  })
  if (is.null(dim(cognition_month))) {
    cognition_month <- matrix(cognition_month, ncol = 2L)
    cognition_valid <- matrix(cognition_valid, ncol = 2L)
    tracking_month <- matrix(tracking_month, ncol = 2L)
  }
  if (any(!is.na(impairment) & !cognition_valid)) {
    stop("A classified event outcome lacks a valid direct cognitive score.",
         call. = FALSE)
  }
  if (any(cognition_valid & !is.na(died) & died)) {
    stop("A valid cognitive score co-occurs with death in a follow-up wave.",
         call. = FALSE)
  }
  cognitive_time <- sweep(cognition_month, 1L, baseline_month, "-") / 12
  tracking_time <- sweep(tracking_month, 1L, baseline_month, "-") / 12
  outcome_time <- sapply(visits, function(wave) {
    .mi_numeric(.mi_lookup(
      cognitive_outcome_panel, ids, wave, "time_years"
    ))
  })
  if (is.null(dim(outcome_time))) outcome_time <- matrix(outcome_time, ncol = 2L)
  state_time <- matrix(NA_real_, nrow = length(ids), ncol = 2L)
  scheduled_time <- cognitive_time
  scheduled_time[!is.finite(scheduled_time)] <-
    tracking_time[!is.finite(scheduled_time)]
  for (j in seq_len(2L)) {
    classified <- !is.na(impairment[, j])
    if (any(classified & !is.finite(outcome_time[, j]))) {
      stop("A classified event outcome lacks an assessment time.",
           call. = FALSE)
    }
    if (any(classified & (
      !is.finite(cognitive_time[, j]) |
        abs(outcome_time[, j] - cognitive_time[, j]) > 1e-8
    ))) {
      stop("A classified event outcome has inconsistent cognition timing.",
           call. = FALSE)
    }
    if (any(cognition_valid[, j] & !is.finite(cognitive_time[, j]))) {
      stop("An observed cognitive score lacks a valid assessment time.",
           call. = FALSE)
    }
    state_time[cognition_valid[, j], j] <-
      cognitive_time[cognition_valid[, j], j]
    tracked <- !cognition_valid[, j] & !is.na(died[, j])
    if (any(tracked & !is.finite(tracking_time[, j]))) {
      stop("A known alive/death state lacks a tracking time.",
           call. = FALSE)
    }
    state_time[tracked, j] <- tracking_time[tracked, j]
  }
  process <- construct_landmark_competing_followup(
    baseline_impairment = rep(FALSE, length(ids)),
    followup_impairment = impairment,
    died = died,
    followup_time_years = state_time,
    visit_labels = as.character(visits),
    followup_cognition_observed = cognition_valid
  )
  state <- matrix(
    classify_landmark_followup_state(
      as.vector(impairment), as.vector(died),
      cognition_observed = as.vector(cognition_valid)
    ),
    nrow = length(ids), ncol = 2L
  )
  grid <- data.frame(
    participant_row = rep(seq_along(ids), each = 2L),
    period_index = rep(seq_len(2L), times = length(ids)),
    stringsAsFactors = FALSE
  )
  terminal_order <- match(
    process$participant$terminal_visit, as.character(visits)
  )
  keep <- is.na(terminal_order[grid$participant_row]) |
    grid$period_index <= terminal_order[grid$participant_row]
  grid <- grid[keep, , drop = FALSE]
  rownames(grid) <- NULL
  matrix_index <- cbind(grid$participant_row, grid$period_index)
  process_key <- paste(
    process$analysis_intervals$participant_row,
    process$analysis_intervals$visit_order,
    sep = "::"
  )
  grid_key <- paste(grid$participant_row, grid$period_index, sep = "::")
  interval_index <- match(grid_key, process_key)
  interval_available <- !is.na(interval_index)
  interval_start <- rep(NA_real_, nrow(grid))
  interval_end <- rep(NA_real_, nrow(grid))
  impairment_event <- rep(FALSE, nrow(grid))
  competing_death <- rep(FALSE, nrow(grid))
  interval_start[interval_available] <-
    process$analysis_intervals$interval_start_years[
      interval_index[interval_available]
    ]
  interval_end[interval_available] <-
    process$analysis_intervals$interval_end_years[
      interval_index[interval_available]
    ]
  impairment_event[interval_available] <-
    process$analysis_intervals$impairment_event[
      interval_index[interval_available]
    ]
  competing_death[interval_available] <-
    process$analysis_intervals$competing_death[
      interval_index[interval_available]
    ]
  scheduled_start <- ifelse(
    grid$period_index == 1L, 0,
    scheduled_time[cbind(grid$participant_row, 1L)]
  )
  scheduled_end <- scheduled_time[matrix_index]
  current_state <- state[matrix_index]
  known_alive <- ifelse(
    current_state == "competing_death", FALSE,
    ifelse(current_state == "unknown_or_lost", NA, TRUE)
  )
  output <- data.frame(
    ID = ids[grid$participant_row],
    marker = marker,
    cohort = "Cohort B-event",
    period_index = grid$period_index,
    scheduled_start_wave = ifelse(grid$period_index == 1L, 2015L, 2018L),
    scheduled_end_wave = visits[grid$period_index],
    nominal_period_start_years = ifelse(grid$period_index == 1L, 0, 3),
    nominal_period_end_years = ifelse(grid$period_index == 1L, 3, 5),
    scheduled_interval_start_years = scheduled_start,
    scheduled_interval_end_years = scheduled_end,
    state_time_years = state_time[matrix_index],
    wave_state = current_state,
    state_observed = current_state != "unknown_or_lost",
    known_alive_at_period_end = known_alive,
    tracking_status_available = !is.na(died[matrix_index]),
    cognition_score_available = cognition_valid[matrix_index],
    outcome_classification_available =
      classification_available[matrix_index],
    analysis_interval_available = interval_available,
    ascertainment_interval_start_years = interval_start,
    ascertainment_interval_end_years = interval_end,
    impairment_event = impairment_event,
    competing_death = competing_death,
    terminal_event = impairment_event | competing_death,
    exact_event_time_assigned = FALSE,
    midpoint_event_time_assigned = FALSE,
    first_observed_event_interval_spans_prior_scheduled_period =
      impairment_event & interval_start <
        ifelse(grid$period_index == 1L, 0, 3),
    landmark_protocol_harmonized_cognition =
      baseline_score[grid$participant_row],
    landmark_assessment_age = landmark_age[grid$participant_row],
    fixed_2011_education = landmark_education[grid$participant_row],
    baseline_research_defined_cognitive_impairment = FALSE,
    stringsAsFactors = FALSE
  )
  output <- .mi_attach_b_exposure(output, exposure_panel, marker)
  output$exposure_definition <-
    "two-wave 2011/12-2015 exposure window; TWA primary"
  output <- .mi_attach_covariates(
    output, covariate_panel, covariate_columns
  )
  output
}

.mi_continuous_qc <- function(data) {
  groups <- split(
    seq_len(nrow(data)),
    paste(data$cohort, data$marker, data$wave, sep = "\r")
  )
  output <- do.call(rbind, lapply(groups, function(i) {
    data.frame(
      cohort = data$cohort[i[1L]],
      marker = data$marker[i[1L]],
      wave = data$wave[i[1L]],
      participants_n = length(unique(data$ID[i])),
      observations_n = length(i),
      mean_analysis_time_years = mean(data$analysis_time_years[i]),
      min_analysis_time_years = min(data$analysis_time_years[i]),
      max_analysis_time_years = max(data$analysis_time_years[i]),
      stringsAsFactors = FALSE
    )
  }))
  rownames(output) <- NULL
  output
}

.mi_event_qc <- function(data) {
  groups <- split(
    seq_len(nrow(data)),
    paste(data$marker, data$period_index, data$wave_state, sep = "\r")
  )
  output <- do.call(rbind, lapply(groups, function(i) {
    data.frame(
      marker = data$marker[i[1L]],
      period_index = data$period_index[i[1L]],
      scheduled_end_wave = data$scheduled_end_wave[i[1L]],
      wave_state = data$wave_state[i[1L]],
      rows_n = length(i),
      cognition_score_available_n = sum(data$cognition_score_available[i]),
      analysis_interval_available_n = sum(data$analysis_interval_available[i]),
      impairment_events_n = sum(data$impairment_event[i]),
      competing_deaths_n = sum(data$competing_death[i]),
      stringsAsFactors = FALSE
    )
  }))
  rownames(output) <- NULL
  output
}

.mi_covariate_qc <- function(inputs) {
  rows <- list()
  index <- 0L
  for (input_name in names(inputs)) {
    data <- inputs[[input_name]]
    groups <- split(seq_len(nrow(data)), data$marker)
    for (marker in names(groups)) {
      i <- groups[[marker]]
      person_key <- paste(data$marker[i], data$ID[i], sep = "::")
      first <- i[!duplicated(person_key)]
      index <- index + 1L
      rows[[index]] <- data.frame(
        input = input_name,
        marker = marker,
        participants_n = length(first),
        covariate_panel_matched_n = sum(data$covariate_panel_matched[first]),
        covariates_complete_n = sum(data$covariates_complete[first]),
        mean_covariates_observed_n = mean(
          data$covariates_observed_n[first]
        ),
        covariates_required_n = unique(data$covariates_required_n[first]),
        stringsAsFactors = FALSE
      )
    }
  }
  output <- do.call(rbind, rows)
  rownames(output) <- NULL
  output
}

.mi_eligible_keys <- function(membership, column) {
  eligible <- .mi_logical(membership[[column]], column)
  eligible[is.na(eligible)] <- FALSE
  unique(paste(membership$marker[eligible], membership$ID[eligible], sep = "::"))
}

.mi_model_keys <- function(data) {
  unique(paste(data$marker, data$ID, sep = "::"))
}

.mi_no_rows_after_terminal <- function(event) {
  groups <- split(
    seq_len(nrow(event)), paste(event$marker, event$ID, sep = "::")
  )
  all(vapply(groups, function(i) {
    terminal <- event$period_index[i][event$terminal_event[i]]
    !length(terminal) || max(event$period_index[i]) == min(terminal)
  }, logical(1L)))
}

.mi_intermit_interval_valid <- function(event) {
  event_rows <- which(event$impairment_event & event$period_index == 2L)
  if (!length(event_rows)) return(TRUE)
  all(vapply(event_rows, function(i) {
    first <- which(
      event$ID == event$ID[i] & event$marker == event$marker[i] &
        event$period_index == 1L
    )
    if (!length(first)) return(FALSE)
    if (event$wave_state[first] == "observed_nonimpaired") {
      event$ascertainment_interval_start_years[i] ==
        event$state_time_years[first]
    } else {
      event$ascertainment_interval_start_years[i] == 0
    }
  }, logical(1L)))
}

#' Construct the three frozen in-memory model inputs.
#'
#' `baseline_marker_panel` must be the full 2011 result from
#' `derive_2011_baseline_marker_panel()`; `exposure_panel` is the selected
#' two-wave panel.  Supplying only the latter for Cohort A is prohibited.
construct_model_inputs <- function(
    final_cohorts,
    baseline_marker_panel,
    exposure_panel,
    cognition_panel,
    cognitive_outcome_panel,
    tracking_panel,
    covariate_panel,
    covariate_columns = .mi_default_covariates) {
  required_functions <- c(
    "construct_landmark_competing_followup",
    "classify_landmark_followup_state"
  )
  missing_functions <- required_functions[!vapply(
    required_functions, exists, logical(1L), mode = "function",
    inherits = TRUE
  )]
  if (length(missing_functions)) {
    stop(
      "Source followup_states.R first; missing functions: ",
      paste(missing_functions, collapse = ", "), ".", call. = FALSE
    )
  }
  if (!is.list(final_cohorts) ||
      !is.data.frame(final_cohorts$in_memory_membership)) {
    stop("`final_cohorts` must be a final cohort construction result.",
         call. = FALSE)
  }
  membership <- final_cohorts$in_memory_membership
  .mi_require_columns(
    membership,
    c(
      "ID", "marker", "cohort_a_eligible", "b_continuous_eligible",
      "b_event_eligible", "baseline_research_defined_cognitive_impairment",
      "has_valid_postlandmark_cognition"
    ),
    "final cohort membership"
  )
  membership$ID <- as.character(membership$ID)
  membership_key <- paste(membership$marker, membership$ID, sep = "::")
  if (anyNA(membership$ID) || any(!nzchar(membership$ID)) ||
      anyDuplicated(membership_key) ||
      any(!membership$marker %in% names(.mi_marker_specs))) {
    stop("Final cohort membership has invalid marker-person keys.",
         call. = FALSE)
  }
  .mi_assert_unique_id(baseline_marker_panel, "baseline_marker_panel")
  .mi_assert_unique_id(exposure_panel, "exposure_panel")
  .mi_assert_unique_id(covariate_panel, "covariate_panel")
  .mi_assert_long_key(cognition_panel, "cognition_panel")
  .mi_assert_long_key(cognitive_outcome_panel, "cognitive_outcome_panel")
  .mi_assert_long_key(tracking_panel, "tracking_panel")
  .mi_require_columns(
    cognition_panel,
    c(
      "ID", "wave", "interview_year", "interview_month",
      "interview_month_index", "date_valid",
      "protocol_harmonized_cognition", "protocol_score_available"
    ),
    "cognition_panel"
  )
  .mi_require_columns(
    cognitive_outcome_panel,
    c(
      "ID", "wave", "time_years", "assessment_age",
      "fixed_2011_education", "classification_available",
      "research_defined_cognitive_impairment"
    ),
    "cognitive_outcome_panel"
  )
  .mi_require_columns(
    tracking_panel,
    c("ID", "wave", "died", "interview_year", "interview_month"),
    "tracking_panel"
  )
  if (!is.character(covariate_columns) || anyNA(covariate_columns) ||
      any(!nzchar(covariate_columns)) || anyDuplicated(covariate_columns)) {
    stop("`covariate_columns` must contain unique nonblank names.",
         call. = FALSE)
  }
  .mi_require_columns(
    covariate_panel,
    unique(c("ID", "education_group", covariate_columns)),
    "covariate_panel"
  )
  .mi_require_columns(
    exposure_panel,
    unique(c(
      "ID", "exposure_interval_years",
      unname(unlist(lapply(.mi_marker_specs, function(x) x[names(x) != "pattern"])))
    )),
    "exposure_panel"
  )
  eligible_any <- rep(FALSE, nrow(membership))
  for (column in c(
    "cohort_a_eligible", "b_continuous_eligible", "b_event_eligible"
  )) {
    value <- .mi_logical(membership[[column]], column)
    eligible_any <- eligible_any | (!is.na(value) & value)
  }
  .mi_assert_cognition_death_chronology(
    membership$ID[eligible_any], cognition_panel, tracking_panel
  )

  a_rows <- lapply(names(.mi_marker_specs), function(marker) {
    .mi_build_continuous(
      membership, marker, "Cohort A", baseline_marker_panel,
      exposure_panel, cognition_panel, cognitive_outcome_panel,
      covariate_panel, covariate_columns
    )
  })
  b_rows <- lapply(names(.mi_marker_specs), function(marker) {
    .mi_build_continuous(
      membership, marker, "Cohort B-continuous", baseline_marker_panel,
      exposure_panel, cognition_panel, cognitive_outcome_panel,
      covariate_panel, covariate_columns
    )
  })
  event_rows <- lapply(names(.mi_marker_specs), function(marker) {
    .mi_build_event(
      membership, marker, exposure_panel, cognition_panel,
      cognitive_outcome_panel, tracking_panel, covariate_panel,
      covariate_columns
    )
  })
  cohort_a_long <- do.call(rbind, a_rows)
  b_continuous_long <- do.call(rbind, b_rows)
  b_event_person_period <- do.call(rbind, event_rows)
  rownames(cohort_a_long) <- rownames(b_continuous_long) <-
    rownames(b_event_person_period) <- NULL

  a_key <- paste(
    cohort_a_long$marker, cohort_a_long$ID, cohort_a_long$wave, sep = "::"
  )
  b_key <- paste(
    b_continuous_long$marker, b_continuous_long$ID,
    b_continuous_long$wave, sep = "::"
  )
  event_key <- paste(
    b_event_person_period$marker, b_event_person_period$ID,
    b_event_person_period$period_index, sep = "::"
  )
  a_counts <- table(paste(cohort_a_long$marker, cohort_a_long$ID, sep = "::"))
  b_counts <- table(paste(
    b_continuous_long$marker, b_continuous_long$ID, sep = "::"
  ))
  membership_impairment <- .mi_logical(
    membership$baseline_research_defined_cognitive_impairment,
    "membership baseline impairment"
  )
  b_membership <- .mi_logical(
    membership$b_continuous_eligible, "b_continuous_eligible"
  )
  expected_impaired_b_keys <- unique(paste(
    membership$marker[
      !is.na(b_membership) & b_membership &
        !is.na(membership_impairment) & membership_impairment
    ],
    membership$ID[
      !is.na(b_membership) & b_membership &
        !is.na(membership_impairment) & membership_impairment
    ],
    sep = "::"
  ))
  observed_impaired_b_keys <- unique(paste(
    b_continuous_long$marker[
      !is.na(b_continuous_long$landmark_research_defined_cognitive_impairment) &
        b_continuous_long$landmark_research_defined_cognitive_impairment
    ],
    b_continuous_long$ID[
      !is.na(b_continuous_long$landmark_research_defined_cognitive_impairment) &
        b_continuous_long$landmark_research_defined_cognitive_impairment
    ],
    sep = "::"
  ))
  checks <- c(
    cohort_a_keys_unique = !anyDuplicated(a_key),
    b_continuous_keys_unique = !anyDuplicated(b_key),
    b_event_period_keys_unique = !anyDuplicated(event_key),
    cohort_a_membership_coverage = setequal(
      .mi_eligible_keys(membership, "cohort_a_eligible"),
      .mi_model_keys(cohort_a_long)
    ),
    b_continuous_membership_coverage = setequal(
      .mi_eligible_keys(membership, "b_continuous_eligible"),
      .mi_model_keys(b_continuous_long)
    ),
    b_continuous_retains_landmark_impairment = setequal(
      expected_impaired_b_keys, observed_impaired_b_keys
    ),
    b_event_membership_coverage = setequal(
      .mi_eligible_keys(membership, "b_event_eligible"),
      .mi_model_keys(b_event_person_period)
    ),
    cohort_a_has_repeated_scores = all(a_counts >= 2L),
    b_continuous_has_repeated_scores = all(b_counts >= 2L),
    cohort_a_time_zero_is_2011 = all(
      cohort_a_long$analysis_time_years[cohort_a_long$wave == 2011L] == 0
    ),
    b_continuous_time_zero_is_2015 = all(
      b_continuous_long$analysis_time_years[
        b_continuous_long$wave == 2015L
      ] == 0
    ),
    continuous_scores_and_times_valid = all(
      cohort_a_long$analysis_observation_available &
        is.finite(cohort_a_long$protocol_harmonized_cognition) &
        is.finite(cohort_a_long$analysis_time_years)
    ) && all(
      b_continuous_long$analysis_observation_available &
        is.finite(b_continuous_long$protocol_harmonized_cognition) &
        is.finite(b_continuous_long$analysis_time_years)
    ),
    eligible_exposure_values_available = all(
      cohort_a_long$exposure_values_available
    ) && all(b_continuous_long$exposure_values_available) &&
      all(b_event_person_period$exposure_values_available),
    b_event_starts_nonimpaired = all(
      !b_event_person_period$baseline_research_defined_cognitive_impairment
    ),
    b_event_has_first_period_for_every_member = all(
      table(paste(
        b_event_person_period$marker[
          b_event_person_period$period_index == 1L
        ],
        b_event_person_period$ID[
          b_event_person_period$period_index == 1L
        ], sep = "::"
      )) == 1L
    ) && setequal(
      .mi_model_keys(b_event_person_period[
        b_event_person_period$period_index == 1L, , drop = FALSE
      ]),
      .mi_eligible_keys(membership, "b_event_eligible")
    ),
    event_and_death_mutually_exclusive = !any(
      b_event_person_period$impairment_event &
        b_event_person_period$competing_death
    ),
    no_rows_after_terminal_event = .mi_no_rows_after_terminal(
      b_event_person_period
    ),
    intermittent_event_interval_preserved = .mi_intermit_interval_valid(
      b_event_person_period
    ),
    no_midpoint_or_exact_event_time_invented = all(
      !b_event_person_period$midpoint_event_time_assigned &
        !b_event_person_period$exact_event_time_assigned
    ),
    covariate_availability_consistent = all(
      cohort_a_long$covariates_complete ==
        (cohort_a_long$covariates_observed_n ==
           cohort_a_long$covariates_required_n)
    ) && all(
      b_continuous_long$covariates_complete ==
        (b_continuous_long$covariates_observed_n ==
           b_continuous_long$covariates_required_n)
    ) && all(
      b_event_person_period$covariates_complete ==
        (b_event_person_period$covariates_observed_n ==
           b_event_person_period$covariates_required_n)
    )
  )
  invariants <- data.frame(
    invariant = names(checks), passed = unname(checks),
    stringsAsFactors = FALSE
  )
  if (any(!invariants$passed)) {
    stop("One or more model-input invariants failed.", call. = FALSE)
  }
  continuous_qc <- .mi_continuous_qc(rbind(
    cohort_a_long, b_continuous_long
  ))
  event_qc <- .mi_event_qc(b_event_person_period)
  covariate_qc <- .mi_covariate_qc(list(
    cohort_a_long = cohort_a_long,
    b_continuous_long = b_continuous_long,
    b_event_person_period = b_event_person_period
  ))
  aggregate_tables <- list(
    continuous_observation_qc = continuous_qc,
    event_state_qc = event_qc,
    covariate_availability_qc = covariate_qc,
    invariants = invariants
  )
  if (any(vapply(
    aggregate_tables,
    function(data) any(toupper(names(data)) == "ID"), logical(1L)
  ))) {
    stop("An aggregate model-input QC table contains an identifier column.",
         call. = FALSE)
  }
  output <- c(
    list(
      cohort_a_long = cohort_a_long,
      b_continuous_long = b_continuous_long,
      b_event_person_period = b_event_person_period
    ),
    aggregate_tables,
    list(
      analysis_scope = data.frame(
        participant_inputs_in_memory_only = TRUE,
        participant_rows_persisted = FALSE,
        models_fitted = FALSE,
        event_midpoints_assigned = FALSE,
        intermittent_2018_missingness_preserved = TRUE,
        stringsAsFactors = FALSE
      )
    )
  )
  class(output) <- c("charls_model_inputs", "list")
  output
}

# Synthetic integration tests.  No model is fitted and no row or ID is written
# or printed.
run_model_input_construction_self_tests <- function() {
  ids <- sprintf("%012d", seq_len(6L))
  markers <- names(.mi_marker_specs)
  membership <- do.call(rbind, lapply(markers, function(marker) {
    data.frame(
      ID = ids,
      marker = marker,
      cohort_a_eligible = if (marker == "CHG-WC") {
        c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE)
      } else {
        c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE)
      },
      b_continuous_eligible = if (marker == "CHG-WC") {
        c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE)
      } else {
        c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE)
      },
      b_event_eligible = if (marker == "CHG-WC") {
        c(FALSE, TRUE, TRUE, FALSE, TRUE, TRUE)
      } else {
        c(FALSE, TRUE, TRUE, FALSE, FALSE, FALSE)
      },
      baseline_research_defined_cognitive_impairment =
        c(TRUE, FALSE, FALSE, NA, FALSE, FALSE),
      has_valid_postlandmark_cognition =
        c(TRUE, FALSE, TRUE, FALSE, FALSE, TRUE),
      stringsAsFactors = FALSE
    )
  }))
  final_cohorts <- list(in_memory_membership = membership)
  baseline_marker <- data.frame(
    ID = ids,
    chg_wc_2011 = seq(10, 60, 10),
    chg_cvai_2011 = seq(100, 600, 100),
    stringsAsFactors = FALSE
  )
  exposure <- data.frame(
    ID = ids,
    exposure_interval_years = 4,
    stringsAsFactors = FALSE
  )
  for (stem in c("chg_wc", "chg_cvai")) {
    early <- baseline_marker[[paste0(stem, "_2011")]]
    late <- early + 4
    exposure[[paste0(stem, "_2011")]] <- early
    exposure[[paste0(stem, "_2015")]] <- late
    exposure[[paste0(stem, "_twa")]] <- (early + late) / 2
    exposure[[paste0(stem, "_cumulative")]] <-
      exposure[[paste0(stem, "_twa")]] * 4
    exposure[[paste0(stem, "_annual_change")]] <- 1
    exposure[[paste0(stem, "_pattern")]] <- "low-high"
  }

  cognition <- expand.grid(
    ID = ids, wave = c(2011L, 2013L, 2015L, 2018L, 2020L),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  cognition$protocol_harmonized_cognition <- NA_real_
  observed <- rbind(
    cbind(c(1L, 2L, 3L), 2011L),
    cbind(1L, 2013L),
    cbind(c(1L, 2L, 3L, 5L, 6L), 2015L),
    cbind(c(1L, 6L), 2018L),
    cbind(c(1L, 3L), 2020L)
  )
  for (i in seq_len(nrow(observed))) {
    row <- cognition$ID == ids[observed[i, 1L]] &
      cognition$wave == observed[i, 2L]
    cognition$protocol_harmonized_cognition[row] <- 12
  }
  cognition$protocol_score_available <-
    is.finite(cognition$protocol_harmonized_cognition)
  cognition$date_valid <- TRUE
  cognition$interview_year <- cognition$wave
  cognition$interview_month <- 7
  cognition$interview_month_index <- cognition$wave * 12 + 6
  cognition$proxy_excluded <- FALSE
  cognition$proxy_status_known <- TRUE

  outcome <- cognition[cognition$wave %in% c(2015L, 2018L, 2020L),
                       c("ID", "wave"), drop = FALSE]
  outcome$time_years <- outcome$wave - 2015
  outcome$assessment_age <- 65 + outcome$time_years
  outcome$fixed_2011_education <- "primary"
  outcome$research_defined_cognitive_impairment <- NA
  set_status <- function(person, wave, status) {
    row <- outcome$ID == ids[person] & outcome$wave == wave
    outcome$research_defined_cognitive_impairment[row] <<- status
  }
  set_status(1L, 2015L, TRUE)
  set_status(2L, 2015L, FALSE)
  set_status(3L, 2015L, FALSE)
  set_status(5L, 2015L, FALSE)
  set_status(6L, 2015L, FALSE)
  set_status(1L, 2018L, FALSE)
  set_status(3L, 2020L, TRUE)
  outcome$classification_available <-
    !is.na(outcome$research_defined_cognitive_impairment)

  tracking <- expand.grid(
    ID = ids, wave = c(2015L, 2018L, 2020L),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  tracking$died <- FALSE
  tracking$died[tracking$ID == ids[2L] & tracking$wave == 2018L] <- TRUE
  tracking$died[tracking$ID == ids[2L] & tracking$wave == 2020L] <- NA
  tracking$interview_year <- tracking$wave
  tracking$interview_month <- 7

  covariate <- data.frame(
    ID = ids,
    age_2011 = 60:65,
    sex = factor(rep(c("male", "female"), 3L)),
    education_group = rep("primary", 6L),
    urban_residence = factor(rep(c("urban", "rural"), 3L)),
    marital_status = "spouse_present",
    partnered = TRUE,
    smoking = factor(rep(c("never", "current"), 3L)),
    alcohol = factor(rep(c("current", "never"), 3L)),
    cesd10 = c(3, 4, NA, 6, 7, 8),
    adl_any_limitation = FALSE,
    hypertension = FALSE,
    diabetes = FALSE,
    heart_problems = FALSE,
    stroke = FALSE,
    memory_related_disease = FALSE,
    stringsAsFactors = FALSE
  )
  result <- construct_model_inputs(
    final_cohorts, baseline_marker, exposure, cognition, outcome,
    tracking, covariate
  )
  a <- result$cohort_a_long
  b <- result$b_continuous_long
  event <- result$b_event_person_period
  intermittent <- event[
    event$marker == "CHG-WC" & event$ID == ids[3L] &
      event$period_index == 2L, , drop = FALSE
  ]
  death <- event[
    event$marker == "CHG-WC" & event$ID == ids[2L], , drop = FALSE
  ]
  no_future <- event[
    event$marker == "CHG-WC" & event$ID == ids[5L], , drop = FALSE
  ]
  unclassifiable <- event[
    event$marker == "CHG-WC" & event$ID == ids[6L] &
      event$period_index == 1L, , drop = FALSE
  ]
  stopifnot(
    inherits(result, "charls_model_inputs"),
    all(result$invariants$passed),
    nrow(a[a$marker == "CHG-WC" & a$ID == ids[1L], ]) == 5L,
    any(
      b$marker == "CHG-WC" & b$ID == ids[1L] &
        b$landmark_research_defined_cognitive_impairment %in% TRUE
    ),
    nrow(intermittent) == 1L,
    intermittent$impairment_event,
    intermittent$nominal_period_start_years == 3,
    intermittent$ascertainment_interval_start_years == 0,
    intermittent$ascertainment_interval_end_years == 5,
    intermittent$first_observed_event_interval_spans_prior_scheduled_period,
    nrow(death) == 1L,
    death$competing_death,
    all(no_future$wave_state == "alive_cognition_unobserved"),
    !any(no_future$cognition_score_available),
    nrow(unclassifiable) == 1L,
    unclassifiable$wave_state ==
      "alive_score_observed_outcome_unclassifiable",
    unclassifiable$cognition_score_available,
    !unclassifiable$outcome_classification_available,
    all(!event$midpoint_event_time_assigned),
    all(!event$exact_event_time_assigned),
    any(!a$covariates_complete),
    !any(vapply(
      result[c(
        "continuous_observation_qc", "event_state_qc",
        "covariate_availability_qc", "invariants", "analysis_scope"
      )],
      function(x) any(toupper(names(x)) == "ID"), logical(1L)
    )),
    identical(result$analysis_scope$models_fitted, FALSE),
    identical(result$analysis_scope$participant_rows_persisted, FALSE)
  )

  missing_a <- baseline_marker[baseline_marker$ID != ids[1L], , drop = FALSE]
  missing_a_error <- try(
    construct_model_inputs(
      final_cohorts, missing_a, exposure, cognition, outcome,
      tracking, covariate
    ),
    silent = TRUE
  )
  bad_tracking <- tracking
  bad_tracking$died[
    bad_tracking$ID == ids[2L] & bad_tracking$wave == 2020L
  ] <- FALSE
  postdeath_error <- try(
    construct_model_inputs(
      final_cohorts, baseline_marker, exposure, cognition, outcome,
      bad_tracking, covariate
    ),
    silent = TRUE
  )
  nonmonotone_cognition <- cognition
  nonmonotone_row <- nonmonotone_cognition$ID == ids[1L] &
    nonmonotone_cognition$wave == 2020L
  prior_row <- nonmonotone_cognition$ID == ids[1L] &
    nonmonotone_cognition$wave == 2018L
  nonmonotone_cognition$interview_month_index[nonmonotone_row] <-
    nonmonotone_cognition$interview_month_index[prior_row]
  nonmonotone_error <- try(
    construct_model_inputs(
      final_cohorts, baseline_marker, exposure, nonmonotone_cognition,
      outcome, tracking, covariate
    ),
    silent = TRUE
  )
  continuous_postdeath_cognition <- cognition
  continuous_postdeath_cognition$protocol_harmonized_cognition[
    continuous_postdeath_cognition$ID == ids[1L] &
      continuous_postdeath_cognition$wave == 2018L
  ] <- NA_real_
  continuous_postdeath_cognition$protocol_score_available[
    continuous_postdeath_cognition$ID == ids[1L] &
      continuous_postdeath_cognition$wave == 2018L
  ] <- FALSE
  continuous_postdeath_tracking <- tracking
  continuous_postdeath_tracking$died[
    continuous_postdeath_tracking$ID == ids[1L] &
      continuous_postdeath_tracking$wave == 2018L
  ] <- TRUE
  continuous_postdeath_tracking$died[
    continuous_postdeath_tracking$ID == ids[1L] &
      continuous_postdeath_tracking$wave == 2020L
  ] <- NA
  continuous_postdeath_error <- try(
    construct_model_inputs(
      final_cohorts, baseline_marker, exposure,
      continuous_postdeath_cognition, outcome,
      continuous_postdeath_tracking, covariate
    ),
    silent = TRUE
  )
  mismatched_education <- covariate
  mismatched_education$education_group[
    mismatched_education$ID == ids[2L]
  ] <- "middle_or_above"
  mismatched_education_error <- try(
    construct_model_inputs(
      final_cohorts, baseline_marker, exposure, cognition, outcome,
      tracking, mismatched_education
    ),
    silent = TRUE
  )
  invalid_event_baseline <- cognition
  invalid_event_baseline$protocol_harmonized_cognition[
    invalid_event_baseline$ID == ids[5L] &
      invalid_event_baseline$wave == 2015L
  ] <- 99
  invalid_event_baseline_error <- try(
    construct_model_inputs(
      final_cohorts, baseline_marker, exposure, invalid_event_baseline,
      outcome, tracking, covariate
    ),
    silent = TRUE
  )
  mismatched_classification <- outcome
  mismatched_classification$research_defined_cognitive_impairment[
    mismatched_classification$ID == ids[6L] &
      mismatched_classification$wave == 2018L
  ] <- FALSE
  mismatched_classification_error <- try(
    construct_model_inputs(
      final_cohorts, baseline_marker, exposure, cognition,
      mismatched_classification, tracking, covariate
    ),
    silent = TRUE
  )
  stopifnot(
    inherits(missing_a_error, "try-error"),
    inherits(postdeath_error, "try-error"),
    inherits(nonmonotone_error, "try-error"),
    inherits(continuous_postdeath_error, "try-error"),
    inherits(mismatched_education_error, "try-error"),
    inherits(invalid_event_baseline_error, "try-error"),
    inherits(mismatched_classification_error, "try-error")
  )
  invisible(TRUE)
}
