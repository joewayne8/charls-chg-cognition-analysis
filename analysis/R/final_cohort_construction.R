# Pure, in-memory construction of the locked final CHARLS cohorts.
#
# This module performs no file I/O and never prints participant identifiers or
# participant rows.  The returned `in_memory_membership` table is intended only
# for downstream in-memory joins.  Every other returned table is aggregate.
# Cohort A is derived from the full standardized 2011 blood-anchor source; it is
# never reconstructed from the selected 2011/12-2015 two-wave blood panel.

.fc_require_columns <- function(data, columns, label) {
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

.fc_require_functions <- function(functions) {
  missing <- functions[!vapply(
    functions, exists, logical(1L), mode = "function", inherits = TRUE
  )]
  if (length(missing)) {
    stop(
      "Source the exposure and follow-up modules first; missing functions: ",
      paste(missing, collapse = ", "), ".", call. = FALSE
    )
  }
  invisible(TRUE)
}

.fc_numeric <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  output <- suppressWarnings(as.numeric(x))
  output[!is.finite(output)] <- NA_real_
  output
}

.fc_logical <- function(x, label) {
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

.fc_assert_unique_id <- function(data, label) {
  .fc_require_columns(data, "ID", label)
  id <- as.character(data$ID)
  if (anyNA(id) || any(!nzchar(id)) || anyDuplicated(id)) {
    stop("`", label, "` must have complete unique IDs.", call. = FALSE)
  }
  invisible(TRUE)
}

.fc_assert_long_key <- function(data, label) {
  .fc_require_columns(data, c("ID", "wave"), label)
  id <- as.character(data$ID)
  wave <- .fc_numeric(data$wave)
  key <- paste(wave, id, sep = "::")
  if (anyNA(id) || any(!nzchar(id)) || anyNA(wave) || anyDuplicated(key)) {
    stop("`", label, "` must have complete unique wave-person keys.",
         call. = FALSE)
  }
  invisible(TRUE)
}

.fc_constant <- function(constants, name, default) {
  value <- constants[[name]]
  if (is.null(value)) default else value
}

.fc_month_index <- function(year, month) {
  year <- .fc_numeric(year)
  month <- .fc_numeric(month)
  valid <- !is.na(year) & !is.na(month) & month %in% 1:12
  output <- rep(NA_real_, length(year))
  output[valid] <- year[valid] * 12 + month[valid] - 1
  output
}

.fc_same_numeric <- function(
    x, y, tolerance = 1e-10, allowed_selected_missing = FALSE) {
  x <- .fc_numeric(x)
  y <- .fc_numeric(y)
  if (length(allowed_selected_missing) == 1L) {
    allowed_selected_missing <- rep(
      as.logical(allowed_selected_missing), length(x)
    )
  }
  if (length(allowed_selected_missing) != length(x) ||
      anyNA(allowed_selected_missing)) {
    stop("`allowed_selected_missing` has incompatible values.",
         call. = FALSE)
  }
  # The two-wave panel may deliberately set a valid 2011 CVAI value to
  # missing after detecting cross-wave sex discordance. That selected-panel
  # restriction must not redefine Cohort A. Every value retained in the
  # selected panel must nevertheless reproduce the full 2011 derivation.
  compatible <-
    (is.na(x) & is.na(y)) |
    (!is.na(x) & !is.na(y) & abs(x - y) <= tolerance) |
    (!is.na(x) & is.na(y) & allowed_selected_missing)
  all(compatible)
}

#' Derive the exact 2011 baseline markers from the standardized source.
#'
#' `standardized_2011_exposure` is the `wave2011` frame returned by
#' `.ep_read_exposure_sources()`.  The helper deliberately reuses
#' `.ep_derive_visit()` so fasting, anthropometric cleaning, CHG, WC, CVAI and
#' marker formulas cannot drift from the released exposure builder.
derive_2011_baseline_marker_panel <- function(
    standardized_2011_exposure,
    constants = get0(
      "analysis_constants", inherits = TRUE, ifnotfound = list()
    )) {
  .fc_require_functions(c(
    ".ep_normalize_sex", ".ep_completed_age", ".ep_numeric",
    ".ep_first_finite", ".ep_suffix_wave", ".ep_derive_visit"
  ))
  required <- c(
    "ID", "tc_mg_dl", "hdl_mg_dl", "glucose_mg_dl", "tg_mg_dl",
    "fasting", "waist_cm", "height_cm", "weight_kg", "sex",
    "birth_year", "birth_month", "age_reported", "interview_year",
    "interview_month"
  )
  .fc_require_columns(
    standardized_2011_exposure, required, "standardized_2011_exposure"
  )
  .fc_assert_unique_id(
    standardized_2011_exposure, "standardized_2011_exposure"
  )

  sex <- .ep_normalize_sex(standardized_2011_exposure$sex)
  age_derived <- .ep_completed_age(
    standardized_2011_exposure$birth_year,
    standardized_2011_exposure$birth_month,
    standardized_2011_exposure$interview_year,
    standardized_2011_exposure$interview_month
  )
  age_reported <- .ep_numeric(standardized_2011_exposure$age_reported)
  age_reported[
    !is.finite(age_reported) | age_reported < 0 | age_reported > 120
  ] <- NA_real_
  age <- .ep_first_finite(age_reported, age_derived)
  suffixed <- .ep_suffix_wave(standardized_2011_exposure, "2011")
  derived <- .ep_derive_visit(
    panel = suffixed,
    wave = "2011",
    analysis_sex = sex,
    sex_discordant = rep(FALSE, nrow(suffixed)),
    age_raw = age,
    age_fixed = age,
    fasting_yes_code = .fc_constant(constants, "fasting_yes_code", 1),
    fasting_no_code = .fc_constant(constants, "fasting_no_code", 2),
    tg_top_code_mg_dl = .fc_constant(
      constants, "tg_2015_top_code_mg_dl", 500
    ),
    anthropometric_invalid_codes = .fc_constant(
      constants, "anthropometric_invalid_codes", c(993, 999)
    ),
    height_max_cm = .fc_constant(constants, "height_max_cm", 210),
    weight_max_kg = .fc_constant(constants, "weight_max_kg", 150)
  )
  month_index <- .fc_month_index(
    standardized_2011_exposure$interview_year,
    standardized_2011_exposure$interview_month
  )
  output <- data.frame(
    ID = as.character(standardized_2011_exposure$ID),
    blood_anchor_record = TRUE,
    interview_year_2011 = .fc_numeric(
      standardized_2011_exposure$interview_year
    ),
    interview_month_2011 = .fc_numeric(
      standardized_2011_exposure$interview_month
    ),
    interview_month_index_2011 = month_index,
    baseline_age_2011 = age,
    baseline_age_valid = is.finite(age) & age >= 0 & age <= 120,
    baseline_sex = sex,
    fasting_yes_2011 = derived$fasting_yes,
    chg_2011 = derived$chg,
    wc_2011 = derived$wc,
    cvai_2011 = derived$cvai,
    chg_wc_2011 = derived$chg_wc,
    chg_cvai_2011 = derived$chg_cvai,
    chg_wc_missing_reason_2011 = derived$chg_wc_missing_reason,
    chg_cvai_missing_reason_2011 = derived$chg_cvai_missing_reason,
    stringsAsFactors = FALSE
  )
  .fc_assert_unique_id(output, "2011 baseline marker panel")
  class(output) <- unique(c("charls_2011_baseline_marker_panel", class(output)))
  output
}

.fc_cognition_wide <- function(base_ids, cognition_panel) {
  .fc_require_columns(
    cognition_panel,
    c(
      "ID", "wave", "protocol_harmonized_cognition",
      "protocol_score_available", "date_valid", "interview_month_index"
    ),
    "cognition_panel"
  )
  .fc_assert_long_key(cognition_panel, "cognition_panel")
  output <- data.frame(ID = base_ids, stringsAsFactors = FALSE)
  for (wave in c(2011L, 2013L, 2015L, 2018L, 2020L)) {
    source <- cognition_panel[cognition_panel$wave == wave, , drop = FALSE]
    index <- match(base_ids, as.character(source$ID))
    score <- .fc_numeric(source$protocol_harmonized_cognition[index])
    available <- .fc_logical(
      source$protocol_score_available[index],
      paste0("protocol_score_available_", wave)
    )
    date_valid <- .fc_logical(
      source$date_valid[index], paste0("date_valid_", wave)
    )
    month <- .fc_numeric(source$interview_month_index[index])
    valid <- !is.na(available) & available & !is.na(date_valid) &
      date_valid & is.finite(score) & score >= 0 & score <= 21 &
      is.finite(month)
    output[[paste0("score_", wave)]] <- score
    output[[paste0("score_valid_", wave)]] <- valid
    output[[paste0("cognition_month_", wave)]] <- month
  }
  output
}

.fc_tracking_wide <- function(base_ids, tracking_panel) {
  .fc_require_columns(
    tracking_panel,
    c("ID", "wave", "died", "interview_year", "interview_month"),
    "tracking_panel"
  )
  .fc_assert_long_key(tracking_panel, "tracking_panel")
  output <- data.frame(ID = base_ids, stringsAsFactors = FALSE)
  for (wave in c(2015L, 2018L, 2020L)) {
    source <- tracking_panel[tracking_panel$wave == wave, , drop = FALSE]
    index <- match(base_ids, as.character(source$ID))
    output[[paste0("died_", wave)]] <- .fc_logical(
      source$died[index], paste0("died_", wave)
    )
    output[[paste0("tracking_month_", wave)]] <- .fc_month_index(
      source$interview_year[index], source$interview_month[index]
    )
  }
  output
}

.fc_outcome_wide <- function(base_ids, cognitive_outcome_panel) {
  required <- c(
    "ID", "wave", "time_years", "assessment_age",
    "fixed_2011_education", "classification_available",
    "research_defined_cognitive_impairment"
  )
  .fc_require_columns(cognitive_outcome_panel, required, "cognitive_outcome_panel")
  .fc_assert_long_key(cognitive_outcome_panel, "cognitive_outcome_panel")
  output <- data.frame(ID = base_ids, stringsAsFactors = FALSE)
  for (wave in c(2015L, 2018L, 2020L)) {
    source <- cognitive_outcome_panel[
      cognitive_outcome_panel$wave == wave, , drop = FALSE
    ]
    index <- match(base_ids, as.character(source$ID))
    impairment <- .fc_logical(
      source$research_defined_cognitive_impairment[index],
      paste0("research_defined_cognitive_impairment_", wave)
    )
    classification <- .fc_logical(
      source$classification_available[index],
      paste0("classification_available_", wave)
    )
    classification[is.na(classification)] <- FALSE
    if (any(classification != !is.na(impairment))) {
      stop(
        "Classification-availability and impairment fields disagree in wave ",
        wave, ".", call. = FALSE
      )
    }
    output[[paste0("impairment_", wave)]] <- impairment
    output[[paste0("classification_", wave)]] <- classification
    output[[paste0("assessment_age_", wave)]] <-
      .fc_numeric(source$assessment_age[index])
    output[[paste0("education_", wave)]] <-
      as.character(source$fixed_2011_education[index])
    output[[paste0("outcome_time_", wave)]] <-
      .fc_numeric(source$time_years[index])
  }
  output
}

.fc_assert_cognition_death_chronology <- function(cognition, tracking) {
  waves <- c(2015L, 2018L, 2020L)
  death_seen_before <- rep(FALSE, nrow(cognition))
  for (wave in waves) {
    score <- cognition[[paste0("score_valid_", wave)]]
    died <- tracking[[paste0("died_", wave)]]
    known_alive <- !is.na(died) & !died
    same_wave <- score & !is.na(died) & died
    after_prior_death <- score & death_seen_before
    alive_after_prior_death <- known_alive & death_seen_before
    if (any(same_wave)) {
      stop(
        "A valid cognitive score co-occurs with death in wave ", wave, ".",
        call. = FALSE
      )
    }
    if (any(after_prior_death)) {
      stop(
        "A valid cognitive score occurs after an earlier recorded death.",
        call. = FALSE
      )
    }
    if (any(alive_after_prior_death)) {
      stop(
        "A participant is recorded alive after an earlier recorded death.",
        call. = FALSE
      )
    }
    death_seen_before <- death_seen_before | (!is.na(died) & died)
  }
  invisible(TRUE)
}

.fc_cumulative_flow <- function(cohort, marker, stages, labels) {
  if (!length(stages) || is.null(names(stages)) ||
      any(!names(stages) %in% names(labels))) {
    stop("Flow stages and labels are incompatible.", call. = FALSE)
  }
  masks <- lapply(stages, function(x) {
    x <- as.logical(x)
    x[is.na(x)] <- FALSE
    x
  })
  lengths <- vapply(masks, length, integer(1L))
  if (length(unique(lengths)) != 1L) {
    stop("Flow-stage masks have unequal lengths.", call. = FALSE)
  }
  remaining <- vapply(masks, sum, integer(1L))
  starting <- c(lengths[1L], head(remaining, -1L))
  excluded <- starting - remaining
  if (any(excluded < 0L)) {
    stop("Flow stages are not cumulative.", call. = FALSE)
  }
  data.frame(
    cohort = cohort,
    marker = marker,
    stage_code = names(stages),
    stage = unname(labels[names(stages)]),
    denominator_n = unname(lengths[1L]),
    starting_n = unname(starting),
    excluded_at_stage_n = unname(excluded),
    remaining_n = unname(remaining),
    cumulative_excluded_n = unname(lengths[1L] - remaining),
    reconciles = unname(starting - excluded == remaining),
    stringsAsFactors = FALSE
  )
}

.fc_marker_qc <- function(baseline_marker_panel) {
  do.call(rbind, lapply(c("CHG-WC", "CHG-CVAI"), function(marker) {
    column <- if (marker == "CHG-WC") "chg_wc_2011" else "chg_cvai_2011"
    data.frame(
      marker = marker,
      source_records_n = nrow(baseline_marker_panel),
      valid_baseline_marker_n = sum(
        is.finite(.fc_numeric(baseline_marker_panel[[column]]))
      ),
      baseline_age_valid_n = sum(baseline_marker_panel$baseline_age_valid),
      baseline_age_45_plus_n = sum(
        baseline_marker_panel$baseline_age_valid &
          baseline_marker_panel$baseline_age_2011 >= 45
      ),
      stringsAsFactors = FALSE
    )
  }))
}

.fc_event_aggregate <- function(marker, rows, cognition, outcome, tracking) {
  denominator <- sum(rows)
  if (!denominator) {
    return(list(
      state_qc = data.frame(
        marker = marker, domain = "final_status", visit_label = NA_character_,
        status = "empty_risk_set", n = 0L, risk_set_n = 0L,
        stringsAsFactors = FALSE
      ),
      interval_qc = data.frame(
        marker = character(), visit_label = character(), state = character(),
        interval_n = integer(), mean_interval_width_years = numeric(),
        min_interval_width_years = numeric(),
        max_interval_width_years = numeric(), risk_set_n = integer(),
        stringsAsFactors = FALSE
      )
    ))
  }
  index <- which(rows)
  impairment <- cbind(
    `2018` = outcome$impairment_2018[index],
    `2020` = outcome$impairment_2020[index]
  )
  died <- cbind(
    `2018` = tracking$died_2018[index],
    `2020` = tracking$died_2020[index]
  )
  baseline_month <- cognition$cognition_month_2015[index]
  cognition_observed <- cbind(
    `2018` = cognition$score_valid_2018[index],
    `2020` = cognition$score_valid_2020[index]
  )
  cognition_time <- cbind(
    `2018` =
      (cognition$cognition_month_2018[index] - baseline_month) / 12,
    `2020` =
      (cognition$cognition_month_2020[index] - baseline_month) / 12
  )
  tracking_time <- cbind(
    `2018` = (tracking$tracking_month_2018[index] - baseline_month) / 12,
    `2020` = (tracking$tracking_month_2020[index] - baseline_month) / 12
  )
  outcome_time <- cbind(
    `2018` = outcome$outcome_time_2018[index],
    `2020` = outcome$outcome_time_2020[index]
  )
  followup_time <- matrix(
    NA_real_, nrow = denominator, ncol = 2L,
    dimnames = list(NULL, c("2018", "2020"))
  )
  for (column in seq_len(2L)) {
    classified <- !is.na(impairment[, column])
    if (any(classified & !is.finite(outcome_time[, column]))) {
      stop("A classified cognitive outcome lacks valid follow-up time.",
           call. = FALSE)
    }
    followup_time[classified, column] <- outcome_time[classified, column]
    observed_unclassifiable <- cognition_observed[, column] & !classified
    if (any(
      observed_unclassifiable & !is.finite(cognition_time[, column])
    )) {
      stop(
        "An observed but unclassifiable cognitive outcome lacks valid ",
        "follow-up time.", call. = FALSE
      )
    }
    followup_time[observed_unclassifiable, column] <-
      cognition_time[observed_unclassifiable, column]
    tracking_state <- !cognition_observed[, column] & !classified &
      !is.na(died[, column])
    if (any(tracking_state & !is.finite(tracking_time[, column]))) {
      stop("A known alive/death state lacks a valid tracking month.",
           call. = FALSE)
    }
    followup_time[tracking_state, column] <- tracking_time[tracking_state, column]
  }
  process <- construct_landmark_competing_followup(
    baseline_impairment = rep(FALSE, denominator),
    followup_impairment = impairment,
    died = died,
    followup_time_years = followup_time,
    visit_labels = c("2018", "2020"),
    followup_cognition_observed = cognition_observed
  )

  final_counts <- as.data.frame(
    table(process$participant$final_followup_status, useNA = "ifany"),
    stringsAsFactors = FALSE
  )
  names(final_counts) <- c("status", "n")
  final_counts$status[is.na(final_counts$status)] <- "missing_final_status"
  state_qc <- data.frame(
    marker = marker,
    domain = "final_status",
    visit_label = NA_character_,
    status = as.character(final_counts$status),
    n = as.integer(final_counts$n),
    risk_set_n = denominator,
    stringsAsFactors = FALSE
  )
  if (nrow(process$process_wave)) {
    wave_counts <- as.data.frame(
      table(
        process$process_wave$visit_label,
        process$process_wave$state,
        useNA = "no"
      ),
      stringsAsFactors = FALSE
    )
    names(wave_counts) <- c("visit_label", "status", "n")
    wave_counts <- wave_counts[wave_counts$n > 0L, , drop = FALSE]
    state_qc <- rbind(
      state_qc,
      data.frame(
        marker = marker,
        domain = "wave_state",
        visit_label = as.character(wave_counts$visit_label),
        status = as.character(wave_counts$status),
        n = as.integer(wave_counts$n),
        risk_set_n = denominator,
        stringsAsFactors = FALSE
      )
    )
  }

  intervals <- process$analysis_intervals
  if (!nrow(intervals)) {
    interval_qc <- data.frame(
      marker = character(), visit_label = character(), state = character(),
      interval_n = integer(), mean_interval_width_years = numeric(),
      min_interval_width_years = numeric(),
      max_interval_width_years = numeric(), risk_set_n = integer(),
      stringsAsFactors = FALSE
    )
  } else {
    intervals$width <-
      intervals$interval_end_years - intervals$interval_start_years
    split_rows <- split(
      seq_len(nrow(intervals)),
      paste(intervals$visit_label, intervals$state, sep = "\r")
    )
    interval_qc <- do.call(rbind, lapply(split_rows, function(i) {
      data.frame(
        marker = marker,
        visit_label = intervals$visit_label[i[1L]],
        state = intervals$state[i[1L]],
        interval_n = length(i),
        mean_interval_width_years = mean(intervals$width[i]),
        min_interval_width_years = min(intervals$width[i]),
        max_interval_width_years = max(intervals$width[i]),
        risk_set_n = denominator,
        stringsAsFactors = FALSE
      )
    }))
    rownames(interval_qc) <- NULL
  }
  list(state_qc = state_qc, interval_qc = interval_qc)
}

.fc_continuous_qc <- function(marker, cohort, eligible, cognition) {
  waves <- if (cohort == "Cohort A") {
    c(2011L, 2013L, 2015L, 2018L, 2020L)
  } else {
    c(2015L, 2018L, 2020L)
  }
  valid <- sapply(waves, function(wave) {
    cognition[[paste0("score_valid_", wave)]]
  })
  if (is.null(dim(valid))) valid <- matrix(valid, ncol = length(waves))
  if (cohort == "Cohort A") {
    baseline <- cognition$cognition_month_2011
    for (j in which(waves != 2011L)) {
      valid[, j] <- valid[, j] &
        cognition[[paste0("cognition_month_", waves[j])]] > baseline
    }
  } else {
    baseline <- cognition$cognition_month_2015
    for (j in which(waves != 2015L)) {
      valid[, j] <- valid[, j] &
        cognition[[paste0("cognition_month_", waves[j])]] > baseline
    }
  }
  valid[is.na(valid)] <- FALSE
  wave_qc <- data.frame(
    cohort = cohort,
    marker = marker,
    wave = waves,
    eligible_participants_n = sum(eligible),
    valid_observations_n = vapply(
      seq_along(waves), function(j) sum(eligible & valid[, j]), integer(1L)
    ),
    stringsAsFactors = FALSE
  )
  count <- rowSums(valid)
  distribution <- as.data.frame(
    table(count[eligible], useNA = "no"), stringsAsFactors = FALSE
  )
  names(distribution) <- c("valid_observations_per_participant", "n")
  distribution$valid_observations_per_participant <- as.integer(
    as.character(distribution$valid_observations_per_participant)
  )
  distribution <- data.frame(
    cohort = cohort,
    marker = marker,
    eligible_participants_n = sum(eligible),
    distribution,
    stringsAsFactors = FALSE
  )
  list(wave_qc = wave_qc, count_qc = distribution)
}

#' Construct marker-specific final Cohort A, B-continuous and B-event sets.
#'
#' No participant data are written or printed.  `in_memory_membership` carries
#' only IDs and eligibility/process flags so downstream modelling can join to
#' the existing exposure/outcome panels without redefining a risk set.
construct_final_cohorts <- function(
    standardized_2011_exposure,
    exposure_panel,
    cognition_panel,
    tracking_panel,
    covariate_panel,
    cognitive_outcome_panel,
    constants = get0(
      "analysis_constants", inherits = TRUE, ifnotfound = list()
    )) {
  .fc_require_functions(c(
    "fork_b_landmark_populations",
    "construct_landmark_competing_followup"
  ))
  baseline <- derive_2011_baseline_marker_panel(
    standardized_2011_exposure, constants
  )
  base_ids <- baseline$ID
  .fc_assert_unique_id(exposure_panel, "exposure_panel")
  orphan_exposure_ids <- setdiff(as.character(exposure_panel$ID), base_ids)
  if (length(orphan_exposure_ids)) {
    stop(
      "The two-wave exposure panel contains IDs outside the full 2011 ",
      "blood-anchor source.", call. = FALSE
    )
  }
  .fc_assert_unique_id(covariate_panel, "covariate_panel")
  .fc_require_columns(
    covariate_panel, c("ID", "memory_related_disease"), "covariate_panel"
  )
  marker_specs <- list(
    `CHG-WC` = c(
      early = "chg_wc_2011", late = "chg_wc_2015",
      twa = "chg_wc_twa", cumulative = "chg_wc_cumulative",
      annual = "chg_wc_annual_change"
    ),
    `CHG-CVAI` = c(
      early = "chg_cvai_2011", late = "chg_cvai_2015",
      twa = "chg_cvai_twa", cumulative = "chg_cvai_cumulative",
      annual = "chg_cvai_annual_change"
    )
  )
  exposure_required <- unique(c(
    "ID", "exposure_interval_years", "sex_discordant",
    unname(unlist(marker_specs))
  ))
  .fc_require_columns(exposure_panel, exposure_required, "exposure_panel")

  cognition <- .fc_cognition_wide(base_ids, cognition_panel)
  tracking <- .fc_tracking_wide(base_ids, tracking_panel)
  outcome <- .fc_outcome_wide(base_ids, cognitive_outcome_panel)
  .fc_assert_cognition_death_chronology(cognition, tracking)
  for (wave in c(2015L, 2018L, 2020L)) {
    classified <- outcome[[paste0("classification_", wave)]]
    score_valid <- cognition[[paste0("score_valid_", wave)]]
    if (any(classified & !score_valid)) {
      stop(
        "A cognitive impairment classification lacks a valid direct score ",
        "and interview month in wave ", wave, ".", call. = FALSE
      )
    }
  }
  covariate_index <- match(base_ids, as.character(covariate_panel$ID))
  memory_disease <- .fc_logical(
    covariate_panel$memory_related_disease[covariate_index],
    "memory_related_disease"
  )
  memory_explicit_yes <- !is.na(memory_disease) & memory_disease
  memory_indeterminate <- is.na(memory_disease)

  exposure_index <- match(base_ids, as.character(exposure_panel$ID))
  linked_2015_blood <- !is.na(exposure_index)
  interval <- .fc_numeric(exposure_panel$exposure_interval_years[exposure_index])
  positive_interval <- is.finite(interval) & interval > 0
  age_valid <- baseline$baseline_age_valid
  age_45_plus <- age_valid & baseline$baseline_age_2011 >=
    .fc_constant(constants, "minimum_age", 45)

  # A valid direct score always includes the locked score range and date.
  baseline_cognition <- cognition$score_valid_2011
  later_a <- rep(FALSE, nrow(baseline))
  for (wave in c(2013L, 2015L, 2018L, 2020L)) {
    valid <- cognition[[paste0("score_valid_", wave)]]
    time <- cognition[[paste0("cognition_month_", wave)]]
    chronological_conflict <- valid & baseline_cognition &
      is.finite(time) & is.finite(cognition$cognition_month_2011) &
      time <= cognition$cognition_month_2011
    if (any(chronological_conflict)) {
      stop("A later-wave cognitive score is not after the 2011 time zero.",
           call. = FALSE)
    }
    later_a <- later_a | (
      valid & baseline_cognition & time > cognition$cognition_month_2011
    )
  }
  later_b <- rep(FALSE, nrow(baseline))
  for (wave in c(2018L, 2020L)) {
    valid <- cognition[[paste0("score_valid_", wave)]]
    time <- cognition[[paste0("cognition_month_", wave)]]
    conflict <- valid & cognition$score_valid_2015 &
      is.finite(time) & is.finite(cognition$cognition_month_2015) &
      time <= cognition$cognition_month_2015
    if (any(conflict)) {
      stop("A postlandmark cognitive score is not after the 2015 landmark.",
           call. = FALSE)
    }
    later_b <- later_b | (
      valid & cognition$score_valid_2015 &
        time > cognition$cognition_month_2015
    )
  }
  landmark_alive <- !is.na(tracking$died_2015) & !tracking$died_2015
  landmark_cognition <- cognition$score_valid_2015
  education_2015 <- outcome$education_2015
  event_classifiable <- outcome$classification_2015 &
    is.finite(outcome$assessment_age_2015) &
    outcome$assessment_age_2015 >= 45 &
    !is.na(education_2015) & nzchar(education_2015) &
    !is.na(outcome$impairment_2015)
  baseline_impairment <- outcome$impairment_2015
  baseline_impairment[!event_classifiable] <- NA

  flow_rows <- list()
  membership_rows <- list()
  event_state_rows <- list()
  event_interval_rows <- list()
  continuous_wave_rows <- list()
  continuous_count_rows <- list()
  landmark_impairment_rows <- list()
  assertion_rows <- list()
  output_index <- 0L

  flow_labels <- c(
    A0 = "Structural source/key integrity passed",
    A1 = "2011 blood-anchor denominator",
    A2a = "Valid completed baseline age",
    A2b = "Baseline age at least 45 years",
    A3 = "No explicit 2011 memory-related disease",
    A4 = "Valid marker-specific 2011 exposure",
    A5 = "Valid direct 2011 cognition and month",
    A6 = "At least one valid later direct cognition and month",
    B0 = "Structural source/key integrity passed",
    B1a = "Valid completed baseline age",
    B1b = "Baseline age at least 45 years",
    B1c = "No explicit 2011 memory-related disease",
    B2a = "Linked 2015 blood anchor",
    B2b = "Positive 2011/12-2015 exposure interval",
    B2c = "Known alive at the 2015 landmark",
    B3 = "Valid marker at both exposure visits and valid window metrics",
    B4 = "Valid direct 2015 cognition and month",
    `B-C1` = "At least one valid 2018/2020 direct cognition and month",
    `B-E1a` = "Valid 2015 age/education frozen-cutoff classification",
    `B-E1b` = "Nonimpaired at the 2015 landmark",
    `B-E2` = "Entered competing-death follow-up classification"
  )

  for (marker in names(marker_specs)) {
    specification <- marker_specs[[marker]]
    baseline_column <- unname(specification[["early"]])
    baseline_value <- .fc_numeric(baseline[[baseline_column]])
    panel_early <- .fc_numeric(
      exposure_panel[[specification[["early"]]]][exposure_index]
    )
    allowed_selected_missing <- if (marker == "CHG-CVAI") {
      exposure_panel$sex_discordant[exposure_index][linked_2015_blood] %in%
        TRUE
    } else {
      rep(FALSE, sum(linked_2015_blood))
    }
    if (!.fc_same_numeric(
      baseline_value[linked_2015_blood],
      panel_early[linked_2015_blood],
      allowed_selected_missing = allowed_selected_missing
    )) {
      stop(
        marker, " baseline values differ between the exact 2011 derivation ",
        "and the two-wave exposure panel.", call. = FALSE
      )
    }
    marker_a <- is.finite(baseline_value)
    marker_b <- linked_2015_blood & positive_interval
    for (column in unname(specification)) {
      marker_b <- marker_b & is.finite(
        .fc_numeric(exposure_panel[[column]][exposure_index])
      )
    }
    if (marker == "CHG-CVAI") {
      sex_discordant <-
        exposure_panel$sex_discordant[exposure_index] %in% TRUE
      retained_on_discordance <- sex_discordant & Reduce(
        `|`,
        lapply(unname(specification), function(column) {
          is.finite(.fc_numeric(exposure_panel[[column]][exposure_index]))
        })
      )
      if (any(retained_on_discordance)) {
        stop(
          "A cross-wave sex-discordant row retains a primary CHG-CVAI ",
          "metric.", call. = FALSE
        )
      }
      marker_b <- marker_b & !sex_discordant
    }

    a0 <- rep(TRUE, nrow(baseline))
    a1 <- a0
    a2a <- a1 & age_valid
    a2b <- a2a & age_45_plus
    a3 <- a2b & !memory_explicit_yes
    a4 <- a3 & marker_a
    a5 <- a4 & baseline_cognition
    a6 <- a5 & later_a
    a_stages <- list(
      A0 = a0, A1 = a1, A2a = a2a, A2b = a2b,
      A3 = a3, A4 = a4, A5 = a5, A6 = a6
    )
    flow_rows[[length(flow_rows) + 1L]] <- .fc_cumulative_flow(
      "Cohort A", marker, a_stages, flow_labels
    )

    b0 <- rep(TRUE, nrow(baseline))
    b1a <- b0 & age_valid
    b1b <- b1a & age_45_plus
    b1c <- b1b & !memory_explicit_yes
    b2a <- b1c & linked_2015_blood
    b2b <- b2a & positive_interval
    b2c <- b2b & landmark_alive
    b3 <- b2c & marker_b
    b4 <- b3 & landmark_cognition
    fork <- fork_b_landmark_populations(
      common_landmark_eligible = b4,
      has_later_cognition = later_b,
      baseline_impairment = baseline_impairment
    )
    b_continuous <- fork$b_continuous_eligible
    b_event <- fork$b_event_eligible

    common_stages <- list(
      B0 = b0, B1a = b1a, B1b = b1b, B1c = b1c,
      B2a = b2a, B2b = b2b, B2c = b2c, B3 = b3, B4 = b4
    )
    continuous_stages <- c(common_stages, list(`B-C1` = b_continuous))
    event_classified <- b4 & event_classifiable
    event_stages <- c(
      common_stages,
      list(
        `B-E1a` = event_classified,
        `B-E1b` = b_event,
        `B-E2` = b_event
      )
    )
    flow_rows[[length(flow_rows) + 1L]] <- .fc_cumulative_flow(
      "Cohort B-continuous", marker, continuous_stages, flow_labels
    )
    flow_rows[[length(flow_rows) + 1L]] <- .fc_cumulative_flow(
      "Cohort B-event", marker, event_stages, flow_labels
    )

    output_index <- output_index + 1L
    membership_rows[[output_index]] <- data.frame(
      ID = base_ids,
      marker = marker,
      baseline_memory_history_indeterminate = memory_indeterminate,
      cohort_a_ipcw_source_eligible = a5,
      cohort_a_eligible = a6,
      b_landmark_eligible = b4,
      b_continuous_ipcw_source_eligible = b4,
      b_continuous_eligible = b_continuous,
      baseline_research_defined_cognitive_impairment = baseline_impairment,
      has_valid_postlandmark_cognition = later_b,
      b_event_eligible = b_event,
      stringsAsFactors = FALSE
    )

    event_qc <- .fc_event_aggregate(
      marker, b_event, cognition, outcome, tracking
    )
    event_state_rows[[output_index]] <- event_qc$state_qc
    event_interval_rows[[output_index]] <- event_qc$interval_qc
    a_qc <- .fc_continuous_qc(marker, "Cohort A", a6, cognition)
    b_qc <- .fc_continuous_qc(
      marker, "Cohort B-continuous", b_continuous, cognition
    )
    continuous_wave_rows[[output_index]] <- rbind(
      a_qc$wave_qc, b_qc$wave_qc
    )
    continuous_count_rows[[output_index]] <- rbind(
      a_qc$count_qc, b_qc$count_qc
    )
    impairment_status <- ifelse(
      is.na(baseline_impairment), "unclassified",
      ifelse(baseline_impairment, "impaired", "nonimpaired")
    )
    impairment_counts <- table(
      factor(
        impairment_status[b_continuous],
        levels = c("impaired", "nonimpaired", "unclassified")
      )
    )
    landmark_impairment_rows[[output_index]] <- data.frame(
      marker = marker,
      status = names(impairment_counts),
      n = as.integer(impairment_counts),
      b_continuous_n = sum(b_continuous),
      stringsAsFactors = FALSE
    )

    expected_continuous <- b4 & later_b
    expected_event <- b4 & !is.na(baseline_impairment) & !baseline_impairment
    checks <- c(
      b_continuous_equals_common_plus_later =
        identical(b_continuous, expected_continuous),
      b_continuous_does_not_exclude_baseline_impairment =
        all(!b4 | !later_b | is.na(baseline_impairment) |
              !baseline_impairment | b_continuous),
      b_event_equals_landmark_nonimpaired = identical(b_event, expected_event),
      b_event_excludes_baseline_impairment =
        all(!b_event | !baseline_impairment),
      b_event_membership_independent_of_future_cognition =
        identical(b_event, b4 & !is.na(baseline_impairment) &
                    !baseline_impairment),
      a_flow_matches_membership =
        tail(flow_rows[[length(flow_rows) - 2L]]$remaining_n, 1L) == sum(a6),
      b_continuous_flow_matches_membership =
        tail(flow_rows[[length(flow_rows) - 1L]]$remaining_n, 1L) ==
          sum(b_continuous),
      b_event_flow_matches_membership =
        tail(flow_rows[[length(flow_rows)]]$remaining_n, 1L) == sum(b_event),
      event_final_status_reconciles = sum(
        event_qc$state_qc$n[event_qc$state_qc$domain == "final_status"]
      ) == sum(b_event)
    )
    assertion_rows[[output_index]] <- data.frame(
      marker = marker,
      assertion = names(checks),
      passed = unname(checks),
      stringsAsFactors = FALSE
    )
  }

  flow <- do.call(rbind, flow_rows)
  rownames(flow) <- NULL
  membership <- do.call(rbind, membership_rows)
  rownames(membership) <- NULL
  event_state_qc <- do.call(rbind, event_state_rows)
  rownames(event_state_qc) <- NULL
  nonempty_intervals <- event_interval_rows[
    vapply(event_interval_rows, nrow, integer(1L)) > 0L
  ]
  event_interval_qc <- if (length(nonempty_intervals)) {
    output <- do.call(rbind, nonempty_intervals)
    rownames(output) <- NULL
    output
  } else {
    event_interval_rows[[1L]]
  }
  continuous_wave_qc <- do.call(rbind, continuous_wave_rows)
  rownames(continuous_wave_qc) <- NULL
  continuous_observation_count_qc <- do.call(
    rbind, continuous_count_rows
  )
  rownames(continuous_observation_count_qc) <- NULL
  landmark_impairment_qc <- do.call(rbind, landmark_impairment_rows)
  rownames(landmark_impairment_qc) <- NULL
  assertions <- do.call(rbind, assertion_rows)
  rownames(assertions) <- NULL
  if (any(!flow$reconciles) || any(!assertions$passed)) {
    stop("Final-cohort flow or integration assertions failed.", call. = FALSE)
  }
  aggregate_tables <- list(
    flow = flow,
    baseline_marker_qc = .fc_marker_qc(baseline),
    event_followup_state_qc = event_state_qc,
    event_interval_qc = event_interval_qc,
    continuous_wave_qc = continuous_wave_qc,
    continuous_observation_count_qc = continuous_observation_count_qc,
    b_continuous_landmark_impairment_qc = landmark_impairment_qc,
    integration_assertions = assertions
  )
  if (any(vapply(
    aggregate_tables,
    function(data) any(toupper(names(data)) == "ID"),
    logical(1L)
  ))) {
    stop("An aggregate output unexpectedly contains an identifier column.",
         call. = FALSE)
  }
  output <- c(
    list(in_memory_membership = membership),
    aggregate_tables,
    list(
      analysis_scope = data.frame(
        cohort_a_source = "full standardized 2011 blood anchor",
        b_time_zero = "participant-specific 2015 cognition month",
        b_continuous_retains_2015_impairment = TRUE,
        b_event_requires_future_cognition = FALSE,
        death_is_competing_event = TRUE,
        participant_rows_persisted = FALSE,
        stringsAsFactors = FALSE
      )
    )
  )
  class(output) <- c("charls_final_cohort_construction", "list")
  output
}

# Comprehensive synthetic integration tests; no files or participant rows are
# written or printed.
run_final_cohort_construction_self_tests <- function() {
  .fc_require_functions(c(
    ".ep_derive_visit", "fork_b_landmark_populations",
    "construct_landmark_competing_followup"
  ))
  ids <- sprintf("%012d", seq_len(10L))
  age <- c(60, 61, 62, 63, 64, 65, 66, 67, 40, 999)
  wave2011 <- data.frame(
    ID = ids,
    tc_mg_dl = rep(200, 10L),
    hdl_mg_dl = rep(50, 10L),
    glucose_mg_dl = rep(100, 10L),
    tg_mg_dl = rep(150, 10L),
    fasting = rep(1, 10L),
    waist_cm = rep(90, 10L),
    height_cm = rep(170, 10L),
    weight_kg = rep(70, 10L),
    sex = rep(c(1, 2), 5L),
    birth_year = 2011 - pmin(age, 100),
    birth_month = rep(6, 10L),
    age_reported = age,
    interview_year = rep(2011, 10L),
    interview_month = rep(7, 10L),
    stringsAsFactors = FALSE
  )
  wave2011$tg_mg_dl[4L] <- NA_real_
  wave2011$birth_year[10L] <- NA_real_
  baseline <- derive_2011_baseline_marker_panel(wave2011, list())

  linked <- c(1L, 3L, 4L, 5L, 6L, 7L, 8L)
  exposure <- data.frame(
    ID = ids[linked],
    exposure_interval_years = rep(4, length(linked)),
    sex_discordant = FALSE,
    chg_wc_2011 = baseline$chg_wc_2011[linked],
    chg_cvai_2011 = baseline$chg_cvai_2011[linked],
    stringsAsFactors = FALSE
  )
  exposure$chg_wc_2015 <- exposure$chg_wc_2011 + 1
  exposure$chg_cvai_2015 <- exposure$chg_cvai_2011 + 1
  for (stem in c("chg_wc", "chg_cvai")) {
    early <- exposure[[paste0(stem, "_2011")]]
    late <- exposure[[paste0(stem, "_2015")]]
    exposure[[paste0(stem, "_twa")]] <- (early + late) / 2
    exposure[[paste0(stem, "_cumulative")]] <-
      exposure[[paste0(stem, "_twa")]] * exposure$exposure_interval_years
    exposure[[paste0(stem, "_annual_change")]] <-
      (late - early) / exposure$exposure_interval_years
  }

  waves <- c(2011L, 2013L, 2015L, 2018L, 2020L)
  cognition <- expand.grid(
    ID = ids, wave = waves, KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  cognition$protocol_harmonized_cognition <- NA_real_
  valid_pairs <- rbind(
    cbind(1:8, 2011L),
    cbind(c(3L, 6L, 7L), 2013L),
    cbind(c(1L, 3L, 4L, 5L, 6L, 8L), 2015L),
    cbind(c(1L, 4L, 5L, 6L), 2018L),
    cbind(8L, 2020L)
  )
  for (i in seq_len(nrow(valid_pairs))) {
    row <- cognition$ID == ids[valid_pairs[i, 1L]] &
      cognition$wave == valid_pairs[i, 2L]
    cognition$protocol_harmonized_cognition[row] <- 12
  }
  cognition$protocol_score_available <-
    is.finite(cognition$protocol_harmonized_cognition)
  cognition$date_valid <- TRUE
  cognition$interview_month_index <-
    cognition$wave * 12 + 6
  cognition$time_years <- (cognition$wave - 2015)

  tracking <- expand.grid(
    ID = ids, wave = c(2015L, 2018L, 2020L), KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  tracking$died <- FALSE
  tracking$died[tracking$ID == ids[7L] & tracking$wave == 2015L] <- TRUE
  tracking$died[tracking$ID == ids[3L] & tracking$wave == 2018L] <- TRUE
  tracking$died[
    tracking$ID == ids[7L] & tracking$wave == 2018L
  ] <- NA
  tracking$died[
    tracking$ID %in% ids[c(3L, 7L)] & tracking$wave == 2020L
  ] <- NA
  tracking$interview_year <- tracking$wave
  tracking$interview_month <- 7

  outcome <- cognition[cognition$wave %in% c(2015L, 2018L, 2020L),
                       c("ID", "wave", "time_years"), drop = FALSE]
  outcome$assessment_age <- 65 + (outcome$wave - 2015)
  outcome$fixed_2011_education <- "primary"
  outcome$research_defined_cognitive_impairment <- NA
  set_impairment <- function(person, wave, value) {
    row <- outcome$ID == ids[person] & outcome$wave == wave
    outcome$research_defined_cognitive_impairment[row] <<- value
  }
  set_impairment(1L, 2015L, TRUE)
  set_impairment(3L, 2015L, FALSE)
  set_impairment(4L, 2015L, FALSE)
  set_impairment(6L, 2015L, FALSE)
  set_impairment(8L, 2015L, FALSE)
  set_impairment(1L, 2018L, FALSE)
  set_impairment(4L, 2018L, TRUE)
  set_impairment(5L, 2018L, FALSE)
  set_impairment(8L, 2020L, TRUE)
  row5 <- outcome$ID == ids[5L] & outcome$wave == 2015L
  outcome$assessment_age[row5] <- NA_real_
  outcome$fixed_2011_education[row5] <- NA_character_
  outcome$classification_available <-
    !is.na(outcome$research_defined_cognitive_impairment)

  covariate <- data.frame(
    ID = ids,
    memory_related_disease = c(FALSE, TRUE, NA, rep(FALSE, 7L)),
    stringsAsFactors = FALSE
  )
  result <- construct_final_cohorts(
    standardized_2011_exposure = wave2011,
    exposure_panel = exposure,
    cognition_panel = cognition,
    tracking_panel = tracking,
    covariate_panel = covariate,
    cognitive_outcome_panel = outcome,
    constants = list(minimum_age = 45)
  )
  membership <- result$in_memory_membership
  wc <- membership[membership$marker == "CHG-WC", , drop = FALSE]
  cvai <- membership[membership$marker == "CHG-CVAI", , drop = FALSE]
  wc_index <- match(ids, wc$ID)
  cvai_index <- match(ids, cvai$ID)
  event_2020 <- result$event_interval_qc[
    result$event_interval_qc$marker == "CHG-WC" &
      result$event_interval_qc$visit_label == "2020" &
      result$event_interval_qc$state == "incident_impairment",
    , drop = FALSE
  ]
  unclassifiable_2018 <- result$event_followup_state_qc[
    result$event_followup_state_qc$marker == "CHG-WC" &
      result$event_followup_state_qc$domain == "wave_state" &
      result$event_followup_state_qc$visit_label == "2018" &
      result$event_followup_state_qc$status ==
        "alive_score_observed_outcome_unclassifiable",
    , drop = FALSE
  ]
  stopifnot(
    inherits(result, "charls_final_cohort_construction"),
    wc$b_continuous_eligible[wc_index[1L]],
    isTRUE(wc$baseline_research_defined_cognitive_impairment[wc_index[1L]]),
    wc$b_event_eligible[wc_index[3L]],
    !wc$has_valid_postlandmark_cognition[wc_index[3L]],
    wc$b_event_eligible[wc_index[6L]],
    wc$has_valid_postlandmark_cognition[wc_index[6L]],
    wc$b_event_eligible[wc_index[4L]],
    !cvai$b_event_eligible[cvai_index[4L]],
    nrow(event_2020) == 1L,
    event_2020$max_interval_width_years == 5,
    nrow(unclassifiable_2018) == 1L,
    unclassifiable_2018$n >= 1L,
    all(result$flow$reconciles),
    all(result$integration_assertions$passed),
    !any(vapply(
      result[setdiff(names(result), "in_memory_membership")],
      function(x) is.data.frame(x) && any(toupper(names(x)) == "ID"),
      logical(1L)
    )),
    identical(result$analysis_scope$b_event_requires_future_cognition, FALSE),
    identical(result$analysis_scope$participant_rows_persisted, FALSE)
  )

  mismatched <- exposure
  mismatched$chg_wc_2011[1L] <- mismatched$chg_wc_2011[1L] + 1
  mismatch_error <- try(
    construct_final_cohorts(
      wave2011, mismatched, cognition, tracking, covariate, outcome,
      constants = list(minimum_age = 45)
    ),
    silent = TRUE
  )
  unintended_missing <- exposure
  unintended_missing$chg_wc_2011[1L] <- NA_real_
  unintended_missing_error <- try(
    construct_final_cohorts(
      wave2011, unintended_missing, cognition, tracking, covariate, outcome,
      constants = list(minimum_age = 45)
    ),
    silent = TRUE
  )
  allowed_cvai_missing <- exposure
  allowed_cvai_missing$sex_discordant[1L] <- TRUE
  for (column in c(
    "chg_cvai_2011", "chg_cvai_2015", "chg_cvai_twa",
    "chg_cvai_cumulative", "chg_cvai_annual_change"
  )) {
    allowed_cvai_missing[[column]][1L] <- NA_real_
  }
  allowed_cvai_result <- construct_final_cohorts(
    wave2011, allowed_cvai_missing, cognition, tracking, covariate, outcome,
    constants = list(minimum_age = 45)
  )
  duplicated <- cognition
  duplicated <- rbind(duplicated, duplicated[1L, , drop = FALSE])
  duplicate_error <- try(
    construct_final_cohorts(
      wave2011, exposure, duplicated, tracking, covariate, outcome,
      constants = list(minimum_age = 45)
    ),
    silent = TRUE
  )
  post_death_cognition <- cognition
  post_death_row <- post_death_cognition$ID == ids[3L] &
    post_death_cognition$wave == 2020L
  post_death_cognition$protocol_harmonized_cognition[post_death_row] <- 12
  post_death_cognition$protocol_score_available[post_death_row] <- TRUE
  post_death_error <- try(
    construct_final_cohorts(
      wave2011, exposure, post_death_cognition, tracking, covariate, outcome,
      constants = list(minimum_age = 45)
    ),
    silent = TRUE
  )
  death_then_alive_tracking <- tracking
  death_then_alive_tracking$died[
    death_then_alive_tracking$ID == ids[3L] &
      death_then_alive_tracking$wave == 2020L
  ] <- FALSE
  death_then_alive_error <- try(
    construct_final_cohorts(
      wave2011, exposure, cognition, death_then_alive_tracking,
      covariate, outcome, constants = list(minimum_age = 45)
    ),
    silent = TRUE
  )
  orphan_exposure <- rbind(
    exposure,
    transform(exposure[1L, , drop = FALSE], ID = "999999999999")
  )
  orphan_exposure_error <- try(
    construct_final_cohorts(
      wave2011, orphan_exposure, cognition, tracking, covariate, outcome,
      constants = list(minimum_age = 45)
    ),
    silent = TRUE
  )
  stopifnot(
    inherits(mismatch_error, "try-error"),
    inherits(unintended_missing_error, "try-error"),
    inherits(allowed_cvai_result, "charls_final_cohort_construction"),
    inherits(duplicate_error, "try-error"),
    inherits(post_death_error, "try-error"),
    inherits(death_then_alive_error, "try-error"),
    inherits(orphan_exposure_error, "try-error")
  )
  invisible(TRUE)
}
