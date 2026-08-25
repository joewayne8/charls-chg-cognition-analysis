# In-memory assessment-age and frozen cognitive-outcome construction.
#
# The public builders in this file read only explicitly mapped columns, keep
# participant keys in memory, and expose aggregate-only QC helpers. They never
# persist participant rows, dates of birth, or identifiers.

.ao_require_dependencies <- function() {
  required <- c(
    "charls_normalize_fixed_id", "derive_2015_cognitive_cutoffs",
    "apply_2015_cognitive_cutoffs"
  )
  missing <- required[!vapply(
    required, exists, logical(1L), mode = "function", inherits = TRUE
  )]
  if (length(missing)) {
    stop(
      "Source archive_io.R and cognitive_outcomes.R before ",
      "build_cognitive_outcomes.R; missing: ",
      paste(missing, collapse = ", "), call. = FALSE
    )
  }
  invisible(TRUE)
}

.ao_require_columns <- function(data, columns, label) {
  if (!is.data.frame(data)) {
    stop(label, " must be a data.frame.", call. = FALSE)
  }
  missing <- setdiff(columns, names(data))
  if (length(missing)) {
    stop(
      label, " is missing: ", paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.ao_numeric <- function(x) {
  output <- suppressWarnings(as.numeric(x))
  output[!is.finite(output)] <- NA_real_
  output
}

.ao_assert_unique_id <- function(data, label) {
  .ao_require_columns(data, "ID", label)
  if (anyNA(data$ID) || any(!nzchar(data$ID)) || anyDuplicated(data$ID)) {
    stop(label, " IDs must be complete and unique.", call. = FALSE)
  }
  invisible(TRUE)
}

.ao_normalize_id <- function(x, label) {
  charls_normalize_fixed_id(x, 12L, strict = TRUE, name = label)
}

.ao_valid_interview_date <- function(year, month) {
  year <- .ao_numeric(year)
  month <- .ao_numeric(month)
  is.finite(year) & year >= 1900 & year <= 2100 &
    is.finite(month) & month %in% 1:12
}

.ao_completed_age <- function(
    birth_year, birth_month, interview_year, interview_month) {
  birth_year <- .ao_numeric(birth_year)
  birth_month <- .ao_numeric(birth_month)
  interview_year <- .ao_numeric(interview_year)
  interview_month <- .ao_numeric(interview_month)
  valid <- .ao_valid_interview_date(interview_year, interview_month) &
    is.finite(birth_year) & birth_year >= 1800 &
    birth_year <= interview_year &
    is.finite(birth_month) & birth_month %in% 1:12
  output <- rep(NA_real_, length(birth_year))
  output[valid] <- interview_year[valid] - birth_year[valid] -
    as.integer(interview_month[valid] < birth_month[valid])
  output[!is.na(output) & (output < 0 | output > 120)] <- NA_real_
  output
}

.ao_survey_year_age <- function(birth_year, interview_year) {
  birth_year <- .ao_numeric(birth_year)
  interview_year <- .ao_numeric(interview_year)
  output <- interview_year - birth_year
  valid <- is.finite(birth_year) & birth_year >= 1800 &
    is.finite(interview_year) & interview_year >= 1900 &
    interview_year <= 2100 & birth_year <= interview_year &
    is.finite(output) & output >= 0 & output <= 120
  output[!valid] <- NA_real_
  output
}

.ao_map_value <- function(map, name, required = TRUE) {
  value <- map[[name]]
  if (is.null(value) || length(value) != 1L || is.na(value) || !nzchar(value)) {
    if (required) {
      stop("Assessment-age map is missing `", name, "`.", call. = FALSE)
    }
    return(NULL)
  }
  unname(value)
}

.ao_standardize_age_wave <- function(demographic, sample, wave, map) {
  .ao_require_dependencies()
  wave <- as.integer(wave)
  if (!wave %in% c(2015L, 2018L, 2020L)) {
    stop("Assessment-age wave must be 2015, 2018, or 2020.", call. = FALSE)
  }
  if (!is.list(map) || !all(c("demographic", "sample") %in% names(map))) {
    stop("Assessment-age map for wave ", wave, " is incomplete.",
         call. = FALSE)
  }
  demographic_map <- map$demographic
  sample_map <- map$sample
  demographic_required <- c("id", "birth_year", "birth_month")
  sample_required <- c("id", "interview_year", "interview_month")
  .ao_require_columns(
    demographic,
    unname(vapply(
      demographic_required, .ao_map_value, character(1L),
      map = demographic_map
    )),
    paste0(wave, " demographic age source")
  )
  optional_names <- intersect(
    c(
      "age_reported", "birth_year_fallback", "birth_month_fallback"
    ),
    names(demographic_map)
  )
  if (length(optional_names)) {
    .ao_require_columns(
      demographic,
      unname(demographic_map[optional_names]),
      paste0(wave, " demographic age source")
    )
  }
  .ao_require_columns(
    sample,
    unname(vapply(
      sample_required, .ao_map_value, character(1L), map = sample_map
    )),
    paste0(wave, " sample date source")
  )

  demographic_id <- .ao_normalize_id(
    demographic[[demographic_map[["id"]]]],
    paste0(wave, " demographic ID")
  )
  sample_id <- .ao_normalize_id(
    sample[[sample_map[["id"]]]], paste0(wave, " sample ID")
  )
  demographic_key <- data.frame(ID = demographic_id, stringsAsFactors = FALSE)
  sample_key <- data.frame(ID = sample_id, stringsAsFactors = FALSE)
  .ao_assert_unique_id(demographic_key, paste0(wave, " demographic source"))
  .ao_assert_unique_id(sample_key, paste0(wave, " sample source"))
  sample_index <- match(demographic_id, sample_id)
  interview_year <- .ao_numeric(
    sample[[sample_map[["interview_year"]]]][sample_index]
  )
  interview_month <- .ao_numeric(
    sample[[sample_map[["interview_month"]]]][sample_index]
  )
  date_valid <- .ao_valid_interview_date(interview_year, interview_month)

  primary_completed_age <- .ao_completed_age(
    demographic[[demographic_map[["birth_year"]]]],
    demographic[[demographic_map[["birth_month"]]]],
    interview_year, interview_month
  )
  primary_year_age <- .ao_survey_year_age(
    demographic[[demographic_map[["birth_year"]]]], interview_year
  )
  fallback_completed_age <- rep(NA_real_, nrow(demographic))
  fallback_year_age <- rep(NA_real_, nrow(demographic))
  has_fallback_pair <- all(
    c("birth_year_fallback", "birth_month_fallback") %in%
      names(demographic_map)
  )
  if (has_fallback_pair) {
    fallback_completed_age <- .ao_completed_age(
      demographic[[demographic_map[["birth_year_fallback"]]]],
      demographic[[demographic_map[["birth_month_fallback"]]]],
      interview_year, interview_month
    )
  }
  if ("birth_year_fallback" %in% names(demographic_map)) {
    fallback_year_age <- .ao_survey_year_age(
      demographic[[demographic_map[["birth_year_fallback"]]]],
      interview_year
    )
  }

  reported_raw <- rep(NA_real_, nrow(demographic))
  if ("age_reported" %in% names(demographic_map)) {
    reported_raw <- .ao_numeric(
      demographic[[demographic_map[["age_reported"]]]]
    )
  }
  reported_age <- reported_raw
  reported_age[
    !is.na(reported_age) & (reported_age < 0 | reported_age > 120)
  ] <- NA_real_

  route_status <- rep(NA_real_, nrow(demographic))
  if ("route_status" %in% names(demographic_map)) {
    route_status <- .ao_numeric(
      demographic[[demographic_map[["route_status"]]]]
    )
  }
  route_same <- !is.na(route_status) & route_status == 1
  route_actual <- !is.na(route_status) & route_status == 2
  route_known <- route_same | route_actual
  route_known[is.na(route_known)] <- FALSE
  route_invalid <- is.finite(route_status) & !(route_status %in% c(1, 2))
  calendar_type <- rep(NA_real_, nrow(demographic))
  if ("calendar_type" %in% names(demographic_map)) {
    calendar_type <- .ao_numeric(
      demographic[[demographic_map[["calendar_type"]]]]
    )
  }

  assessment_age <- reported_age
  age_source <- ifelse(is.finite(reported_age), "reported_age", NA_character_)
  preferred_invalid <- rep(FALSE, nrow(demographic))
  not_reported <- !is.finite(assessment_age)

  # For 2015/2018, route code 1 means the recorded ID/Hukou birth year is
  # unchanged, while code 2 means the separately reported actual birth year
  # takes precedence. Calendar months are deliberately not compared with the
  # Gregorian interview month because ba003 identifies many lunar dates.
  use_actual <- not_reported & route_actual & is.finite(fallback_year_age)
  assessment_age[use_actual] <- fallback_year_age[use_actual]
  age_source[use_actual] <- "routed_actual_birth_year"
  preferred_invalid[not_reported & route_actual &
                      !is.finite(fallback_year_age)] <- TRUE
  use_recorded_after_actual <- not_reported & route_actual &
    !is.finite(assessment_age) & is.finite(primary_year_age)
  assessment_age[use_recorded_after_actual] <-
    primary_year_age[use_recorded_after_actual]
  age_source[use_recorded_after_actual] <-
    "recorded_birth_year_after_invalid_actual"

  use_recorded <- not_reported & route_same & is.finite(primary_year_age)
  assessment_age[use_recorded] <- primary_year_age[use_recorded]
  age_source[use_recorded] <- "routed_recorded_birth_year"
  preferred_invalid[not_reported & route_same &
                      !is.finite(primary_year_age)] <- TRUE
  use_actual_after_recorded <- not_reported & route_same &
    !is.finite(assessment_age) & is.finite(fallback_year_age)
  assessment_age[use_actual_after_recorded] <-
    fallback_year_age[use_actual_after_recorded]
  age_source[use_actual_after_recorded] <-
    "actual_birth_year_after_invalid_recorded"

  unresolved_route <- not_reported & !route_known
  if (wave == 2020L) {
    # xrage is primary. If it is unavailable in a future release, use the
    # validated preloaded zrbirthyear before the sparsely populated actual-DOB
    # field ba003_1; both use the survey-year convention.
    use_preloaded <- unresolved_route & is.finite(fallback_year_age)
    assessment_age[use_preloaded] <- fallback_year_age[use_preloaded]
    age_source[use_preloaded] <-
      "preloaded_birth_year_after_invalid_reported_age"
    use_actual_2020 <- unresolved_route & !is.finite(assessment_age) &
      is.finite(primary_year_age)
    assessment_age[use_actual_2020] <- primary_year_age[use_actual_2020]
    age_source[use_actual_2020] <-
      "actual_birth_year_after_invalid_reported_age"
  } else {
    # When a 2015/2018 route value is absent, prefer the directly reported
    # actual birth year and use the recorded ID/Hukou year only if needed.
    use_unrouted_actual <- unresolved_route & is.finite(fallback_year_age)
    assessment_age[use_unrouted_actual] <-
      fallback_year_age[use_unrouted_actual]
    age_source[use_unrouted_actual] <- "unrouted_actual_birth_year"
    use_unrouted_recorded <- unresolved_route & !is.finite(assessment_age) &
      is.finite(primary_year_age)
    assessment_age[use_unrouted_recorded] <-
      primary_year_age[use_unrouted_recorded]
    age_source[use_unrouted_recorded] <- "unrouted_recorded_birth_year"
  }

  discordant <- is.finite(reported_age) & is.finite(primary_year_age) &
    abs(reported_age - primary_year_age) > 1
  fallback_year_only_available <- is.finite(fallback_year_age) &
    !is.finite(fallback_completed_age)
  output <- data.frame(
    ID = demographic_id,
    wave = wave,
    assessment_age = assessment_age,
    age_available = is.finite(assessment_age),
    age_source = age_source,
    sample_source_linked = !is.na(sample_index),
    interview_date_valid = date_valid,
    reported_age_observed = is.finite(reported_raw),
    reported_age_invalid = is.finite(reported_raw) &
      !is.finite(reported_age),
    primary_dob_pair_valid = is.finite(primary_completed_age),
    fallback_dob_pair_valid = is.finite(fallback_completed_age),
    primary_birth_year_valid = is.finite(primary_year_age),
    fallback_birth_year_valid = is.finite(fallback_year_age),
    fallback_year_only_available = fallback_year_only_available,
    reported_primary_dob_discordant = discordant,
    route_status_known = route_known,
    route_status_actual = route_actual %in% TRUE,
    route_status_same = route_same %in% TRUE,
    route_status_invalid = route_invalid,
    routed_preferred_source_invalid = preferred_invalid,
    lunar_calendar_reported = calendar_type %in% 2,
    survey_year_age_convention = is.finite(assessment_age),
    mixed_dob_sources_used = FALSE,
    stringsAsFactors = FALSE
  )
  .ao_assert_unique_id(output, paste0(wave, " assessment-age panel"))
  if (any(output$mixed_dob_sources_used)) {
    stop("Mixed DOB sources were used despite the routed-year rule.",
         call. = FALSE)
  }
  output
}

# Pure core. Each wave element contains `demographic` and `sample` frames.
build_assessment_age_panel_from_frames <- function(
    wave_frames,
    age_maps = get0("assessment_age_maps", inherits = TRUE, ifnotfound = NULL)) {
  .ao_require_dependencies()
  if (is.null(age_maps)) {
    stop("assessment_age_maps must be available.", call. = FALSE)
  }
  waves <- c(2015L, 2018L, 2020L)
  rows <- lapply(waves, function(wave) {
    key <- paste0("wave", wave)
    frame <- wave_frames[[key]]
    if (!is.list(frame) ||
        !all(c("demographic", "sample") %in% names(frame))) {
      stop(key, " must contain demographic and sample frames.",
           call. = FALSE)
    }
    .ao_standardize_age_wave(
      frame$demographic, frame$sample, wave, age_maps[[key]]
    )
  })
  panel <- do.call(rbind, rows)
  rownames(panel) <- NULL
  key <- paste(panel$wave, panel$ID, sep = "::")
  if (anyDuplicated(key)) {
    stop("Assessment-age panel contains duplicated wave-person keys.",
         call. = FALSE)
  }
  class(panel) <- unique(c("charls_assessment_age_panel", class(panel)))
  panel
}

# Archive-backed builder. Raw DOB variables are discarded after age derivation.
build_assessment_age_panel <- function(
    archive_paths,
    archive_members,
    age_maps = get0("assessment_age_maps", inherits = TRUE, ifnotfound = NULL),
    archive_reader = NULL) {
  .ao_require_dependencies()
  if (is.null(archive_reader)) {
    archive_reader <- get0(
      "charls_read_dta_columns", mode = "function", inherits = TRUE
    )
  }
  if (!is.function(archive_reader)) {
    stop("A compatible archive reader is required.", call. = FALSE)
  }
  if (is.null(age_maps)) {
    stop("assessment_age_maps must be available.", call. = FALSE)
  }
  waves <- c(2015L, 2018L, 2020L)
  path_keys <- c(
    `2015` = "wave2015_questionnaire", `2018` = "wave2018",
    `2020` = "wave2020"
  )
  frames <- lapply(waves, function(wave) {
    key <- paste0("wave", wave)
    map <- age_maps[[key]]
    if (is.null(map)) stop("Missing assessment-age map for ", key, ".",
                           call. = FALSE)
    archive <- archive_paths[[path_keys[[as.character(wave)]]]]
    members <- archive_members[[key]]
    if (is.null(archive) || is.null(members)) {
      stop("Missing archive/member configuration for ", key, ".",
           call. = FALSE)
    }
    list(
      demographic = archive_reader(
        archive, members[["demographic"]], unique(unname(map$demographic))
      ),
      sample = archive_reader(
        archive, members[["sample"]], unique(unname(map$sample))
      )
    )
  })
  names(frames) <- paste0("wave", waves)
  build_assessment_age_panel_from_frames(frames, age_maps)
}

# Aggregate-only assessment-age audit.
assessment_age_panel_qc <- function(panel) {
  .ao_require_columns(
    panel,
    c(
      "ID", "wave", "assessment_age", "age_available", "age_source",
      "sample_source_linked", "interview_date_valid",
      "reported_age_observed", "reported_age_invalid",
      "primary_dob_pair_valid", "fallback_dob_pair_valid",
      "primary_birth_year_valid", "fallback_birth_year_valid",
      "fallback_year_only_available", "reported_primary_dob_discordant",
      "route_status_known", "route_status_actual", "route_status_same",
      "route_status_invalid", "routed_preferred_source_invalid",
      "lunar_calendar_reported", "survey_year_age_convention",
      "mixed_dob_sources_used"
    ),
    "assessment-age panel"
  )
  waves <- c(2015L, 2018L, 2020L)
  do.call(rbind, lapply(waves, function(wave) {
    rows <- panel$wave == wave
    source <- factor(
      panel$age_source[rows],
      levels = c(
        "reported_age", "routed_recorded_birth_year",
        "routed_actual_birth_year",
        "recorded_birth_year_after_invalid_actual",
        "actual_birth_year_after_invalid_recorded",
        "unrouted_recorded_birth_year", "unrouted_actual_birth_year",
        "preloaded_birth_year_after_invalid_reported_age",
        "actual_birth_year_after_invalid_reported_age"
      )
    )
    counts <- table(source)
    data.frame(
      wave = wave,
      records_n = sum(rows),
      unique_ids_n = length(unique(panel$ID[rows])),
      sample_source_linked_n = sum(panel$sample_source_linked[rows]),
      interview_date_valid_n = sum(panel$interview_date_valid[rows]),
      assessment_age_available_n = sum(panel$age_available[rows]),
      reported_age_source_n = as.integer(counts[["reported_age"]]),
      routed_recorded_birth_year_source_n =
        as.integer(counts[["routed_recorded_birth_year"]]),
      routed_actual_birth_year_source_n =
        as.integer(counts[["routed_actual_birth_year"]]),
      alternate_birth_year_after_invalid_preferred_n =
        as.integer(counts[["recorded_birth_year_after_invalid_actual"]]) +
        as.integer(counts[["actual_birth_year_after_invalid_recorded"]]),
      unrouted_birth_year_source_n =
        as.integer(counts[["unrouted_recorded_birth_year"]]) +
        as.integer(counts[["unrouted_actual_birth_year"]]),
      reported_age_fallback_birth_year_source_n =
        as.integer(counts[[
          "preloaded_birth_year_after_invalid_reported_age"
        ]]) +
        as.integer(counts[[
          "actual_birth_year_after_invalid_reported_age"
        ]]),
      complete_recorded_dob_pair_n = sum(
        panel$primary_dob_pair_valid[rows]
      ),
      complete_actual_dob_pair_n = sum(
        panel$fallback_dob_pair_valid[rows]
      ),
      reported_age_invalid_n = sum(panel$reported_age_invalid[rows]),
      route_status_known_n = sum(panel$route_status_known[rows]),
      route_status_same_n = sum(panel$route_status_same[rows]),
      route_status_actual_n = sum(panel$route_status_actual[rows]),
      route_status_invalid_n = sum(panel$route_status_invalid[rows]),
      routed_preferred_source_invalid_n = sum(
        panel$routed_preferred_source_invalid[rows]
      ),
      lunar_calendar_reported_n = sum(
        panel$lunar_calendar_reported[rows]
      ),
      fallback_year_only_available_n = sum(
        panel$fallback_year_only_available[rows]
      ),
      reported_primary_dob_discordant_n = sum(
        panel$reported_primary_dob_discordant[rows]
      ),
      survey_year_age_convention_n = sum(
        panel$survey_year_age_convention[rows]
      ),
      mixed_dob_sources_used_n = sum(panel$mixed_dob_sources_used[rows]),
      stringsAsFactors = FALSE
    )
  }))
}

.ao_check_panel_keys <- function(cognition_panel, age_panel, covariate_panel) {
  .ao_require_columns(
    cognition_panel,
    c(
      "ID", "wave", "protocol_harmonized_cognition",
      "protocol_score_available", "date_valid", "time_years"
    ),
    "cognition panel"
  )
  .ao_require_columns(
    age_panel, c("ID", "wave", "assessment_age"), "assessment-age panel"
  )
  .ao_require_columns(
    covariate_panel, c("ID", "education_group"), "covariate panel"
  )
  cognition_key <- paste(cognition_panel$wave, cognition_panel$ID, sep = "::")
  age_key <- paste(age_panel$wave, age_panel$ID, sep = "::")
  if (anyDuplicated(cognition_key) || anyDuplicated(age_key)) {
    stop("Cognition and assessment-age keys must be unique within wave.",
         call. = FALSE)
  }
  .ao_assert_unique_id(covariate_panel, "baseline covariate panel")
  invisible(TRUE)
}

# Derive cutoffs from the exposure-independent 2015 baseline-member reference.
derive_frozen_2015_cutoffs_from_panels <- function(
    cognition_panel, age_panel, covariate_panel) {
  .ao_check_panel_keys(cognition_panel, age_panel, covariate_panel)
  cognition <- cognition_panel[cognition_panel$wave == 2015L, , drop = FALSE]
  age <- age_panel[age_panel$wave == 2015L, , drop = FALSE]
  age_index <- match(cognition$ID, age$ID)
  covariate_index <- match(cognition$ID, covariate_panel$ID)
  assessment_age <- age$assessment_age[age_index]
  education <- as.character(
    covariate_panel$education_group[covariate_index]
  )
  score <- .ao_numeric(cognition$protocol_harmonized_cognition)
  directly_scored <- cognition$protocol_score_available %in% TRUE &
    cognition$date_valid %in% TRUE & is.finite(score)
  baseline_member <- !is.na(covariate_index)
  reference_eligible <- directly_scored & baseline_member &
    is.finite(assessment_age) & assessment_age >= 45

  cutoffs <- derive_2015_cognitive_cutoffs(
    score = score,
    age_at_assessment = assessment_age,
    education = education,
    reference_eligible = reference_eligible
  )
  cutoffs$specification$assessment_age_convention <-
    "survey year minus routed birth year in 2015/2018; released xrage in 2020"
  cutoffs$specification$assessment_age_route <- paste(
    "2015 ba002 and 2018 ba005_w4 select recorded versus actual birth year;",
    "invalid preferred year falls back to the other valid year"
  )
  cutoffs$specification$birth_month_policy <- paste(
    "no Gregorian month subtraction because ba003 identifies lunar dates;",
    "no validated lunar conversion is available"
  )
  reference_qc <- data.frame(
    metric = c(
      "2015 cognition source records",
      "valid direct protocol score and date",
      "linked to 2011 baseline demographic roster",
      "linked scored records with valid 2015 survey-year age >=45",
      "linked scored records with valid fixed 2011 education",
      "final 2015 cutoff reference sample"
    ),
    n = c(
      nrow(cognition),
      sum(directly_scored),
      sum(directly_scored & baseline_member),
      sum(directly_scored & baseline_member &
            is.finite(assessment_age) & assessment_age >= 45),
      sum(directly_scored & baseline_member &
            !is.na(canonicalize_cognitive_education(education))),
      cutoffs$derivation_counts$included_n
    ),
    denominator_n = nrow(cognition),
    filter_basis = c(
      "source", "score/date", "score/date + baseline link",
      "marginal age audit after score/date + link",
      "marginal education audit after score/date + link",
      "joint age + education complete reference"
    ),
    reference_independent_of_exposure = TRUE,
    stringsAsFactors = FALSE
  )
  list(cutoffs = cutoffs, reference_qc = reference_qc)
}

# Apply the frozen norms to 2015, 2018, and 2020 using assessment-specific age
# and the participant's fixed 2011 education group.
build_cognitive_outcome_panel <- function(
    cognition_panel, age_panel, covariate_panel, cutoffs) {
  .ao_check_panel_keys(cognition_panel, age_panel, covariate_panel)
  .co_validate_cutoff_object(cutoffs)
  cognition <- cognition_panel[
    cognition_panel$wave %in% c(2015L, 2018L, 2020L), , drop = FALSE
  ]
  age_key <- paste(age_panel$wave, age_panel$ID, sep = "::")
  cognition_key <- paste(cognition$wave, cognition$ID, sep = "::")
  age_index <- match(cognition_key, age_key)
  covariate_index <- match(cognition$ID, covariate_panel$ID)
  assessment_age <- age_panel$assessment_age[age_index]
  education <- as.character(
    covariate_panel$education_group[covariate_index]
  )
  source_score <- .ao_numeric(cognition$protocol_harmonized_cognition)
  score_finite <- is.finite(source_score)
  protocol_available <- cognition$protocol_score_available %in% TRUE
  if (any(protocol_available != score_finite)) {
    stop(
      "Cognition score finiteness and protocol_score_available disagree.",
      call. = FALSE
    )
  }
  cognition_date_valid <- cognition$date_valid %in% TRUE
  valid_direct_score <- protocol_available & cognition_date_valid
  score_for_classification <- source_score
  score_for_classification[!valid_direct_score] <- NA_real_
  classification <- apply_2015_cognitive_cutoffs(
    score = score_for_classification,
    age_at_assessment = assessment_age,
    education = education,
    cutoffs = cutoffs
  )
  output <- data.frame(
    ID = cognition$ID,
    wave = as.integer(cognition$wave),
    time_years = .ao_numeric(cognition$time_years),
    protocol_harmonized_cognition =
      classification$protocol_harmonized_cognition,
    protocol_score_available = protocol_available,
    cognition_date_valid = cognition_date_valid,
    valid_direct_score = valid_direct_score,
    assessment_age = assessment_age,
    age_group = classification$age_group,
    fixed_2011_education = classification$education_group,
    baseline_member = !is.na(covariate_index),
    norm_level = classification$norm_level,
    cutoff = classification$cutoff,
    classification_available = classification$classification_available,
    research_defined_cognitive_impairment =
      classification$research_defined_cognitive_impairment,
    stringsAsFactors = FALSE
  )
  key <- paste(output$wave, output$ID, sep = "::")
  if (anyDuplicated(key)) {
    stop("Cognitive-outcome panel contains duplicated wave-person keys.",
         call. = FALSE)
  }
  class(output) <- unique(c("charls_cognitive_outcome_panel", class(output)))
  output
}

# Aggregate-only classification audit.
cognitive_outcome_panel_qc <- function(panel) {
  .ao_require_columns(
    panel,
    c(
      "ID", "wave", "protocol_score_available", "cognition_date_valid",
      "valid_direct_score",
      "assessment_age", "fixed_2011_education", "baseline_member",
      "classification_available", "research_defined_cognitive_impairment",
      "norm_level"
    ),
    "cognitive-outcome panel"
  )
  waves <- c(2015L, 2018L, 2020L)
  do.call(rbind, lapply(waves, function(wave) {
    rows <- panel$wave == wave
    impairment <- panel$research_defined_cognitive_impairment[rows]
    data.frame(
      wave = wave,
      records_n = sum(rows),
      protocol_score_available_n = sum(
        panel$protocol_score_available[rows]
      ),
      cognition_date_valid_n = sum(panel$cognition_date_valid[rows]),
      valid_direct_score_n = sum(panel$valid_direct_score[rows]),
      assessment_age_available_n = sum(
        is.finite(panel$assessment_age[rows])
      ),
      baseline_member_n = sum(panel$baseline_member[rows]),
      fixed_2011_education_available_n = sum(
        !is.na(panel$fixed_2011_education[rows])
      ),
      classification_available_n = sum(
        panel$classification_available[rows]
      ),
      impaired_n = sum(impairment %in% TRUE),
      nonimpaired_n = sum(impairment %in% FALSE),
      classification_missing_n = sum(is.na(impairment)),
      stringsAsFactors = FALSE
    )
  }))
}

run_build_cognitive_outcomes_self_tests <- function() {
  make_ids <- function(n) sprintf("%012d", seq_len(n))
  ids <- make_ids(300L)
  map <- list(
    wave2015 = list(
      demographic = c(
        id = "ID", birth_year = "by", birth_month = "bm",
        birth_year_fallback = "fby", birth_month_fallback = "fbm",
        route_status = "route", calendar_type = "calendar"
      ),
      sample = c(id = "ID", interview_year = "iy", interview_month = "im")
    ),
    wave2018 = list(
      demographic = c(
        id = "ID", birth_year = "by", birth_month = "bm",
        birth_year_fallback = "fby", birth_month_fallback = "fbm",
        route_status = "route", calendar_type = "calendar"
      ),
      sample = c(id = "ID", interview_year = "iy", interview_month = "im")
    ),
    wave2020 = list(
      demographic = c(
        id = "ID", age_reported = "age", birth_year = "by",
        birth_month = "bm", birth_year_fallback = "fby"
      ),
      sample = c(id = "ID", interview_year = "iy", interview_month = "im")
    )
  )
  demographic <- data.frame(
    ID = ids,
    by = rep(c(1965, 1950, 1940), each = 100L),
    bm = rep(6, 300L),
    fby = rep(c(1965, 1950, 1940), each = 100L),
    fbm = rep(6, 300L),
    route = rep(1, 300L),
    calendar = rep(1, 300L),
    stringsAsFactors = FALSE
  )
  demographic$bm[1L] <- 999
  demographic$fby[1L] <- 1964
  demographic$route[1L] <- 2
  demographic$calendar[1L] <- 2
  sample2015 <- data.frame(
    ID = ids, iy = rep(2015, 300L), im = rep(7, 300L),
    stringsAsFactors = FALSE
  )
  sample2018 <- transform(sample2015, iy = 2018)
  demographic2020 <- data.frame(
    ID = ids,
    age = rep(c(55, 70, 80), each = 100L),
    by = rep(c(1965, 1950, 1940), each = 100L),
    bm = rep(6, 300L),
    fby = rep(c(1965, 1950, 1940), each = 100L),
    stringsAsFactors = FALSE
  )
  demographic2020$age[1L] <- 999
  sample2020 <- transform(sample2015, iy = 2020)
  age_panel <- build_assessment_age_panel_from_frames(
    list(
      wave2015 = list(demographic = demographic, sample = sample2015),
      wave2018 = list(demographic = demographic, sample = sample2018),
      wave2020 = list(demographic = demographic2020, sample = sample2020)
    ),
    map
  )
  age2015 <- age_panel[age_panel$wave == 2015L, , drop = FALSE]
  age2020 <- age_panel[age_panel$wave == 2020L, , drop = FALSE]
  stopifnot(
    age2015$age_source[1L] == "routed_actual_birth_year",
    age2015$assessment_age[1L] == 51,
    age2015$lunar_calendar_reported[1L],
    age2020$age_source[1L] ==
      "preloaded_birth_year_after_invalid_reported_age",
    age2020$assessment_age[1L] == 55,
    age2020$reported_age_invalid[1L],
    !any(age_panel$mixed_dob_sources_used)
  )

  cognition_rows <- do.call(rbind, lapply(
    c(2015L, 2018L, 2020L),
    function(wave) data.frame(
      ID = ids,
      wave = wave,
      protocol_harmonized_cognition = c(
        rep(c(8, 10), 50L), rep(c(12, 14), 50L),
        rep(c(16, 18), 50L)
      ),
      protocol_score_available = TRUE,
      date_valid = TRUE,
      time_years = if (wave == 2015L) 0 else if (wave == 2018L) 3 else 5,
      stringsAsFactors = FALSE
    )
  ))
  covariates <- data.frame(
    ID = ids,
    education_group = rep(
      c("no_formal", "primary", "middle_or_above"), each = 100L
    ),
    stringsAsFactors = FALSE
  )
  frozen <- derive_frozen_2015_cutoffs_from_panels(
    cognition_rows, age_panel, covariates
  )
  outcome <- build_cognitive_outcome_panel(
    cognition_rows, age_panel, covariates, frozen$cutoffs
  )
  invalid_date_rows <- cognition_rows
  invalid_date_row <- invalid_date_rows$ID == ids[1L] &
    invalid_date_rows$wave == 2018L
  invalid_date_rows$date_valid[invalid_date_row] <- FALSE
  invalid_date_outcome <- build_cognitive_outcome_panel(
    invalid_date_rows, age_panel, covariates, frozen$cutoffs
  )
  invalid_date_result <- invalid_date_outcome[
    invalid_date_outcome$ID == ids[1L] &
      invalid_date_outcome$wave == 2018L, , drop = FALSE
  ]
  inconsistent_flag_rows <- cognition_rows
  inconsistent_flag_rows$protocol_score_available[1L] <- FALSE
  inconsistent_flag_error <- try(
    build_cognitive_outcome_panel(
      inconsistent_flag_rows, age_panel, covariates, frozen$cutoffs
    ),
    silent = TRUE
  )
  qc <- cognitive_outcome_panel_qc(outcome)
  stopifnot(
    nrow(frozen$cutoffs$cutoffs) == 9L,
    frozen$cutoffs$derivation_counts$included_n == 300L,
    all(qc$classification_available_n == 300L),
    any(outcome$research_defined_cognitive_impairment %in% TRUE),
    any(outcome$research_defined_cognitive_impairment %in% FALSE),
    !invalid_date_result$valid_direct_score,
    !invalid_date_result$classification_available,
    is.na(invalid_date_result$research_defined_cognitive_impairment),
    inherits(inconsistent_flag_error, "try-error")
  )
  invisible(TRUE)
}
