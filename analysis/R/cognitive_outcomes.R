# Pure functions for CHARLS cognitive outcome definitions. This file performs
# no data I/O and does not depend on exposure variables.
#
# The locked primary score is protocol-harmonized cognition (0-21). The 2015
# reference cutoffs are unweighted cell means minus one sample SD. They define
# a population-research outcome, not a clinical diagnosis.

.co_age_levels <- c("45_59", "60_69", "70_plus")
.co_education_levels <- c("no_formal", "primary", "middle_or_above")
.co_binary_education_levels <- c("no_formal", "any_education")
.co_min_reference_n <- 100L
.co_score_range <- c(0, 21)
.co_plausible_age_range <- c(0, 120)

.co_numeric_vector <- function(x, name) {
  if (is.factor(x) || !(is.numeric(x) || is.integer(x))) {
    stop("`", name, "` must be a numeric vector.", call. = FALSE)
  }
  output <- as.numeric(x)
  if (any(is.infinite(output))) {
    stop("`", name, "` cannot contain infinite values.", call. = FALSE)
  }
  output[is.nan(output)] <- NA_real_
  output
}

.co_validate_score <- function(x, name) {
  output <- .co_numeric_vector(x, name)
  invalid <- !is.na(output) &
    (output < .co_score_range[1L] | output > .co_score_range[2L])
  if (any(invalid)) {
    stop(
      "`", name, "` must lie in the locked 0-21 range when observed.",
      call. = FALSE
    )
  }
  output
}

.co_require_same_length <- function(values, names) {
  lengths <- vapply(values, length, integer(1L))
  if (!length(lengths) || length(unique(lengths)) != 1L) {
    stop(
      "Inputs must have the same length: ",
      paste0(names, "=", lengths, collapse = ", "), ".",
      call. = FALSE
    )
  }
  invisible(lengths[1L])
}

.co_logical_vector <- function(x, name, n = NULL, scalar_ok = FALSE) {
  if (is.factor(x)) {
    stop("`", name, "` must be logical or coded 0/1.", call. = FALSE)
  }
  if (is.logical(x)) {
    output <- x
  } else if (is.numeric(x) || is.integer(x)) {
    invalid <- !is.na(x) & !(x %in% c(0, 1))
    if (any(invalid)) {
      stop("`", name, "` numeric values must be 0, 1, or NA.", call. = FALSE)
    }
    output <- as.logical(x)
  } else {
    stop("`", name, "` must be logical or coded 0/1.", call. = FALSE)
  }
  if (!is.null(n)) {
    if (scalar_ok && length(output) == 1L) output <- rep(output, n)
    if (length(output) != n) {
      stop("`", name, "` must have length ", n, ".", call. = FALSE)
    }
  }
  output
}

#' Assign the locked assessment-age groups.
#'
#' Groups are left-closed and right-open at 45, 60, and 70 years: 45-59,
#' 60-69, and 70+. Ages below 45 and missing ages have no applicable norm.
cognitive_age_group <- function(age_at_assessment) {
  age <- .co_numeric_vector(age_at_assessment, "age_at_assessment")
  invalid <- !is.na(age) &
    (age < .co_plausible_age_range[1L] |
       age > .co_plausible_age_range[2L])
  if (any(invalid)) {
    stop(
      "`age_at_assessment` contains an implausible value or unrecode sentinel; ",
      "valid observed ages must lie in 0-120 years.",
      call. = FALSE
    )
  }
  output <- rep(NA_character_, length(age))
  output[!is.na(age) & age >= 45 & age < 60] <- "45_59"
  output[!is.na(age) & age >= 60 & age < 70] <- "60_69"
  output[!is.na(age) & age >= 70] <- "70_plus"
  output
}

#' Canonicalize prespecified education groups.
#'
#' Raw CHARLS education codes must be mapped upstream. This function accepts
#' only the three canonical groups or their protocol labels, preventing an
#' undocumented numeric-code interpretation.
canonicalize_cognitive_education <- function(education) {
  if (is.numeric(education) || is.integer(education) || is.logical(education)) {
    stop(
      "`education` must contain canonical labels, not raw numeric codes.",
      call. = FALSE
    )
  }
  text <- trimws(tolower(as.character(education)))
  missing <- is.na(education) | text == ""
  text[text %in% c("no_formal", "no formal education")] <- "no_formal"
  text[text %in% c("primary", "primary school")] <- "primary"
  text[text %in% c(
    "middle_or_above", "middle school or above",
    "junior middle school or above", "junior high school or above"
  )] <- "middle_or_above"
  text[missing] <- NA_character_
  invalid <- !is.na(text) & !(text %in% .co_education_levels)
  if (any(invalid)) {
    stop(
      "Unrecognized `education` label(s): ",
      paste(sort(unique(text[invalid])), collapse = ", "),
      ". Map raw education fields upstream.",
      call. = FALSE
    )
  }
  text
}

.co_binary_education <- function(education_group) {
  output <- rep(NA_character_, length(education_group))
  output[education_group == "no_formal"] <- "no_formal"
  output[education_group %in% c("primary", "middle_or_above")] <-
    "any_education"
  output
}

.co_norm_statistics <- function(values) {
  n <- length(values)
  mean_value <- if (n) mean(values) else NA_real_
  sd_value <- if (n >= 2L) stats::sd(values) else NA_real_
  candidate <- if (is.finite(sd_value) && sd_value > 0) {
    mean_value - sd_value
  } else {
    NA_real_
  }
  c(
    reference_n = n,
    reference_mean = mean_value,
    reference_sd = sd_value,
    candidate_cutoff = candidate
  )
}

.co_three_level_norms <- function(score, include, age_group, education_group) {
  grid <- expand.grid(
    age_group = .co_age_levels,
    education_group = .co_education_levels,
    stringsAsFactors = FALSE
  )
  grid <- grid[order(
    match(grid$age_group, .co_age_levels),
    match(grid$education_group, .co_education_levels)
  ), , drop = FALSE]
  stats <- t(vapply(seq_len(nrow(grid)), function(i) {
    rows <- include & age_group == grid$age_group[i] &
      education_group == grid$education_group[i]
    .co_norm_statistics(score[rows])
  }, numeric(4L)))
  data.frame(grid, stats, row.names = NULL, check.names = FALSE)
}

.co_binary_norms <- function(score, include, age_group, binary_education) {
  grid <- expand.grid(
    age_group = .co_age_levels,
    binary_education_group = .co_binary_education_levels,
    stringsAsFactors = FALSE
  )
  grid <- grid[order(
    match(grid$age_group, .co_age_levels),
    match(grid$binary_education_group, .co_binary_education_levels)
  ), , drop = FALSE]
  stats <- t(vapply(seq_len(nrow(grid)), function(i) {
    rows <- include & age_group == grid$age_group[i] &
      binary_education == grid$binary_education_group[i]
    .co_norm_statistics(score[rows])
  }, numeric(4L)))
  data.frame(grid, stats, row.names = NULL, check.names = FALSE)
}

.co_age_norms <- function(score, include, age_group) {
  grid <- data.frame(age_group = .co_age_levels, stringsAsFactors = FALSE)
  stats <- t(vapply(seq_len(nrow(grid)), function(i) {
    rows <- include & age_group == grid$age_group[i]
    .co_norm_statistics(score[rows])
  }, numeric(4L)))
  data.frame(grid, stats, row.names = NULL, check.names = FALSE)
}

.co_unavailable_reason <- function(reference_n, reference_sd) {
  if (reference_n == 0L) return("selected_norm_empty")
  if (reference_n < 2L || !is.finite(reference_sd)) {
    return("selected_norm_sd_undefined")
  }
  if (reference_sd == 0) return("selected_norm_sd_zero")
  NA_character_
}

#' Derive frozen 2015 research-defined impairment cutoffs.
#'
#' `score` must be the 2015 protocol-harmonized cognition score (0-21), and
#' `age_at_assessment` must be age at the 2015 assessment. `education` must be
#' one of no_formal, primary, or middle_or_above (protocol labels are also
#' accepted). `reference_eligible` may encode only prespecified 2015 reference
#' eligibility, such as direct assessment; it must not depend on any exposure.
#'
#' A three-level age-by-education cell is used when n >= 100. A sparse cell
#' first falls back to no formal versus any education within age group and,
#' when that group is also sparse, to the age-specific norm. The selected norm
#' is mean minus one sample SD. A selected norm with undefined or zero SD has
#' no cutoff; it is not silently replaced by a data-dependent alternative.
derive_2015_cognitive_cutoffs <- function(
    score,
    age_at_assessment,
    education,
    reference_eligible = TRUE) {
  score <- .co_validate_score(score, "score")
  age <- .co_numeric_vector(age_at_assessment, "age_at_assessment")
  education_group <- canonicalize_cognitive_education(education)
  n <- .co_require_same_length(
    list(score, age, education_group),
    c("score", "age_at_assessment", "education")
  )
  reference_eligible <- .co_logical_vector(
    reference_eligible, "reference_eligible", n = n, scalar_ok = TRUE
  )

  age_group <- cognitive_age_group(age)
  binary_education <- .co_binary_education(education_group)
  eligible <- !is.na(reference_eligible) & reference_eligible
  include <- eligible & !is.na(score) & !is.na(age_group) &
    !is.na(education_group)
  if (!any(include)) {
    stop("The 2015 reference sample has no complete eligible rows.", call. = FALSE)
  }

  three <- .co_three_level_norms(
    score, include, age_group, education_group
  )
  binary <- .co_binary_norms(
    score, include, age_group, binary_education
  )
  age_only <- .co_age_norms(score, include, age_group)

  selected <- three[, c("age_group", "education_group"), drop = FALSE]
  selected$binary_education_group <- .co_binary_education(
    selected$education_group
  )
  selected$norm_level <- NA_character_
  selected$norm_education_group <- NA_character_
  selected$reference_n <- NA_integer_
  selected$reference_mean <- NA_real_
  selected$reference_sd <- NA_real_
  selected$cutoff <- NA_real_
  selected$fallback_reason <- NA_character_

  for (i in seq_len(nrow(selected))) {
    detailed <- three[
      three$age_group == selected$age_group[i] &
        three$education_group == selected$education_group[i],
      , drop = FALSE
    ]
    collapsed <- binary[
      binary$age_group == selected$age_group[i] &
        binary$binary_education_group ==
          selected$binary_education_group[i],
      , drop = FALSE
    ]
    age_row <- age_only[
      age_only$age_group == selected$age_group[i], , drop = FALSE
    ]

    if (detailed$reference_n >= .co_min_reference_n) {
      chosen <- detailed
      selected$norm_level[i] <- "age_education_three_level"
      selected$norm_education_group[i] <- detailed$education_group
      selected$fallback_reason[i] <- "none"
    } else if (collapsed$reference_n >= .co_min_reference_n) {
      chosen <- collapsed
      selected$norm_level[i] <- "age_education_binary"
      selected$norm_education_group[i] <-
        collapsed$binary_education_group
      selected$fallback_reason[i] <- "three_level_n_below_100"
    } else {
      chosen <- age_row
      selected$norm_level[i] <- "age_only"
      selected$norm_education_group[i] <- NA_character_
      selected$fallback_reason[i] <-
        "three_level_and_binary_n_below_100"
    }
    selected$reference_n[i] <- as.integer(chosen$reference_n)
    selected$reference_mean[i] <- chosen$reference_mean
    selected$reference_sd[i] <- chosen$reference_sd
    selected$cutoff[i] <- chosen$candidate_cutoff
  }

  selected$cutoff_available <- is.finite(selected$cutoff)
  selected$selected_reference_n_below_100 <-
    selected$reference_n < .co_min_reference_n
  selected$unavailable_reason <- vapply(
    seq_len(nrow(selected)),
    function(i) {
      if (selected$cutoff_available[i]) return(NA_character_)
      .co_unavailable_reason(
        selected$reference_n[i], selected$reference_sd[i]
      )
    },
    character(1L)
  )
  selected$comparison_operator <- "<="
  selected <- selected[, c(
    "age_group", "education_group", "binary_education_group",
    "norm_level", "norm_education_group", "reference_n",
    "reference_mean", "reference_sd", "cutoff", "cutoff_available",
    "selected_reference_n_below_100", "fallback_reason",
    "unavailable_reason", "comparison_operator"
  )]

  counts <- data.frame(
    input_n = n,
    reference_eligible_true_n = sum(eligible),
    reference_eligible_missing_n = sum(is.na(reference_eligible)),
    included_n = sum(include),
    eligible_missing_score_n = sum(eligible & is.na(score)),
    eligible_age_without_norm_n = sum(eligible & is.na(age_group)),
    eligible_missing_education_n = sum(eligible & is.na(education_group)),
    stringsAsFactors = FALSE
  )
  specification <- list(
    definition_version =
      "charls_2015_protocol_harmonized_mean_minus_1sd_v1",
    reference_wave = 2015L,
    score_name = "protocol_harmonized_cognition",
    score_range = .co_score_range,
    age_groups = c("45 <= age < 60", "60 <= age < 70", "age >= 70"),
    education_groups = .co_education_levels,
    min_cell_n = .co_min_reference_n,
    sparse_fallback = c(
      "no_formal versus any_education within age group",
      "age_only"
    ),
    summary = "unweighted mean minus one sample SD",
    comparison_operator = "<=",
    application_age = "age_at_assessment",
    frozen_2015_age_stratum = "sensitivity_only"
  )

  output <- list(
    cutoffs = selected,
    candidate_norms = list(
      age_education_three_level = three,
      age_education_binary = binary,
      age_only = age_only
    ),
    derivation_counts = counts,
    specification = specification
  )
  class(output) <- c("charls_2015_cognitive_cutoffs", "list")
  .co_validate_cutoff_object(output)
  output
}

.co_validate_cutoff_object <- function(cutoffs) {
  if (!inherits(cutoffs, "charls_2015_cognitive_cutoffs") ||
      !is.list(cutoffs)) {
    stop(
      "`cutoffs` must be produced by derive_2015_cognitive_cutoffs().",
      call. = FALSE
    )
  }
  required_top <- c(
    "cutoffs", "candidate_norms", "derivation_counts", "specification"
  )
  if (!all(required_top %in% names(cutoffs))) {
    stop("The cutoff object is incomplete.", call. = FALSE)
  }
  table <- cutoffs$cutoffs
  required_columns <- c(
    "age_group", "education_group", "norm_level", "reference_n",
    "reference_mean", "reference_sd", "cutoff", "cutoff_available",
    "comparison_operator"
  )
  if (!is.data.frame(table) ||
      !all(required_columns %in% names(table)) || nrow(table) != 9L) {
    stop("The frozen cutoff lookup table is invalid.", call. = FALSE)
  }
  expected_keys <- as.vector(outer(
    .co_age_levels, .co_education_levels, paste, sep = "::"
  ))
  observed_keys <- paste(table$age_group, table$education_group, sep = "::")
  if (anyDuplicated(observed_keys) ||
      !setequal(expected_keys, observed_keys)) {
    stop("The frozen cutoff lookup keys are invalid.", call. = FALSE)
  }
  spec <- cutoffs$specification
  locked <- identical(spec$reference_wave, 2015L) &&
    identical(spec$score_name, "protocol_harmonized_cognition") &&
    identical(as.numeric(spec$score_range), .co_score_range) &&
    identical(spec$min_cell_n, .co_min_reference_n) &&
    identical(spec$comparison_operator, "<=") &&
    identical(spec$application_age, "age_at_assessment")
  if (!locked || any(table$comparison_operator != "<=")) {
    stop("The cutoff specification no longer matches the locked protocol.",
         call. = FALSE)
  }
  positive_sd <- is.finite(table$reference_sd) & table$reference_sd > 0
  expected_cutoff <- table$reference_mean - table$reference_sd
  mismatch <- positive_sd &
    (!is.finite(table$cutoff) |
      abs(table$cutoff - expected_cutoff) > 1e-12)
  unavailable_mismatch <- !positive_sd & is.finite(table$cutoff)
  flag_mismatch <- table$cutoff_available != is.finite(table$cutoff)
  if (any(mismatch | unavailable_mismatch | flag_mismatch)) {
    stop("The frozen cutoff values failed internal validation.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Apply frozen 2015 norms to an assessment-specific score.
#'
#' `age_at_assessment` is required explicitly and determines the applicable
#' 2015 age norm at each assessment. Repeating a participant's 2015 age at later
#' visits freezes the 2015 age stratum and is allowed only as a named
#' sensitivity analysis; it is never done implicitly here. Missing score, age,
#' education, or unavailable selected norm yields an unknown classification.
#' Equality is classified as impairment because the protocol says "at least"
#' one SD below the reference mean.
apply_2015_cognitive_cutoffs <- function(
    score,
    age_at_assessment,
    education,
    cutoffs) {
  .co_validate_cutoff_object(cutoffs)
  score <- .co_validate_score(score, "score")
  age <- .co_numeric_vector(age_at_assessment, "age_at_assessment")
  education_group <- canonicalize_cognitive_education(education)
  .co_require_same_length(
    list(score, age, education_group),
    c("score", "age_at_assessment", "education")
  )
  age_group <- cognitive_age_group(age)
  lookup <- cutoffs$cutoffs
  key <- paste(age_group, education_group, sep = "::")
  lookup_key <- paste(lookup$age_group, lookup$education_group, sep = "::")
  index <- match(key, lookup_key)

  selected_cutoff <- lookup$cutoff[index]
  cutoff_available <- !is.na(index) & is.finite(selected_cutoff)
  input_complete <- !is.na(score) & !is.na(age_group) &
    !is.na(education_group)
  classification_available <- input_complete & cutoff_available
  impairment <- rep(NA, length(score))
  impairment[classification_available] <-
    score[classification_available] <= selected_cutoff[classification_available]

  output <- data.frame(
    protocol_harmonized_cognition = score,
    age_group = age_group,
    education_group = education_group,
    norm_level = lookup$norm_level[index],
    reference_n = lookup$reference_n[index],
    reference_mean = lookup$reference_mean[index],
    reference_sd = lookup$reference_sd[index],
    cutoff = selected_cutoff,
    cutoff_available = cutoff_available,
    classification_available = classification_available,
    research_defined_cognitive_impairment = impairment,
    stringsAsFactors = FALSE
  )
  class(output) <- c(
    "charls_cognitive_impairment_classification", class(output)
  )
  output
}

#' Define 2015 landmark impairment and the incident-event risk set.
#'
#' The risk-set flag is for incident impairment analyses only. Baseline
#' impairment must not be used to exclude observations from continuous score
#' change or mixed-model analyses unless a separate sensitivity analysis says
#' so explicitly.
define_2015_landmark_impairment <- function(
    score_2015,
    age_at_assessment,
    education,
    cutoffs) {
  output <- apply_2015_cognitive_cutoffs(
    score = score_2015,
    age_at_assessment = age_at_assessment,
    education = education,
    cutoffs = cutoffs
  )
  baseline <- output$research_defined_cognitive_impairment
  risk_set <- rep(NA, length(baseline))
  risk_set[!is.na(baseline)] <- !baseline[!is.na(baseline)]
  output$baseline_research_defined_cognitive_impairment <- baseline
  output$incident_impairment_risk_set <- risk_set
  output
}

#' Absolute continuous change in protocol-harmonized cognition.
#'
#' Change is end minus start; negative values indicate decline. This function
#' intentionally has no impairment argument or baseline-risk-set filter.
cognitive_change <- function(score_start, score_end) {
  start <- .co_validate_score(score_start, "score_start")
  end <- .co_validate_score(score_end, "score_end")
  .co_require_same_length(
    list(start, end), c("score_start", "score_end")
  )
  end - start
}

#' Annualized continuous change using the actual elapsed interval.
annualized_cognitive_change <- function(
    score_start,
    score_end,
    time_start,
    time_end,
    time_unit = c("years", "months", "days")) {
  time_unit <- match.arg(time_unit)
  start_score <- .co_validate_score(score_start, "score_start")
  end_score <- .co_validate_score(score_end, "score_end")
  start_time <- .co_numeric_vector(time_start, "time_start")
  end_time <- .co_numeric_vector(time_end, "time_end")
  .co_require_same_length(
    list(start_score, end_score, start_time, end_time),
    c("score_start", "score_end", "time_start", "time_end")
  )
  observed_interval <- !is.na(start_time) & !is.na(end_time)
  if (any(observed_interval & end_time <= start_time)) {
    stop("Observed follow-up times must be later than start times.",
         call. = FALSE)
  }
  divisor <- switch(time_unit, years = 1, months = 12, days = 365.25)
  elapsed_years <- (end_time - start_time) / divisor
  cognitive_change(start_score, end_score) / elapsed_years
}

#' Return absolute and annualized cognitive change together.
compute_cognitive_change <- function(
    score_start,
    score_end,
    time_start,
    time_end,
    time_unit = c("years", "months", "days")) {
  time_unit <- match.arg(time_unit)
  change <- cognitive_change(score_start, score_end)
  annualized <- annualized_cognitive_change(
    score_start, score_end, time_start, time_end, time_unit
  )
  start_time <- .co_numeric_vector(time_start, "time_start")
  end_time <- .co_numeric_vector(time_end, "time_end")
  divisor <- switch(time_unit, years = 1, months = 12, days = 365.25)
  data.frame(
    cognitive_change = change,
    elapsed_years = (end_time - start_time) / divisor,
    annualized_cognitive_change = annualized,
    stringsAsFactors = FALSE
  )
}

.co_logical_matrix <- function(x, n, name) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x)) {
    if (length(x) != n) {
      stop(
        "`", name, "` must be an n-row matrix/data.frame; a vector is ",
        "accepted only for one follow-up visit.", call. = FALSE
      )
    }
    x <- matrix(x, nrow = n, ncol = 1L)
  }
  if (nrow(x) != n || ncol(x) < 1L) {
    stop("`", name, "` has incompatible dimensions.", call. = FALSE)
  }
  dimensions <- dim(x)
  dimension_names <- dimnames(x)
  values <- .co_logical_vector(as.vector(x), name)
  output <- matrix(values, nrow = dimensions[1L], ncol = dimensions[2L])
  dimnames(output) <- dimension_names
  output
}

.co_time_matrix <- function(x, n, visits, name) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (is.matrix(x)) {
    if (!all(dim(x) == c(n, visits))) {
      stop("`", name, "` has incompatible dimensions.", call. = FALSE)
    }
    values <- .co_numeric_vector(as.vector(x), name)
    output <- matrix(values, nrow = n, ncol = visits)
    dimnames(output) <- dimnames(x)
    return(output)
  }
  values <- .co_numeric_vector(x, name)
  if (length(values) == visits) {
    return(matrix(rep(values, each = n), nrow = n, ncol = visits))
  }
  if (visits == 1L && length(values) == n) {
    return(matrix(values, nrow = n, ncol = 1L))
  }
  stop(
    "`", name, "` must be an n-by-visit matrix or a visit-length schedule.",
    call. = FALSE
  )
}

.co_empty_person_wave <- function() {
  data.frame(
    participant_row = integer(),
    visit_order = integer(),
    visit_label = character(),
    interval_start_years = numeric(),
    interval_end_years = numeric(),
    research_defined_cognitive_impairment = logical(),
    event = logical(),
    stringsAsFactors = FALSE
  )
}

#' Construct cognition-only landmark incident impairment summaries.
#'
#' `baseline_impairment` is the 2015 classification. `followup_impairment`
#' must be an n-by-visit logical matrix/data.frame (or a vector for one visit),
#' after applying the frozen 2015 norms with age at each assessment.
#' `followup_time_years` may be an n-by-visit matrix of actual times from the
#' landmark or a common visit-length schedule. Only baseline nonimpaired rows
#' enter the incident risk set. A missing visit does not establish absence of
#' impairment; the event interval starts at the last confirmed nonimpaired
#' assessment. The returned person-wave table stops at first detected event.
#' This helper does not accept death/tracking inputs and is therefore not valid
#' for the primary B-event competing-risk analysis. Primary event construction
#' must use `construct_landmark_competing_followup()` from followup_states.R.
define_landmark_incident_impairment <- function(
    baseline_impairment,
    followup_impairment,
    followup_time_years,
    visit_labels = NULL) {
  baseline <- .co_logical_vector(
    baseline_impairment, "baseline_impairment"
  )
  n <- length(baseline)
  if (n < 1L) stop("At least one baseline row is required.", call. = FALSE)
  followup <- .co_logical_matrix(
    followup_impairment, n, "followup_impairment"
  )
  visits <- ncol(followup)
  times <- .co_time_matrix(
    followup_time_years, n, visits, "followup_time_years"
  )
  if (is.null(visit_labels)) {
    visit_labels <- colnames(followup)
    if (is.null(visit_labels)) visit_labels <- paste0("visit_", seq_len(visits))
  }
  visit_labels <- as.character(visit_labels)
  if (length(visit_labels) != visits || anyNA(visit_labels) ||
      any(trimws(visit_labels) == "") || anyDuplicated(visit_labels)) {
    stop("`visit_labels` must uniquely label every follow-up visit.",
         call. = FALSE)
  }
  if (any(!is.na(times) & times <= 0)) {
    stop("Follow-up times must be positive years from the landmark.",
         call. = FALSE)
  }
  if (any(!is.na(followup) & is.na(times))) {
    stop("Every observed follow-up classification requires a follow-up time.",
         call. = FALSE)
  }
  for (i in seq_len(n)) {
    observed_time <- times[i, !is.na(times[i, ])]
    if (length(observed_time) > 1L && any(diff(observed_time) <= 0)) {
      stop("Follow-up times must increase in visit order within each row.",
           call. = FALSE)
    }
  }

  risk_set <- rep(NA, n)
  risk_set[!is.na(baseline)] <- !baseline[!is.na(baseline)]
  participant <- data.frame(
    participant_row = seq_len(n),
    baseline_research_defined_cognitive_impairment = baseline,
    incident_impairment_risk_set = risk_set,
    incident_event = rep(NA, n),
    first_event_visit = rep(NA_character_, n),
    first_event_time_years = rep(NA_real_, n),
    event_interval_start_years = rep(NA_real_, n),
    event_interval_end_years = rep(NA_real_, n),
    last_confirmed_nonimpaired_time_years = rep(NA_real_, n),
    last_observed_status_time_years = rep(NA_real_, n),
    followup_status = rep(NA_character_, n),
    stringsAsFactors = FALSE
  )
  person_wave_rows <- list()
  row_count <- 0L

  for (i in seq_len(n)) {
    if (is.na(baseline[i])) {
      participant$followup_status[i] <- "unknown_landmark_status"
      next
    }
    if (baseline[i]) {
      participant$followup_status[i] <- "prevalent_at_landmark"
      next
    }

    participant$last_confirmed_nonimpaired_time_years[i] <- 0
    observed <- which(!is.na(followup[i, ]))
    if (!length(observed)) {
      participant$followup_status[i] <- "no_observed_followup"
      next
    }
    last_negative_time <- 0
    event_detected <- FALSE
    for (j in observed) {
      current_time <- times[i, j]
      current_status <- followup[i, j]
      row_count <- row_count + 1L
      person_wave_rows[[row_count]] <- data.frame(
        participant_row = i,
        visit_order = j,
        visit_label = visit_labels[j],
        interval_start_years = last_negative_time,
        interval_end_years = current_time,
        research_defined_cognitive_impairment = current_status,
        event = current_status,
        stringsAsFactors = FALSE
      )
      participant$last_observed_status_time_years[i] <- current_time
      if (current_status) {
        participant$incident_event[i] <- TRUE
        participant$first_event_visit[i] <- visit_labels[j]
        participant$first_event_time_years[i] <- current_time
        participant$event_interval_start_years[i] <- last_negative_time
        participant$event_interval_end_years[i] <- current_time
        participant$followup_status[i] <- "incident_event"
        event_detected <- TRUE
        break
      }
      last_negative_time <- current_time
      participant$last_confirmed_nonimpaired_time_years[i] <- current_time
    }
    if (!event_detected) {
      participant$incident_event[i] <- FALSE
      participant$followup_status[i] <- "event_free_at_last_observed_visit"
    }
  }

  person_wave <- if (length(person_wave_rows)) {
    output <- do.call(rbind, person_wave_rows)
    rownames(output) <- NULL
    output
  } else {
    .co_empty_person_wave()
  }
  output <- list(participant = participant, person_wave = person_wave)
  output$analysis_scope <- data.frame(
    cognition_only = TRUE,
    competing_death_included = FALSE,
    primary_b_event_ready = FALSE,
    required_primary_builder = "construct_landmark_competing_followup",
    stringsAsFactors = FALSE
  )
  class(output) <- c("charls_landmark_incident_impairment", "list")
  output
}

# Comprehensive synthetic tests; no files, participant data, or packages used.
run_cognitive_outcomes_self_tests <- function() {
  make_block <- function(age, education, n, low, high) {
    data.frame(
      score = rep(c(low, high), length.out = n),
      age = rep(age, n),
      education = rep(education, n),
      eligible = rep(TRUE, n),
      stringsAsFactors = FALSE
    )
  }
  reference <- do.call(rbind, list(
    make_block(50, "no_formal", 100, 8, 12),
    make_block(50, "primary", 60, 10, 14),
    make_block(50, "middle_or_above", 60, 14, 18),
    make_block(65, "no_formal", 40, 5, 7),
    make_block(65, "primary", 30, 7, 9),
    make_block(65, "middle_or_above", 30, 9, 11),
    make_block(75, "no_formal", 100, 6, 8),
    make_block(75, "primary", 100, 10, 12),
    make_block(75, "middle_or_above", 100, 14, 16)
  ))
  reference <- rbind(
    reference,
    data.frame(
      score = c(NA, 10, 10, 10),
      age = c(50, 50, NA, 50),
      education = c("primary", "primary", "primary", NA),
      eligible = c(TRUE, FALSE, TRUE, TRUE),
      stringsAsFactors = FALSE
    )
  )
  cutoffs <- derive_2015_cognitive_cutoffs(
    reference$score,
    reference$age,
    reference$education,
    reference$eligible
  )
  lookup <- cutoffs$cutoffs
  get_row <- function(age, education) {
    lookup[lookup$age_group == age & lookup$education_group == education,
           , drop = FALSE]
  }
  stopifnot(
    inherits(cutoffs, "charls_2015_cognitive_cutoffs"),
    nrow(lookup) == 9L,
    get_row("45_59", "no_formal")$norm_level ==
      "age_education_three_level",
    get_row("45_59", "no_formal")$reference_n == 100L,
    get_row("45_59", "primary")$norm_level ==
      "age_education_binary",
    get_row("45_59", "primary")$reference_n == 120L,
    get_row("45_59", "middle_or_above")$norm_level ==
      "age_education_binary",
    all(lookup$norm_level[lookup$age_group == "60_69"] == "age_only"),
    all(lookup$reference_n[lookup$age_group == "60_69"] == 100L),
    all(lookup$norm_level[lookup$age_group == "70_plus"] ==
          "age_education_three_level"),
    cutoffs$derivation_counts$included_n == nrow(reference) - 4L,
    !any(grepl("exposure", names(formals(derive_2015_cognitive_cutoffs))))
  )

  ages <- cognitive_age_group(c(44.999, 45, 59.999, 60, 69.999, 70, NA))
  stopifnot(identical(
    ages,
    c(NA, "45_59", "45_59", "60_69", "60_69", "70_plus", NA)
  ))
  stopifnot(identical(
    canonicalize_cognitive_education(c(
      "no formal education", "primary school", "middle school or above", NA
    )),
    c("no_formal", "primary", "middle_or_above", NA)
  ))

  boundary <- get_row("45_59", "primary")$cutoff
  applied <- apply_2015_cognitive_cutoffs(
    c(boundary, boundary + 0.01, NA, boundary),
    c(50, 50, 50, NA),
    c("primary", "primary", "primary", "primary"),
    cutoffs
  )
  stopifnot(identical(
    applied$research_defined_cognitive_impairment,
    c(TRUE, FALSE, NA, NA)
  ))
  assessment_age <- apply_2015_cognitive_cutoffs(
    c(
      get_row("45_59", "primary")$cutoff,
      get_row("60_69", "primary")$cutoff,
      get_row("70_plus", "primary")$cutoff
    ),
    c(59.999, 60, 70),
    rep("primary", 3L),
    cutoffs
  )
  stopifnot(
    identical(
      assessment_age$age_group, c("45_59", "60_69", "70_plus")
    ),
    all(assessment_age$research_defined_cognitive_impairment)
  )

  zero_sd_reference <- reference[seq_len(nrow(reference) - 4L), ]
  zero_rows <- zero_sd_reference$age == 50 &
    zero_sd_reference$education == "no_formal"
  zero_sd_reference$score[zero_rows] <- 10
  zero_sd_cutoffs <- derive_2015_cognitive_cutoffs(
    zero_sd_reference$score,
    zero_sd_reference$age,
    zero_sd_reference$education
  )
  zero_row <- zero_sd_cutoffs$cutoffs[
    zero_sd_cutoffs$cutoffs$age_group == "45_59" &
      zero_sd_cutoffs$cutoffs$education_group == "no_formal",
    , drop = FALSE
  ]
  zero_applied <- apply_2015_cognitive_cutoffs(
    10, 50, "no_formal", zero_sd_cutoffs
  )
  stopifnot(
    zero_row$norm_level == "age_education_three_level",
    zero_row$reference_sd == 0,
    is.na(zero_row$cutoff),
    zero_row$unavailable_reason == "selected_norm_sd_zero",
    is.na(zero_applied$research_defined_cognitive_impairment)
  )

  invalid_education <- try(
    apply_2015_cognitive_cutoffs(10, 50, "raw_code_1", cutoffs),
    silent = TRUE
  )
  invalid_score <- try(
    apply_2015_cognitive_cutoffs(22, 50, "primary", cutoffs),
    silent = TRUE
  )
  invalid_age <- try(cognitive_age_group(999), silent = TRUE)
  stopifnot(
    inherits(invalid_education, "try-error"),
    inherits(invalid_score, "try-error"),
    inherits(invalid_age, "try-error")
  )

  delta <- cognitive_change(c(10, NA, 5), c(8, 9, 8))
  annual <- annualized_cognitive_change(
    c(10, NA, 5), c(8, 9, 8), c(0, 0, 0), c(2, 2, 2)
  )
  combined <- compute_cognitive_change(10, 8, 0, 24, "months")
  invalid_interval <- try(
    annualized_cognitive_change(10, 8, 0, 0), silent = TRUE
  )
  stopifnot(
    isTRUE(all.equal(delta, c(-2, NA, 3))),
    isTRUE(all.equal(annual, c(-1, NA, 1.5))),
    isTRUE(all.equal(combined$cognitive_change, -2)),
    isTRUE(all.equal(combined$elapsed_years, 2)),
    isTRUE(all.equal(combined$annualized_cognitive_change, -1)),
    inherits(invalid_interval, "try-error")
  )

  baseline <- define_2015_landmark_impairment(
    c(boundary, boundary + 0.01, NA),
    c(50, 50, 50),
    rep("primary", 3L),
    cutoffs
  )
  stopifnot(
    identical(
      baseline$baseline_research_defined_cognitive_impairment,
      c(TRUE, FALSE, NA)
    ),
    identical(baseline$incident_impairment_risk_set, c(FALSE, TRUE, NA))
  )

  baseline_status <- c(TRUE, FALSE, FALSE, FALSE, FALSE, NA, FALSE)
  followup_status <- matrix(c(
    FALSE, FALSE,
    FALSE, FALSE,
    TRUE, NA,
    NA, TRUE,
    NA, NA,
    FALSE, TRUE,
    FALSE, TRUE
  ), nrow = 7L, byrow = TRUE)
  incident <- define_landmark_incident_impairment(
    baseline_status,
    followup_status,
    c(3, 5),
    c("2018", "2020")
  )
  participant <- incident$participant
  stopifnot(
    identical(
      participant$incident_impairment_risk_set,
      c(FALSE, TRUE, TRUE, TRUE, TRUE, NA, TRUE)
    ),
    identical(
      participant$incident_event,
      c(NA, FALSE, TRUE, TRUE, NA, NA, TRUE)
    ),
    participant$first_event_visit[3L] == "2018",
    participant$event_interval_start_years[3L] == 0,
    participant$first_event_visit[4L] == "2020",
    participant$event_interval_start_years[4L] == 0,
    participant$event_interval_start_years[7L] == 3,
    participant$event_interval_end_years[7L] == 5,
    participant$followup_status[5L] == "no_observed_followup",
    nrow(incident$person_wave) == 6L,
    identical(incident$analysis_scope$primary_b_event_ready, FALSE),
    max(incident$person_wave$visit_order[
      incident$person_wave$participant_row == 3L
    ]) == 1L
  )
  missing_event_time <- try(
    define_landmark_incident_impairment(
      FALSE, matrix(TRUE, nrow = 1L), matrix(NA_real_, nrow = 1L)
    ),
    silent = TRUE
  )
  unordered_time <- try(
    define_landmark_incident_impairment(
      FALSE, matrix(c(FALSE, TRUE), nrow = 1L), c(5, 3)
    ),
    silent = TRUE
  )
  stopifnot(
    inherits(missing_event_time, "try-error"),
    inherits(unordered_time, "try-error"),
    "age_at_assessment" %in% names(formals(apply_2015_cognitive_cutoffs))
  )
  invisible(TRUE)
}
