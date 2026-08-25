# Pure harmonization functions for the locked 2011 CHARLS covariates.
#
# Raw archive access and ID linkage belong in a separate builder. These
# functions perform no I/O and never infer a negative state from an unresolved
# skip or an unadministered multiple-response block.

.cv_numeric <- function(x) {
  output <- suppressWarnings(as.numeric(x))
  output[!is.finite(output)] <- NA_real_
  output
}

.cv_equal_lengths <- function(values, labels) {
  lengths <- vapply(values, length, integer(1L))
  if (length(unique(lengths)) != 1L) {
    stop(
      "Covariate inputs must have equal lengths: ",
      paste0(labels, "=", lengths, collapse = ", "), ".",
      call. = FALSE
    )
  }
  invisible(lengths[1L])
}

.cv_strict_codes <- function(x, valid, name) {
  value <- .cv_numeric(x)
  invalid <- !is.na(value) & !(value %in% valid)
  value[invalid] <- NA_real_
  attr(value, "invalid_code") <- invalid
  attr(value, "missing_reason") <- ifelse(
    invalid,
    "invalid_code",
    ifelse(is.na(value), "source_missing", "observed")
  )
  value
}

.cv_attach_qc <- function(output, cleaned) {
  attr(output, "invalid_code") <- attr(cleaned, "invalid_code", exact = TRUE)
  attr(output, "missing_reason") <-
    attr(cleaned, "missing_reason", exact = TRUE)
  output
}

.cv_route_reason <- function(observed, invalid, missing_label) {
  ifelse(
    observed,
    "observed",
    ifelse(invalid, "invalid_code", missing_label)
  )
}

.cv_logical <- function(x, name) {
  if (is.logical(x)) return(x)
  if (is.numeric(x) || is.integer(x)) {
    invalid <- !is.na(x) & !(x %in% c(0, 1))
    if (any(invalid)) {
      stop("`", name, "` must contain only 0, 1, or NA.", call. = FALSE)
    }
    return(as.logical(x))
  }
  stop("`", name, "` must be logical or coded 0/1.", call. = FALSE)
}

harmonize_age_2011 <- function(
    reported_age,
    birth_year,
    birth_month,
    interview_year,
    interview_month) {
  values <- lapply(
    list(reported_age, birth_year, birth_month, interview_year, interview_month),
    .cv_numeric
  )
  n <- .cv_equal_lengths(
    values,
    c(
      "reported_age", "birth_year", "birth_month", "interview_year",
      "interview_month"
    )
  )
  reported_raw <- values[[1L]]
  reported <- reported_raw
  reported[reported < 0 | reported > 120] <- NA_real_
  birth_y <- values[[2L]]
  birth_m <- values[[3L]]
  interview_y <- values[[4L]]
  interview_m <- values[[5L]]
  valid_date <- !is.na(birth_y) & !is.na(birth_m) &
    !is.na(interview_y) & !is.na(interview_m) &
    birth_y >= 1800 & birth_y <= interview_y &
    birth_m %in% 1:12 & interview_y >= 1900 & interview_y <= 2100 &
    interview_m %in% 1:12
  derived <- rep(NA_real_, n)
  derived[valid_date] <- interview_y[valid_date] - birth_y[valid_date] -
    as.integer(interview_m[valid_date] < birth_m[valid_date])
  derived[derived < 0 | derived > 120] <- NA_real_
  age <- reported
  fallback <- is.na(age) & !is.na(derived)
  age[fallback] <- derived[fallback]
  reported_invalid <- !is.na(reported_raw) & is.na(reported)
  missing_reason <- rep("observed", n)
  missing_reason[is.na(age) & reported_invalid] <-
    "reported_age_invalid_and_dob_unavailable"
  missing_reason[is.na(age) & !reported_invalid & is.na(reported_raw)] <-
    "reported_age_and_dob_unavailable"
  data.frame(
    age_2011 = age,
    age_source = ifelse(
      !is.na(reported), "reported_age",
      ifelse(!is.na(derived), "dob_interview_date", "unavailable")
    ),
    age_reported_derived_discordant =
      !is.na(reported) & !is.na(derived) & abs(reported - derived) > 1,
    age_reported_invalid = reported_invalid,
    age_dob_date_valid = valid_date,
    age_missing_reason = missing_reason,
    stringsAsFactors = FALSE
  )
}

harmonize_sex <- function(x) {
  value <- .cv_strict_codes(x, 1:2, "sex")
  output <- factor(
    ifelse(value == 1, "male", ifelse(value == 2, "female", NA)),
    levels = c("male", "female")
  )
  .cv_attach_qc(output, value)
}

harmonize_education_2011 <- function(x) {
  value <- .cv_strict_codes(x, 1:11, "education")
  group <- rep(NA_character_, length(value))
  group[value == 1] <- "no_formal"
  group[value %in% 2:4] <- "primary"
  group[value %in% 5:11] <- "middle_or_above"
  data.frame(
    education_code = as.integer(value),
    education_group = group,
    education_invalid_code = attr(value, "invalid_code", exact = TRUE),
    education_missing_reason =
      attr(value, "missing_reason", exact = TRUE),
    stringsAsFactors = FALSE
  )
}

harmonize_urban_nbs <- function(x) {
  value <- .cv_strict_codes(x, 0:1, "urban_nbs")
  output <- factor(
    ifelse(value == 1, "urban", ifelse(value == 0, "rural", NA)),
    levels = c("rural", "urban")
  )
  .cv_attach_qc(output, value)
}

harmonize_marital_2011 <- function(x) {
  value <- .cv_strict_codes(x, 1:6, "marital_status")
  status <- c(
    "spouse_present", "spouse_temporarily_away", "separated", "divorced",
    "widowed", "never_married"
  )
  data.frame(
    marital_status = factor(status[value], levels = status),
    partnered = ifelse(
      value %in% 1:2, TRUE, ifelse(value %in% 3:6, FALSE, NA)
    ),
    marital_invalid_code = attr(value, "invalid_code", exact = TRUE),
    marital_missing_reason = attr(value, "missing_reason", exact = TRUE),
    stringsAsFactors = FALSE
  )
}

harmonize_smoking_2011 <- function(ever_smoked, still_smoking) {
  ever <- .cv_strict_codes(ever_smoked, 1:2, "ever_smoked")
  still <- .cv_strict_codes(still_smoking, 1:2, "still_smoking")
  .cv_equal_lengths(list(ever, still), c("ever_smoked", "still_smoking"))
  status <- rep(NA_character_, length(ever))
  status[ever == 2] <- "never"
  status[ever == 1 & still == 1] <- "current"
  status[ever == 1 & still == 2] <- "former"
  output <- factor(status, levels = c("never", "former", "current"))
  ever_invalid <- attr(ever, "invalid_code", exact = TRUE)
  still_invalid <- attr(still, "invalid_code", exact = TRUE)
  relevant_still <- !is.na(ever) & ever == 1
  route_invalid <- ever_invalid | (relevant_still & still_invalid)
  route_contradiction <- !is.na(ever) & ever == 2 & !is.na(still)
  attr(output, "invalid_code") <- route_invalid
  attr(output, "route_contradiction") <- route_contradiction
  attr(output, "missing_reason") <- .cv_route_reason(
    !is.na(status),
    route_invalid,
    ifelse(
      is.na(ever),
      "ever_smoked_missing",
      "still_smoking_missing"
    )
  )
  output
}

harmonize_alcohol_2011 <- function(current_frequency, prior_frequency) {
  current <- .cv_strict_codes(current_frequency, 1:3, "current_frequency")
  prior <- .cv_strict_codes(prior_frequency, 1:3, "prior_frequency")
  .cv_equal_lengths(
    list(current, prior), c("current_frequency", "prior_frequency")
  )
  status <- rep(NA_character_, length(current))
  status[current == 1] <- "more_than_monthly"
  status[current == 2] <- "less_than_monthly"
  status[current == 3 & prior == 1] <- "never"
  status[current == 3 & prior %in% 2:3] <- "former"
  output <- factor(
    status,
    levels = c("never", "former", "less_than_monthly", "more_than_monthly")
  )
  current_invalid <- attr(current, "invalid_code", exact = TRUE)
  prior_invalid <- attr(prior, "invalid_code", exact = TRUE)
  relevant_prior <- !is.na(current) & current == 3
  route_invalid <- current_invalid | (relevant_prior & prior_invalid)
  attr(output, "invalid_code") <- route_invalid
  attr(output, "missing_reason") <- .cv_route_reason(
    !is.na(status),
    route_invalid,
    ifelse(
      is.na(current),
      "current_frequency_missing",
      "prior_frequency_missing"
    )
  )
  output
}

score_cesd10 <- function(data, columns = sprintf("dc%03d", 9:18)) {
  missing <- setdiff(columns, names(data))
  if (length(missing)) {
    stop("CESD-10 columns are missing: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  matrix <- as.matrix(data[, columns, drop = FALSE])
  storage.mode(matrix) <- "numeric"
  valid <- !is.na(matrix) & matrix >= 1 & matrix <= 4 &
    matrix == floor(matrix)
  invalid <- !is.na(matrix) & !valid
  complete <- rowSums(valid) == length(columns)
  item_scores <- matrix - 1
  positive <- match(c("dc013", "dc016"), columns)
  if (anyNA(positive)) {
    stop("CESD-10 scoring requires positive items dc013 and dc016.",
         call. = FALSE)
  }
  item_scores[, positive] <- 3 - item_scores[, positive, drop = FALSE]
  score <- rowSums(item_scores)
  score[!complete] <- NA_real_
  data.frame(
    cesd10 = score,
    cesd10_complete = complete,
    cesd10_items_observed = rowSums(valid),
    cesd10_any_invalid_item = rowSums(invalid) > 0L,
    cesd10_missing_reason = ifelse(
      complete,
      "observed",
      ifelse(rowSums(invalid) > 0L, "invalid_item_code", "incomplete_items")
    ),
    stringsAsFactors = FALSE
  )
}

score_adl <- function(data, columns = sprintf("db%03d", 10:15)) {
  missing <- setdiff(columns, names(data))
  if (length(missing)) {
    stop("ADL columns are missing: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  matrix <- as.matrix(data[, columns, drop = FALSE])
  storage.mode(matrix) <- "numeric"
  valid <- !is.na(matrix) & matrix >= 1 & matrix <= 4 &
    matrix == floor(matrix)
  invalid <- !is.na(matrix) & !valid
  complete <- rowSums(valid) == length(columns)
  limitation_count <- rowSums(!is.na(matrix) & matrix >= 2 & matrix <= 4)
  severity <- rowSums(matrix - 1)
  limitation_count[!complete] <- NA_real_
  severity[!complete] <- NA_real_
  any_limitation <- limitation_count > 0
  any_limitation[!complete] <- NA
  data.frame(
    adl_limitation_count = limitation_count,
    adl_severity_sum = severity,
    adl_any_limitation = any_limitation,
    adl_complete = complete,
    adl_items_observed = rowSums(valid),
    adl_any_invalid_item = rowSums(invalid) > 0L,
    adl_missing_reason = ifelse(
      complete,
      "observed",
      ifelse(rowSums(invalid) > 0L, "invalid_item_code", "incomplete_items")
    ),
    stringsAsFactors = FALSE
  )
}

harmonize_diagnosis <- function(x) {
  value <- .cv_strict_codes(x, 1:2, "diagnosis")
  ifelse(value == 1, TRUE, ifelse(value == 2, FALSE, NA))
}

.cv_multiselect <- function(data, option_numbers, none_option = NULL) {
  if (!is.data.frame(data) || ncol(data) != length(option_numbers)) {
    stop("Multiple-response data and option numbers are incompatible.",
         call. = FALSE)
  }
  option_numbers <- .cv_numeric(option_numbers)
  if (
    anyNA(option_numbers) || any(option_numbers <= 0) ||
      any(option_numbers != floor(option_numbers)) || anyDuplicated(option_numbers)
  ) {
    stop("Option numbers must be unique positive integers.", call. = FALSE)
  }
  matrix <- as.matrix(data)
  storage.mode(matrix) <- "numeric"
  option_matrix <- matrix(
    rep(option_numbers, each = nrow(matrix)),
    nrow = nrow(matrix), ncol = ncol(matrix)
  )
  zero_code <- !is.na(matrix) & matrix == 0
  invalid <- !is.na(matrix) & matrix != option_matrix
  selected <- !is.na(matrix) & matrix == option_matrix
  any_selected <- rowSums(selected) > 0
  none_selected <- rep(FALSE, nrow(matrix))
  if (!is.null(none_option)) {
    none_column <- match(none_option, option_numbers)
    if (is.na(none_column)) stop("The none option has no source column.",
                                 call. = FALSE)
    none_selected <- selected[, none_column]
  }
  substantive_selected <- any_selected & !none_selected
  contradiction <- none_selected & rowSums(selected) > 1L
  block_observed <- rowSums(!is.na(matrix) & !zero_code) > 0L
  invalid_row <- rowSums(invalid) > 0L
  valid_response <- any_selected & !invalid_row & !contradiction
  list(
    selected = selected,
    invalid = invalid_row,
    zero_code = rowSums(zero_code) > 0L,
    block_observed = block_observed,
    none_selected = none_selected,
    substantive_selected = substantive_selected,
    contradiction = contradiction,
    valid_response = valid_response
  )
}

score_condition_medication <- function(
    data,
    option_numbers,
    medication_options,
    none_option,
    diagnosis) {
  diagnosis <- .cv_logical(diagnosis, "diagnosis")
  if (nrow(data) != length(diagnosis)) {
    stop("Treatment rows must match diagnosis length.", call. = FALSE)
  }
  decoded <- .cv_multiselect(data, option_numbers, none_option)
  medication_columns <- match(medication_options, option_numbers)
  if (anyNA(medication_columns)) {
    stop("Medication options are absent from the option-number map.",
         call. = FALSE)
  }
  medication_selected <- rowSums(
    decoded$selected[, medication_columns, drop = FALSE]
  ) > 0L
  other_columns <- setdiff(
    seq_along(option_numbers),
    c(medication_columns, match(none_option, option_numbers))
  )
  other_selected <- if (length(other_columns)) {
    rowSums(decoded$selected[, other_columns, drop = FALSE]) > 0L
  } else {
    rep(FALSE, length(diagnosis))
  }
  diagnosed_positive <- !is.na(diagnosis) & diagnosis
  diagnosed_negative <- !is.na(diagnosis) & !diagnosis
  valid_positive <- diagnosed_positive & decoded$valid_response
  treated <- rep(NA, length(diagnosis))
  treated[diagnosed_negative] <- FALSE
  treated[valid_positive] <- medication_selected[valid_positive]
  status <- rep("unresolved", length(diagnosis))
  status[diagnosed_negative] <- "not_diagnosed"
  status[diagnosed_positive & decoded$invalid] <- "invalid_option_code"
  status[diagnosed_positive & decoded$contradiction] <-
    "contradictory_none_and_treatment"
  status[valid_positive & medication_selected] <- "pharmacologic_treatment"
  status[valid_positive & !medication_selected & decoded$none_selected] <-
    "none_listed"
  status[valid_positive & !medication_selected & other_selected] <-
    "other_treatment"
  unresolved <- diagnosed_positive & !valid_positive
  none_selected <- rep(NA, length(diagnosis))
  other_treatment <- rep(NA, length(diagnosis))
  none_selected[diagnosed_negative] <- FALSE
  other_treatment[diagnosed_negative] <- FALSE
  none_selected[valid_positive] <- decoded$none_selected[valid_positive]
  other_treatment[valid_positive] <- other_selected[valid_positive]
  data.frame(
    pharmacologic_treatment = treated,
    treatment_status = status,
    treatment_block_observed = decoded$block_observed,
    treatment_valid_response = decoded$valid_response,
    treatment_none_selected = none_selected,
    other_treatment_selected = other_treatment,
    treatment_unresolved = unresolved,
    treatment_invalid_option_code = diagnosed_positive & decoded$invalid,
    treatment_contradiction = diagnosed_positive & decoded$contradiction,
    treatment_block_invalid_option_code = decoded$invalid,
    treatment_block_contradiction = decoded$contradiction,
    treatment_zero_code = decoded$zero_code,
    stringsAsFactors = FALSE
  )
}

score_social_participation <- function(
    data,
    option_numbers = 1:12,
    none_option = 12L) {
  decoded <- .cv_multiselect(data, option_numbers, none_option)
  any_participation <- decoded$substantive_selected
  available <- decoded$block_observed & !decoded$invalid &
    !decoded$contradiction &
    (decoded$substantive_selected | decoded$none_selected)
  any_participation[!available] <- NA
  data.frame(
    social_participation_any = any_participation,
    social_participation_available = available,
    social_participation_contradiction = decoded$contradiction,
    social_participation_invalid_option_code = decoded$invalid,
    social_participation_block_observed = decoded$block_observed,
    social_participation_zero_code = decoded$zero_code,
    social_participation_missing_reason = ifelse(
      available,
      "observed",
      ifelse(
        decoded$contradiction,
        "contradictory_none_and_participation",
        ifelse(
          decoded$invalid,
          "invalid_option_code",
          "unobserved_response_block"
        )
      )
    ),
    stringsAsFactors = FALSE
  )
}

harmonize_sleep_hours <- function(x) {
  raw <- .cv_numeric(x)
  invalid <- !is.na(raw) & (raw < 0 | raw > 24)
  value <- raw
  value[invalid] <- NA_real_
  attr(value, "invalid_code") <- invalid
  attr(value, "missing_reason") <- ifelse(
    invalid,
    "outside_0_24_hours",
    ifelse(is.na(value), "source_missing", "observed")
  )
  value
}

harmonize_sensory_rating <- function(x) {
  value <- .cv_strict_codes(x, 1:5, "sensory_rating")
  labels <- c("excellent", "very_good", "good", "fair", "poor")
  data.frame(
    sensory_rating = factor(labels[value], levels = labels, ordered = TRUE),
    fair_or_poor = ifelse(
      value %in% 4:5, TRUE, ifelse(value %in% 1:3, FALSE, NA)
    ),
    sensory_invalid_code = attr(value, "invalid_code", exact = TRUE),
    sensory_missing_reason = attr(value, "missing_reason", exact = TRUE),
    stringsAsFactors = FALSE
  )
}

score_durable_assets <- function(
    data,
    option_numbers = 1:18,
    none_option = 18L) {
  decoded <- .cv_multiselect(data, option_numbers, none_option)
  substantive_columns <- which(option_numbers != none_option)
  count <- rowSums(decoded$selected[, substantive_columns, drop = FALSE])
  available <- decoded$block_observed & !decoded$invalid &
    !decoded$contradiction &
    (decoded$substantive_selected | decoded$none_selected)
  count[!available] <- NA_real_
  data.frame(
    durable_asset_count = count,
    durable_asset_available = available,
    durable_asset_contradiction = decoded$contradiction,
    durable_asset_invalid_option_code = decoded$invalid,
    durable_asset_block_observed = decoded$block_observed,
    durable_asset_zero_code = decoded$zero_code,
    durable_asset_missing_reason = ifelse(
      available,
      "observed",
      ifelse(
        decoded$contradiction,
        "contradictory_none_and_assets",
        ifelse(
          decoded$invalid,
          "invalid_option_code",
          "unobserved_response_block"
        )
      )
    ),
    stringsAsFactors = FALSE
  )
}

run_covariate_harmonization_self_tests <- function() {
  age <- harmonize_age_2011(
    c(55, 999, NA), c(1950, 1950, 1960), c(6, 6, 13),
    c(2011, 2011, 2011), c(7, 7, 7)
  )
  stopifnot(
    age$age_2011[1L] == 55,
    age$age_2011[2L] == 61,
    is.na(age$age_2011[3L]),
    identical(as.character(harmonize_sex(c(1, 2, 9))),
              c("male", "female", NA))
  )
  education <- harmonize_education_2011(c(1, 2, 4, 5, 11, 12))
  stopifnot(identical(
    education$education_group,
    c(
      "no_formal", "primary", "primary", "middle_or_above",
      "middle_or_above", NA
    )
  ))
  stopifnot(
    identical(
      as.character(harmonize_smoking_2011(c(2, 1, 1, 1), c(NA, 1, 2, NA))),
      c("never", "current", "former", NA)
    ),
    identical(
      as.character(harmonize_alcohol_2011(c(1, 2, 3, 3, 3), c(NA, NA, 1, 2, NA))),
      c(
        "more_than_monthly", "less_than_monthly", "never", "former", NA
      )
    )
  )
  cesd <- as.data.frame(matrix(rep(1, 20), nrow = 2L))
  names(cesd) <- sprintf("dc%03d", 9:18)
  cesd[2L, "dc010"] <- 99
  scored_cesd <- score_cesd10(cesd)
  stopifnot(scored_cesd$cesd10[1L] == 6, is.na(scored_cesd$cesd10[2L]))
  adl <- as.data.frame(matrix(c(rep(1, 6), 1, 2, 1, 1, 1, 1), nrow = 2L,
                              byrow = TRUE))
  names(adl) <- sprintf("db%03d", 10:15)
  scored_adl <- score_adl(adl)
  stopifnot(
    identical(scored_adl$adl_any_limitation, c(FALSE, TRUE)),
    identical(harmonize_diagnosis(c(1, 2, 9)), c(TRUE, FALSE, NA))
  )
  treatment <- data.frame(s1 = c(1, NA, 1), s2 = c(NA, NA, NA),
                          s3 = c(NA, 3, 3))
  medication <- score_condition_medication(
    treatment, 1:3, 1:2, 3, c(TRUE, TRUE, TRUE)
  )
  stopifnot(
    identical(
      medication$treatment_status,
      c(
        "pharmacologic_treatment", "none_listed",
        "contradictory_none_and_treatment"
      )
    )
  )
  social <- data.frame(matrix(NA_real_, nrow = 3, ncol = 12))
  names(social) <- paste0("s", 1:12)
  social[1L, 1L] <- 1
  social[2L, 12L] <- 12
  social[3L, c(1L, 12L)] <- c(1, 12)
  scored_social <- score_social_participation(social)
  stopifnot(identical(
    scored_social$social_participation_any, c(TRUE, FALSE, NA)
  ))
  assets <- data.frame(matrix(NA_real_, nrow = 3, ncol = 18))
  names(assets) <- paste0("s", 1:18)
  assets[1L, c(1L, 3L)] <- c(1, 3)
  assets[2L, 18L] <- 18
  assets[3L, c(1L, 18L)] <- c(1, 18)
  scored_assets <- score_durable_assets(assets)
  stopifnot(identical(scored_assets$durable_asset_count, c(2, 0, NA)))

  # A partially observed date must be unavailable, not an NA logical index
  # that aborts vectorized cohort construction.
  age_partial <- harmonize_age_2011(
    c(60, NA), c(1951, NA), c(6, 6), c(2011, 2011), c(7, 7)
  )
  stopifnot(
    age_partial$age_2011[1L] == 60,
    is.na(age_partial$age_2011[2L]),
    !age_partial$age_dob_date_valid[2L]
  )

  # Zero is not an option-code response. It cannot turn an unresolved
  # diagnosis-positive treatment block into an untreated state.
  zero_block <- data.frame(s1 = 0, s2 = 0, s3 = 0)
  zero_decoded <- .cv_multiselect(zero_block, 1:3, 3)
  zero_medication <- score_condition_medication(
    zero_block, 1:3, 1:2, 3, TRUE
  )
  stopifnot(
    zero_decoded$invalid,
    !zero_decoded$block_observed,
    is.na(zero_medication$pharmacologic_treatment),
    zero_medication$treatment_unresolved,
    zero_medication$treatment_status == "invalid_option_code"
  )

  # Treatment routing is diagnosis-first and keeps a valid other-treatment
  # response distinct from both an explicit none response and an unresolved
  # block.
  routing <- data.frame(
    s1 = c(2, NA, NA, NA), s2 = c(NA, NA, NA, 2),
    s3 = c(NA, 3, NA, NA)
  )
  routed <- score_condition_medication(
    routing, 1:3, 1, 3, c(FALSE, TRUE, TRUE, TRUE)
  )
  stopifnot(
    routed$treatment_status[1L] == "not_diagnosed",
    !routed$pharmacologic_treatment[1L],
    routed$treatment_block_invalid_option_code[1L],
    !routed$treatment_invalid_option_code[1L],
    routed$treatment_status[2L] == "none_listed",
    routed$treatment_none_selected[2L],
    routed$treatment_status[3L] == "unresolved",
    routed$treatment_unresolved[3L],
    routed$treatment_status[4L] == "other_treatment",
    routed$other_treatment_selected[4L]
  )
  invisible(TRUE)
}
