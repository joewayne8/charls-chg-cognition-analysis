# In-memory construction of the locked 2011 baseline covariate panel.
#
# The public archive-backed builder reads only mapped columns and writes
# nothing. Participant keys remain in memory; aggregate QC functions never
# return a key or participant row.

.bp_require_dependencies <- function() {
  required <- c(
    "charls_convert_2011_ids", "charls_2011_id_to_panel",
    "charls_2011_household_id_to_panel", "charls_normalize_fixed_id",
    "harmonize_age_2011", "harmonize_sex", "harmonize_education_2011",
    "harmonize_urban_nbs", "harmonize_marital_2011",
    "harmonize_smoking_2011", "harmonize_alcohol_2011", "score_cesd10",
    "score_adl", "harmonize_diagnosis", "score_condition_medication",
    "score_social_participation", "harmonize_sleep_hours",
    "harmonize_sensory_rating", "score_durable_assets"
  )
  missing <- required[!vapply(
    required, exists, logical(1L), mode = "function", inherits = TRUE
  )]
  if (length(missing)) {
    stop(
      "Source archive_io.R and covariate_harmonization.R before this file; ",
      "missing: ", paste(missing, collapse = ", "), call. = FALSE
    )
  }
  invisible(TRUE)
}

.bp_assert_columns <- function(data, columns, label) {
  if (!is.data.frame(data)) stop(label, " must be a data.frame.", call. = FALSE)
  missing <- setdiff(unique(columns), names(data))
  if (length(missing)) {
    stop(label, " is missing: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  invisible(TRUE)
}

.bp_assert_unique <- function(x, label) {
  if (anyNA(x) || any(!nzchar(x)) || anyDuplicated(x)) {
    stop(label, " must be complete and unique.", call. = FALSE)
  }
  invisible(TRUE)
}

.bp_qc_attribute <- function(x, attribute, default = NA) {
  value <- attr(x, attribute, exact = TRUE)
  if (is.null(value)) value <- rep(default, length(x))
  if (length(value) != length(x)) {
    stop(
      "QC attribute `", attribute, "` has length ", length(value),
      "; expected ", length(x), ".",
      call. = FALSE
    )
  }
  value
}

.bp_strip_qc_attributes <- function(x) {
  attr(x, "invalid_code") <- NULL
  attr(x, "missing_reason") <- NULL
  attr(x, "route_contradiction") <- NULL
  x
}

.bp_align <- function(base_key, source, source_key, columns, label) {
  .bp_assert_unique(source[[source_key]], paste0(label, " key"))
  index <- match(base_key, source[[source_key]])
  output <- source[index, columns, drop = FALSE]
  rownames(output) <- NULL
  list(data = output, matched = !is.na(index))
}

.bp_standardize_sources <- function(
    demographic, health, interview, area, household, map) {
  .bp_require_dependencies()
  dem_map <- map$demographic
  .bp_assert_columns(demographic, unname(dem_map), "2011 demographic")
  converted <- charls_convert_2011_ids(
    demographic[[dem_map[["id"]]]],
    demographic[[dem_map[["household_id"]]]],
    strict = TRUE
  )
  community <- charls_normalize_fixed_id(
    demographic[[dem_map[["community_id"]]]], 7L, strict = TRUE,
    name = "2011 demographic communityID"
  )
  base <- data.frame(
    ID = converted$ID,
    householdID = converted$householdID,
    communityID = community,
    age_reported = demographic[[dem_map[["age_reported"]]]],
    birth_year = demographic[[dem_map[["birth_year"]]]],
    birth_month = demographic[[dem_map[["birth_month"]]]],
    sex_raw = demographic[[dem_map[["sex"]]]],
    education_raw = demographic[[dem_map[["education"]]]],
    hukou_raw = demographic[[dem_map[["hukou"]]]],
    marital_raw = demographic[[dem_map[["marital"]]]],
    stringsAsFactors = FALSE
  )
  .bp_assert_unique(base$ID, "2011 demographic ID")

  health_columns <- unique(c(
    unname(map$health_simple), map$cesd10, map$adl,
    unname(map$diagnoses), unlist(map$medications, use.names = FALSE),
    map$social_participation
  ))
  .bp_assert_columns(health, health_columns, "2011 health")
  health_std <- health[, health_columns, drop = FALSE]
  names(health_std)[names(health_std) == map$health_simple[["id"]]] <- "ID"
  health_std$ID <- charls_2011_id_to_panel(health_std$ID, strict = TRUE)
  .bp_assert_unique(health_std$ID, "2011 health ID")

  .bp_assert_columns(interview, unname(map$interview), "2011 interview date")
  interview_id_raw <- charls_normalize_fixed_id(
    interview[[map$interview[["id"]]]], 11L, strict = FALSE,
    name = "2011 interview-date ID"
  )
  interview_invalid_key <- is.na(interview_id_raw)
  interview_std <- data.frame(
    ID = charls_2011_id_to_panel(
      interview_id_raw[!interview_invalid_key], strict = TRUE
    ),
    interview_year = interview[[map$interview[["interview_year"]]]][
      !interview_invalid_key
    ],
    interview_month = interview[[map$interview[["interview_month"]]]][
      !interview_invalid_key
    ],
    stringsAsFactors = FALSE
  )
  .bp_assert_unique(interview_std$ID, "2011 interview-date ID")

  .bp_assert_columns(area, unname(map$area), "2011 PSU area")
  area_std <- data.frame(
    communityID = charls_normalize_fixed_id(
      area[[map$area[["community_id"]]]], 7L, strict = TRUE,
      name = "2011 PSU communityID"
    ),
    urban_nbs_raw = area[[map$area[["urban_nbs"]]]],
    area_type_raw = area[[map$area[["area_type"]]]],
    stringsAsFactors = FALSE
  )
  .bp_assert_unique(area_std$communityID, "2011 PSU communityID")

  hh_columns <- c(map$household$household_id, map$household$durable_assets)
  .bp_assert_columns(household, hh_columns, "2011 household income")
  household_std <- household[, hh_columns, drop = FALSE]
  names(household_std)[names(household_std) == map$household$household_id] <-
    "householdID"
  household_std$householdID <- charls_2011_household_id_to_panel(
    household_std$householdID, strict = TRUE
  )
  .bp_assert_unique(household_std$householdID, "2011 household-income ID")

  source_key_qc <- data.frame(
    source = c(
      "demographic", "health", "interview_date", "PSU_area",
      "household_income"
    ),
    source_records_n = c(
      nrow(demographic), nrow(health), nrow(interview), nrow(area),
      nrow(household)
    ),
    invalid_key_rows_n = c(0L, 0L, sum(interview_invalid_key), 0L, 0L),
    stringsAsFactors = FALSE
  )
  list(
    demographic = base,
    health = health_std,
    interview = interview_std,
    area = area_std,
    household = household_std,
    source_key_qc = source_key_qc
  )
}

build_covariate_panel_from_frames <- function(
    demographic, health, interview, area, household, map) {
  standardized <- .bp_standardize_sources(
    demographic, health, interview, area, household, map
  )
  base <- standardized$demographic
  health_columns <- setdiff(names(standardized$health), "ID")
  health_aligned <- .bp_align(
    base$ID, standardized$health, "ID", health_columns, "health"
  )
  interview_aligned <- .bp_align(
    base$ID, standardized$interview, "ID",
    c("interview_year", "interview_month"), "interview date"
  )
  area_aligned <- .bp_align(
    base$communityID, standardized$area, "communityID",
    c("urban_nbs_raw", "area_type_raw"), "PSU area"
  )
  asset_columns <- map$household$durable_assets
  household_aligned <- .bp_align(
    base$householdID, standardized$household, "householdID",
    asset_columns, "household income"
  )

  age <- harmonize_age_2011(
    base$age_reported, base$birth_year, base$birth_month,
    interview_aligned$data$interview_year,
    interview_aligned$data$interview_month
  )
  sex <- harmonize_sex(base$sex_raw)
  education <- harmonize_education_2011(base$education_raw)
  urban <- harmonize_urban_nbs(area_aligned$data$urban_nbs_raw)
  marital <- harmonize_marital_2011(base$marital_raw)
  health_data <- health_aligned$data
  simple <- map$health_simple
  smoking <- harmonize_smoking_2011(
    health_data[[simple[["ever_smoked"]]]],
    health_data[[simple[["still_smoking"]]]]
  )
  alcohol <- harmonize_alcohol_2011(
    health_data[[simple[["alcohol_current"]]]],
    health_data[[simple[["alcohol_prior"]]]]
  )
  cesd <- score_cesd10(health_data, map$cesd10)
  adl <- score_adl(health_data, map$adl)
  diagnosis <- lapply(
    map$diagnoses,
    function(variable) harmonize_diagnosis(health_data[[variable]])
  )
  diagnosis_qc <- lapply(
    map$diagnoses,
    function(variable) .cv_strict_codes(
      health_data[[variable]], 1:2, paste0("diagnosis_", variable)
    )
  )
  medication_specs <- list(
    hypertension = list(options = 1:3, medication = 1:2, none = 3L),
    diabetes = list(options = 1:4, medication = 1:3, none = 4L),
    heart_problems = list(options = 1:4, medication = 1:2, none = 4L),
    stroke = list(options = 1:6, medication = 1:2, none = 6L),
    memory_related_disease = list(
      options = 1:4, medication = 1:2, none = 4L
    )
  )
  medication <- lapply(names(medication_specs), function(condition) {
    specification <- medication_specs[[condition]]
    score_condition_medication(
      health_data[, map$medications[[condition]], drop = FALSE],
      specification$options,
      specification$medication,
      specification$none,
      diagnosis[[condition]]
    )
  })
  names(medication) <- names(medication_specs)
  social <- score_social_participation(
    health_data[, map$social_participation, drop = FALSE]
  )
  distance_vision <- harmonize_sensory_rating(
    health_data[[simple[["distance_vision"]]]]
  )
  near_vision <- harmonize_sensory_rating(
    health_data[[simple[["near_vision"]]]]
  )
  hearing <- harmonize_sensory_rating(
    health_data[[simple[["hearing"]]]]
  )
  hearing_aid <- harmonize_diagnosis(
    health_data[[simple[["hearing_aid"]]]]
  )
  hearing_aid_qc <- .cv_strict_codes(
    health_data[[simple[["hearing_aid"]]]], 1:2, "hearing_aid"
  )
  sleep <- harmonize_sleep_hours(
    health_data[[simple[["sleep_hours"]]]]
  )
  assets <- score_durable_assets(household_aligned$data)
  hukou <- .cv_strict_codes(base$hukou_raw, 1:4, "hukou")
  hukou_labels <- c(
    "agricultural", "non_agricultural", "unified_residence", "no_hukou"
  )

  panel <- data.frame(
    ID = base$ID,
    householdID = base$householdID,
    communityID = base$communityID,
    age_2011 = age$age_2011,
    age_source = age$age_source,
    age_reported_derived_discordant = age$age_reported_derived_discordant,
    age_reported_invalid = age$age_reported_invalid,
    age_dob_date_valid = age$age_dob_date_valid,
    age_missing_reason = age$age_missing_reason,
    sex = .bp_strip_qc_attributes(sex),
    sex_invalid_code = .bp_qc_attribute(sex, "invalid_code", FALSE),
    sex_missing_reason = .bp_qc_attribute(
      sex, "missing_reason", "source_missing"
    ),
    education_code = education$education_code,
    education_group = education$education_group,
    education_invalid_code = education$education_invalid_code,
    education_missing_reason = education$education_missing_reason,
    urban_residence = .bp_strip_qc_attributes(urban),
    urban_residence_invalid_code = .bp_qc_attribute(
      urban, "invalid_code", FALSE
    ),
    urban_residence_missing_reason = .bp_qc_attribute(
      urban, "missing_reason", "source_missing"
    ),
    area_type = .cv_numeric(area_aligned$data$area_type_raw),
    hukou = factor(hukou_labels[hukou], levels = hukou_labels),
    hukou_invalid_code = attr(hukou, "invalid_code", exact = TRUE),
    hukou_missing_reason = attr(hukou, "missing_reason", exact = TRUE),
    marital_status = marital$marital_status,
    partnered = marital$partnered,
    marital_invalid_code = marital$marital_invalid_code,
    marital_missing_reason = marital$marital_missing_reason,
    smoking = .bp_strip_qc_attributes(smoking),
    smoking_invalid_code = .bp_qc_attribute(
      smoking, "invalid_code", FALSE
    ),
    smoking_route_contradiction = .bp_qc_attribute(
      smoking, "route_contradiction", FALSE
    ),
    smoking_missing_reason = .bp_qc_attribute(
      smoking, "missing_reason", "route_unresolved"
    ),
    alcohol = .bp_strip_qc_attributes(alcohol),
    alcohol_invalid_code = .bp_qc_attribute(
      alcohol, "invalid_code", FALSE
    ),
    alcohol_missing_reason = .bp_qc_attribute(
      alcohol, "missing_reason", "route_unresolved"
    ),
    cesd10 = cesd$cesd10,
    cesd10_complete = cesd$cesd10_complete,
    cesd10_items_observed = cesd$cesd10_items_observed,
    cesd10_any_invalid_item = cesd$cesd10_any_invalid_item,
    cesd10_missing_reason = cesd$cesd10_missing_reason,
    adl_limitation_count = adl$adl_limitation_count,
    adl_severity_sum = adl$adl_severity_sum,
    adl_any_limitation = adl$adl_any_limitation,
    adl_complete = adl$adl_complete,
    adl_items_observed = adl$adl_items_observed,
    adl_any_invalid_item = adl$adl_any_invalid_item,
    adl_missing_reason = adl$adl_missing_reason,
    hypertension = diagnosis$hypertension,
    diabetes = diagnosis$diabetes,
    heart_problems = diagnosis$heart_problems,
    stroke = diagnosis$stroke,
    memory_related_disease = diagnosis$memory_related_disease,
    antihypertensive_medication =
      medication$hypertension$pharmacologic_treatment,
    diabetes_medication = medication$diabetes$pharmacologic_treatment,
    heart_medication = medication$heart_problems$pharmacologic_treatment,
    stroke_medication = medication$stroke$pharmacologic_treatment,
    memory_disease_medication =
      medication$memory_related_disease$pharmacologic_treatment,
    social_participation_any = social$social_participation_any,
    social_participation_available =
      social$social_participation_available,
    social_participation_contradiction =
      social$social_participation_contradiction,
    social_participation_invalid_option_code =
      social$social_participation_invalid_option_code,
    social_participation_block_observed =
      social$social_participation_block_observed,
    social_participation_zero_code = social$social_participation_zero_code,
    social_participation_missing_reason =
      social$social_participation_missing_reason,
    sleep_hours = .bp_strip_qc_attributes(sleep),
    sleep_hours_invalid = .bp_qc_attribute(sleep, "invalid_code", FALSE),
    sleep_hours_missing_reason = .bp_qc_attribute(
      sleep, "missing_reason", "source_missing"
    ),
    distance_vision_fair_or_poor = distance_vision$fair_or_poor,
    distance_vision_invalid_code = distance_vision$sensory_invalid_code,
    distance_vision_missing_reason = distance_vision$sensory_missing_reason,
    near_vision_fair_or_poor = near_vision$fair_or_poor,
    near_vision_invalid_code = near_vision$sensory_invalid_code,
    near_vision_missing_reason = near_vision$sensory_missing_reason,
    hearing_fair_or_poor = hearing$fair_or_poor,
    hearing_invalid_code = hearing$sensory_invalid_code,
    hearing_missing_reason = hearing$sensory_missing_reason,
    hearing_aid = hearing_aid,
    hearing_aid_invalid_code = .bp_qc_attribute(
      hearing_aid_qc, "invalid_code", FALSE
    ),
    hearing_aid_missing_reason = .bp_qc_attribute(
      hearing_aid_qc, "missing_reason", "source_missing"
    ),
    durable_asset_count = assets$durable_asset_count,
    durable_asset_available = assets$durable_asset_available,
    durable_asset_contradiction = assets$durable_asset_contradiction,
    durable_asset_invalid_option_code =
      assets$durable_asset_invalid_option_code,
    durable_asset_block_observed = assets$durable_asset_block_observed,
    durable_asset_zero_code = assets$durable_asset_zero_code,
    durable_asset_missing_reason = assets$durable_asset_missing_reason,
    health_source_matched = health_aligned$matched,
    interview_source_matched = interview_aligned$matched,
    area_source_matched = area_aligned$matched,
    household_source_matched = household_aligned$matched,
    stringsAsFactors = FALSE
  )

  for (condition in names(diagnosis)) {
    panel[[paste0(condition, "_invalid_code")]] <- .bp_qc_attribute(
      diagnosis_qc[[condition]], "invalid_code", FALSE
    )
    panel[[paste0(condition, "_missing_reason")]] <- .bp_qc_attribute(
      diagnosis_qc[[condition]], "missing_reason", "source_missing"
    )
  }
  medication_prefix <- c(
    hypertension = "hypertension",
    diabetes = "diabetes",
    heart_problems = "heart",
    stroke = "stroke",
    memory_related_disease = "memory_disease"
  )
  medication_fields <- c(
    treatment_status = "treatment_status",
    treatment_none = "treatment_none_selected",
    other_treatment = "other_treatment_selected",
    treatment_unresolved = "treatment_unresolved",
    treatment_invalid_option_code = "treatment_invalid_option_code",
    treatment_contradiction = "treatment_contradiction",
    treatment_block_observed = "treatment_block_observed",
    treatment_valid_response = "treatment_valid_response",
    treatment_block_invalid_option_code =
      "treatment_block_invalid_option_code",
    treatment_block_contradiction = "treatment_block_contradiction",
    treatment_zero_code = "treatment_zero_code"
  )
  for (condition in names(medication_prefix)) {
    prefix <- medication_prefix[[condition]]
    for (suffix in names(medication_fields)) {
      panel[[paste0(prefix, "_", suffix)]] <-
        medication[[condition]][[medication_fields[[suffix]]]]
    }
  }
  .bp_assert_unique(panel$ID, "baseline covariate panel ID")

  source_joins <- data.frame(
    source = c("demographic", "health", "interview_date", "PSU_area",
               "household_income"),
    base_records_n = nrow(base),
    matched_n = c(
      nrow(base), sum(health_aligned$matched), sum(interview_aligned$matched),
      sum(area_aligned$matched), sum(household_aligned$matched)
    ),
    unmatched_n = c(
      0L, sum(!health_aligned$matched), sum(!interview_aligned$matched),
      sum(!area_aligned$matched), sum(!household_aligned$matched)
    ),
    stringsAsFactors = FALSE
  )
  source_joins <- merge(
    standardized$source_key_qc,
    source_joins,
    by = "source",
    all.y = TRUE,
    sort = FALSE
  )
  provenance_row <- function(
      cleaned_variable, source_module, raw_variables,
      missing_reason_variable, qc_fields) {
    data.frame(
      cleaned_variable = cleaned_variable,
      wave = "2011",
      timing = "2011/12 start of exposure window",
      source_module = source_module,
      raw_variables = paste(raw_variables, collapse = ", "),
      missing_reason_variable = missing_reason_variable,
      qc_fields = paste(qc_fields, collapse = ", "),
      stringsAsFactors = FALSE
    )
  }
  provenance_dictionary <- do.call(rbind, list(
    provenance_row(
      "age_2011", "demographic + interview date",
      c(
        map$demographic[["age_reported"]], map$demographic[["birth_year"]],
        map$demographic[["birth_month"]], map$interview[["interview_year"]],
        map$interview[["interview_month"]]
      ),
      "age_missing_reason",
      c("age_source", "age_reported_invalid", "age_dob_date_valid")
    ),
    provenance_row(
      "sex", "demographic", map$demographic[["sex"]],
      "sex_missing_reason", "sex_invalid_code"
    ),
    provenance_row(
      "education_group", "demographic", map$demographic[["education"]],
      "education_missing_reason", "education_invalid_code"
    ),
    provenance_row(
      "urban_residence", "PSU area", map$area[["urban_nbs"]],
      "urban_residence_missing_reason", "urban_residence_invalid_code"
    ),
    provenance_row(
      "hukou", "demographic", map$demographic[["hukou"]],
      "hukou_missing_reason", "hukou_invalid_code"
    ),
    provenance_row(
      "marital_status", "demographic", map$demographic[["marital"]],
      "marital_missing_reason", "marital_invalid_code"
    ),
    provenance_row(
      "smoking", "health/function",
      unname(map$health_simple[c("ever_smoked", "still_smoking")]),
      "smoking_missing_reason",
      c("smoking_invalid_code", "smoking_route_contradiction")
    ),
    provenance_row(
      "alcohol", "health/function",
      unname(map$health_simple[c("alcohol_current", "alcohol_prior")]),
      "alcohol_missing_reason", "alcohol_invalid_code"
    ),
    provenance_row(
      "cesd10", "health/function", map$cesd10,
      "cesd10_missing_reason",
      c("cesd10_complete", "cesd10_items_observed", "cesd10_any_invalid_item")
    ),
    provenance_row(
      "adl_any_limitation", "health/function", map$adl,
      "adl_missing_reason",
      c("adl_complete", "adl_items_observed", "adl_any_invalid_item")
    ),
    provenance_row(
      "social_participation_any", "health/function",
      map$social_participation, "social_participation_missing_reason",
      c(
        "social_participation_available",
        "social_participation_contradiction",
        "social_participation_invalid_option_code"
      )
    ),
    provenance_row(
      "sleep_hours", "health/function", map$health_simple[["sleep_hours"]],
      "sleep_hours_missing_reason", "sleep_hours_invalid"
    ),
    provenance_row(
      "distance_vision_fair_or_poor", "health/function",
      map$health_simple[["distance_vision"]],
      "distance_vision_missing_reason", "distance_vision_invalid_code"
    ),
    provenance_row(
      "near_vision_fair_or_poor", "health/function",
      map$health_simple[["near_vision"]],
      "near_vision_missing_reason", "near_vision_invalid_code"
    ),
    provenance_row(
      "hearing_fair_or_poor", "health/function",
      map$health_simple[["hearing"]], "hearing_missing_reason",
      c("hearing_invalid_code", "hearing_aid")
    ),
    provenance_row(
      "hearing_aid", "health/function",
      map$health_simple[["hearing_aid"]], "hearing_aid_missing_reason",
      "hearing_aid_invalid_code"
    ),
    provenance_row(
      "durable_asset_count", "household income",
      map$household$durable_assets, "durable_asset_missing_reason",
      c(
        "durable_asset_available", "durable_asset_contradiction",
        "durable_asset_invalid_option_code"
      )
    )
  ))
  diagnosis_rows <- do.call(rbind, lapply(names(map$diagnoses), function(x) {
    provenance_row(
      x, "health/function", map$diagnoses[[x]],
      paste0(x, "_missing_reason"), paste0(x, "_invalid_code")
    )
  }))
  medication_cleaned <- c(
    hypertension = "antihypertensive_medication",
    diabetes = "diabetes_medication",
    heart_problems = "heart_medication",
    stroke = "stroke_medication",
    memory_related_disease = "memory_disease_medication"
  )
  medication_rows <- do.call(rbind, lapply(names(medication_cleaned), function(x) {
    prefix <- medication_prefix[[x]]
    provenance_row(
      medication_cleaned[[x]], "health/function", map$medications[[x]],
      paste0(prefix, "_treatment_status"),
      c(
        paste0(prefix, "_treatment_none"),
        paste0(prefix, "_other_treatment"),
        paste0(prefix, "_treatment_unresolved"),
        paste0(prefix, "_treatment_invalid_option_code"),
        paste0(prefix, "_treatment_contradiction"),
        paste0(prefix, "_treatment_block_invalid_option_code"),
        paste0(prefix, "_treatment_block_contradiction")
      )
    )
  }))
  provenance_dictionary <- rbind(
    provenance_dictionary, diagnosis_rows, medication_rows
  )
  rownames(provenance_dictionary) <- NULL
  build_rules <- list(
    timing = "2011/12 start of exposure window",
    physical_activity = "deferred from primary adjustment",
    medication_role = "diagnosis-primary; medication sensitivity",
    economic_role = "17-item durable-asset count sensitivity",
    education_2015 = paste(
      "not released for covariate or threshold use; the direct 2015 code-12",
      "carry-forward is provisional until the locked 2013 recursion and",
      "provenance chain are implemented"
    ),
    nonanchor_invalid_keys = paste0(
      "drop with aggregate reason flag; interview-date invalid key rows=",
      sum(standardized$source_key_qc$invalid_key_rows_n[
        standardized$source_key_qc$source == "interview_date"
      ])
    ),
    severe_brain_injury = "not available; no primary exclusion or covariate"
  )
  list(
    panel = panel,
    source_joins = source_joins,
    provenance_dictionary = provenance_dictionary,
    build_rules = build_rules
  )
}

build_baseline_covariate_panel <- function(
    archive_paths,
    archive_members,
    covariate_maps,
    archive_reader = NULL) {
  .bp_require_dependencies()
  if (is.null(archive_reader)) {
    archive_reader <- get0(
      "charls_read_dta_columns", mode = "function", inherits = TRUE
    )
  }
  if (!is.function(archive_reader)) {
    stop("A compatible archive reader is required.", call. = FALSE)
  }
  archive <- archive_paths[["wave2011_questionnaire"]]
  members <- archive_members[["wave2011"]]
  map <- covariate_maps[["wave2011"]]
  if (is.null(archive) || is.null(map)) {
    stop("2011 archive/covariate map is not configured.", call. = FALSE)
  }
  health_columns <- unique(c(
    unname(map$health_simple), map$cesd10, map$adl,
    unname(map$diagnoses), unlist(map$medications, use.names = FALSE),
    map$social_participation
  ))
  frames <- list(
    demographic = archive_reader(
      archive, members[["demographic"]], unname(map$demographic)
    ),
    health = archive_reader(archive, members[["health"]], health_columns),
    interview = archive_reader(
      archive, members[["weight"]], unname(map$interview)
    ),
    area = archive_reader(archive, members[["psu"]], unname(map$area)),
    household = archive_reader(
      archive, members[["household_income"]],
      c(map$household$household_id, map$household$durable_assets)
    )
  )
  build_covariate_panel_from_frames(
    frames$demographic, frames$health, frames$interview, frames$area,
    frames$household, map
  )
}

baseline_covariate_panel_qc <- function(result) {
  if (!is.list(result) || !is.data.frame(result$panel)) {
    stop("`result` must be a baseline covariate build result.", call. = FALSE)
  }
  panel <- result$panel
  variables <- c(
    "age_2011", "sex", "education_code", "education_group",
    "urban_residence", "marital_status", "partnered", "smoking", "alcohol",
    "cesd10", "adl_any_limitation", "hypertension", "diabetes",
    "heart_problems", "stroke", "memory_related_disease",
    "antihypertensive_medication", "diabetes_medication",
    "heart_medication", "stroke_medication", "memory_disease_medication",
    "social_participation_any", "sleep_hours",
    "distance_vision_fair_or_poor", "near_vision_fair_or_poor",
    "hearing_fair_or_poor", "durable_asset_count"
  )
  availability <- data.frame(
    variable = variables,
    records_n = nrow(panel),
    observed_n = vapply(
      variables, function(variable) sum(!is.na(panel[[variable]])), integer(1L)
    ),
    stringsAsFactors = FALSE
  )
  availability$missing_n <- availability$records_n - availability$observed_n
  availability$observed_proportion <-
    availability$observed_n / availability$records_n

  categorical <- c(
    "sex", "education_group", "urban_residence", "partnered", "smoking",
    "alcohol", "adl_any_limitation", "hypertension", "diabetes",
    "heart_problems", "stroke", "memory_related_disease"
  )
  distributions <- do.call(rbind, lapply(categorical, function(variable) {
    value <- as.character(panel[[variable]])
    value[is.na(value)] <- "missing"
    counts <- table(value, useNA = "no")
    data.frame(
      variable = variable,
      level = names(counts),
      n = as.integer(counts),
      stringsAsFactors = FALSE
    )
  }))
  reason_columns <- grep("_missing_reason$", names(panel), value = TRUE)
  missing_reason_counts <- do.call(rbind, lapply(reason_columns, function(variable) {
    value <- as.character(panel[[variable]])
    value[is.na(value)] <- "missing_reason_unavailable"
    counts <- table(value, useNA = "no")
    data.frame(
      reason_variable = variable,
      reason = names(counts),
      n = as.integer(counts),
      proportion = as.integer(counts) / nrow(panel),
      stringsAsFactors = FALSE
    )
  }))
  treatment_status_columns <- grep(
    "_treatment_status$", names(panel), value = TRUE
  )
  treatment_status_counts <- do.call(
    rbind,
    lapply(treatment_status_columns, function(variable) {
      value <- as.character(panel[[variable]])
      value[is.na(value)] <- "status_unavailable"
      counts <- table(value, useNA = "no")
      data.frame(
        status_variable = variable,
        status = names(counts),
        n = as.integer(counts),
        stringsAsFactors = FALSE
      )
    })
  )
  qc_flag_columns <- names(panel)[vapply(panel, is.logical, logical(1L))]
  qc_flag_columns <- qc_flag_columns[grepl(
    paste0(
      "(_invalid_code|_contradiction|_unresolved|_zero_code|_complete|",
      "_source_matched|_available|_reported_invalid|_dob_date_valid|",
      "_any_invalid_item|_route_contradiction|_invalid)$"
    ),
    qc_flag_columns
  )]
  qc_flag_counts <- do.call(rbind, lapply(qc_flag_columns, function(variable) {
    value <- panel[[variable]]
    data.frame(
      flag = variable,
      true_n = sum(value, na.rm = TRUE),
      false_n = sum(!value, na.rm = TRUE),
      missing_n = sum(is.na(value)),
      stringsAsFactors = FALSE
    )
  }))
  rules <- data.frame(
    rule = names(result$build_rules),
    value = unname(unlist(result$build_rules)),
    stringsAsFactors = FALSE
  )
  list(
    source_joins = result$source_joins,
    availability = availability,
    categorical_distributions = distributions,
    missing_reason_counts = missing_reason_counts,
    treatment_status_counts = treatment_status_counts,
    qc_flag_counts = qc_flag_counts,
    provenance_dictionary = result$provenance_dictionary,
    build_rules = rules
  )
}

run_build_covariate_panel_self_tests <- function() {
  map <- covariate_wave_maps[["wave2011"]]
  id <- c("10000000101", "10000000102")
  household_id <- rep("100000001", 2L)
  demographic <- data.frame(
    ID = id, householdID = household_id, communityID = rep("1000001", 2L),
    ba004 = c(55, 65), ba002_1 = c(1956, 1946), ba002_2 = c(1, 1),
    rgender = c(1, 2), bd001 = c(4, 5), bc001 = c(1, 2),
    be001 = c(1, 5), stringsAsFactors = FALSE
  )
  health_columns <- unique(c(
    unname(map$health_simple), map$cesd10, map$adl,
    unname(map$diagnoses), unlist(map$medications, use.names = FALSE),
    map$social_participation
  ))
  health <- as.data.frame(matrix(NA_real_, nrow = 2L,
                                 ncol = length(health_columns)))
  names(health) <- health_columns
  health$ID <- id
  health$da059 <- c(2, 1)
  health$da061 <- c(NA, 1)
  health$da067 <- c(3, 1)
  health$da069 <- c(1, NA)
  health$da049 <- c(7, 8)
  health$da033 <- c(3, 4)
  health$da034 <- c(3, 5)
  health$da038 <- c(2, 1)
  health$da039 <- c(3, 4)
  health[, map$cesd10] <- 1
  health[, map$adl] <- 1
  for (variable in unname(map$diagnoses)) health[[variable]] <- 2
  health$da007_1_ <- c(1, 2)
  health$da011s1 <- c(1, NA)
  health$da056s12 <- c(12, NA)
  health$da056s1 <- c(NA, 1)
  interview <- data.frame(
    ID = id, iyear = c(2011, 2011), imonth = c(7, 7),
    stringsAsFactors = FALSE
  )
  area <- data.frame(
    communityID = "1000001", urban_nbs = 1, areatype = 111,
    stringsAsFactors = FALSE
  )
  household <- as.data.frame(matrix(NA_real_, nrow = 1L, ncol = 19L))
  names(household) <- c("householdID", map$household$durable_assets)
  household$householdID <- "100000001"
  household$ha065s1 <- 1
  built <- build_covariate_panel_from_frames(
    demographic, health, interview, area, household, map
  )
  panel <- built$panel
  qc <- baseline_covariate_panel_qc(built)
  stopifnot(
    nrow(panel) == 2L,
    as.character(panel$sex[1L]) == "male",
    panel$education_group[1L] == "primary",
    as.character(panel$urban_residence[1L]) == "urban",
    as.character(panel$smoking[1L]) == "never",
    panel$hypertension[1L],
    panel$antihypertensive_medication[1L],
    panel$hypertension_treatment_status[1L] ==
      "pharmacologic_treatment",
    panel$hypertension_treatment_status[2L] == "not_diagnosed",
    !panel$social_participation_any[1L],
    panel$social_participation_any[2L],
    all(panel$social_participation_missing_reason == "observed"),
    panel$durable_asset_count[1L] == 1,
    all(panel$durable_asset_missing_reason == "observed"),
    all(panel$age_missing_reason == "observed"),
    nrow(qc$source_joins) == 5L,
    nrow(qc$provenance_dictionary) > 0L,
    nrow(qc$missing_reason_counts) > 0L,
    nrow(qc$treatment_status_counts) > 0L,
    grepl("not released", built$build_rules$education_2015, fixed = TRUE),
    !any(tolower(names(qc$provenance_dictionary)) %in%
           c("id", "householdid", "communityid")),
    !any(tolower(names(qc$availability)) %in% c("id", "householdid"))
  )
  invisible(TRUE)
}
