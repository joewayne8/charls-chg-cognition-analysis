#!/usr/bin/env Rscript

# CHARLS archive preflight.
#
# Outputs contain archive metadata and aggregate counts only. Participant IDs
# are held transiently in memory solely to calculate uniqueness and overlap;
# no IDs, hashes, row extracts, or unpacked DTA files are written to disk.

options(stringsAsFactors = FALSE, warn = 1)

script_directory <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) {
    return(dirname(normalizePath(
      sub("^--file=", "", file_arg[[1L]]),
      winslash = "/",
      mustWork = TRUE
    )))
  }
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

analysis_dir <- script_directory()
source(file.path(analysis_dir, "R", "archive_io.R"), local = FALSE)

clean_text <- function(x) {
  x <- as.character(x %||% "")
  x <- gsub("[\r\n\t]+", " ", x)
  trimws(x)
}

env_or_default <- function(variable, candidates) {
  override <- Sys.getenv(variable, unset = "")
  if (nzchar(override)) {
    return(path.expand(override))
  }
  candidates <- path.expand(candidates)
  existing <- candidates[file.exists(candidates)]
  if (length(existing)) existing[[1L]] else candidates[[1L]]
}

project_root <- normalizePath(
  file.path(analysis_dir, ".."), winslash = "/", mustWork = TRUE
)
charls_dir <- Sys.getenv(
  "CHARLS_DATA_DIR",
  unset = file.path(project_root, "data", "charls")
)

archive_specs <- data.frame(
  archive_key = c(
    "w2011_core", "w2011_blood", "w2013_core", "w2015_core",
    "w2015_blood", "w2018_core", "w2020_core"
  ),
  wave = c(2011L, 2011L, 2013L, 2015L, 2015L, 2018L, 2020L),
  role = c("core", "blood", "core", "core", "blood", "core", "core"),
  env_var = c(
    "CHARLS_2011_QUESTIONNAIRE", "CHARLS_2011_BLOOD",
    "CHARLS_2013_ARCHIVE", "CHARLS_2015_ARCHIVE",
    "CHARLS_2015_BLOOD", "CHARLS_2018_ARCHIVE",
    "CHARLS_2020_ARCHIVE"
  ),
  stringsAsFactors = FALSE
)

default_candidates <- list(
  w2011_core = c(
    file.path(charls_dir, "household_and_community_questionnaire_data(1).rar"),
    file.path(charls_dir, "household_and_community_questionnaire_data.rar")
  ),
  w2011_blood = c(
    file.path(charls_dir, "Blood_2011.zip")
  ),
  w2013_core = c(file.path(charls_dir, "CHARLS2013_Dataset.zip")),
  w2015_core = c(file.path(charls_dir, "CHARLS2015r.zip")),
  w2015_blood = c(
    file.path(charls_dir, "Blood-2015.zip")
  ),
  w2018_core = c(file.path(charls_dir, "CHARLS2018r.zip")),
  w2020_core = c(file.path(charls_dir, "CHARLS2020r.zip"))
)

archive_specs$archive_path <- vapply(
  seq_len(nrow(archive_specs)),
  function(i) {
    key <- archive_specs$archive_key[[i]]
    env_or_default(archive_specs$env_var[[i]], default_candidates[[key]])
  },
  character(1L)
)

output_dir <- Sys.getenv(
  "CHARLS_PREFLIGHT_OUTPUT_DIR",
  unset = file.path(analysis_dir, "output")
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

write_aggregate_csv <- function(x, filename) {
  utils::write.csv(
    x,
    file.path(output_dir, filename),
    row.names = FALSE,
    na = "",
    fileEncoding = "UTF-8"
  )
}

archive_rows <- vector("list", nrow(archive_specs))
archive_listing <- setNames(vector("list", nrow(archive_specs)), archive_specs$archive_key)

for (i in seq_len(nrow(archive_specs))) {
  spec <- archive_specs[i, , drop = FALSE]
  path <- spec$archive_path[[1L]]
  exists <- file.exists(path)
  listing <- NULL
  error <- ""
  if (exists) {
    listing <- tryCatch(
      charls_archive_list(path),
      error = function(e) {
        error <<- clean_text(conditionMessage(e))
        NULL
      }
    )
  }
  archive_listing[[spec$archive_key[[1L]]]] <- listing
  archive_rows[[i]] <- data.frame(
    archive_key = spec$archive_key,
    wave = spec$wave,
    role = spec$role,
    env_override = spec$env_var,
    archive_path = normalizePath(
      path, winslash = "/", mustWork = FALSE
    ),
    exists = exists,
    archive_bytes = if (exists) as.numeric(file.info(path)$size) else NA_real_,
    archive_type = if (exists) tolower(tools::file_ext(path)) else "",
    dta_count = if (!is.null(listing)) {
      sum(!listing$is_directory & listing$extension == "dta")
    } else {
      NA_integer_
    },
    status = if (!exists) "missing" else if (nzchar(error)) "unreadable" else "ok",
    error = error,
    stringsAsFactors = FALSE
  )
}
archive_inventory <- do.call(rbind, archive_rows)

module_rows <- list()
metadata_cache <- list()
module_index <- 0L

for (i in seq_len(nrow(archive_specs))) {
  spec <- archive_specs[i, , drop = FALSE]
  key <- spec$archive_key[[1L]]
  listing <- archive_listing[[key]]
  if (is.null(listing)) next
  dta_members <- listing$member[
    !listing$is_directory & listing$extension == "dta"
  ]

  for (member in dta_members) {
    message(sprintf("Profiling %s :: %s", key, member))
    profile_error <- ""
    profile <- tryCatch(
      charls_dta_profile(spec$archive_path[[1L]], member),
      error = function(e) {
        profile_error <<- clean_text(conditionMessage(e))
        NULL
      }
    )
    metadata <- if (!is.null(profile)) profile$metadata else NULL
    cache_key <- paste(key, member, sep = "::")
    metadata_cache[[cache_key]] <- list(
      archive_key = key,
      wave = spec$wave[[1L]],
      role = spec$role[[1L]],
      member = member,
      metadata = metadata
    )

    variables <- if (!is.null(metadata)) metadata$variable else character()
    module_index <- module_index + 1L
    module_rows[[module_index]] <- data.frame(
      archive_key = key,
      wave = spec$wave,
      role = spec$role,
      member = member,
      nobs = if (!is.null(profile)) profile$nobs else NA_integer_,
      nvars = if (!is.null(profile)) profile$nvars else NA_integer_,
      has_ID = any(tolower(variables) == "id"),
      has_householdID = any(tolower(variables) == "householdid"),
      has_communityID = any(tolower(variables) == "communityid"),
      status = if (is.null(profile)) "profile_error" else "ok",
      error = profile_error,
      stringsAsFactors = FALSE
    )
  }
}

if (length(module_rows)) {
  module_inventory <- do.call(rbind, module_rows)
} else {
  module_inventory <- data.frame(
    archive_key = character(), wave = integer(), role = character(),
    member = character(), nobs = integer(), nvars = integer(),
    has_ID = logical(), has_householdID = logical(),
    has_communityID = logical(), status = character(), error = character(),
    stringsAsFactors = FALSE
  )
}

concept_specs <- list(
  list(
    concept = "individual_id", required_for = "linkage",
    role = ".*", module = ".*", name = "^ID$", label = "^Individual ID$"
  ),
  list(
    concept = "household_id", required_for = "linkage",
    role = ".*", module = ".*", name = "^householdID$", label = "^Household ID$"
  ),
  list(
    concept = "community_id", required_for = "clustering",
    role = ".*", module = ".*", name = "^communityID$", label = "^Community ID$"
  ),
  list(
    concept = "sex", required_for = "CVAI/covariates",
    role = "core", module = "demographic_background\\.dta$",
    name = "^(rgender|ba000_w2_3|xrgender|zrgender|ba001|ba002)$",
    label = "(^|record |generated )gender$"
  ),
  list(
    concept = "age_or_birth_year", required_for = "CVAI/covariates",
    role = "core", module = "demographic_background\\.dta$",
    name = "^(ba004|ba002_1|ba004_w3_1|ba003_1|zrbirthyear|xrage)$",
    label = "(^age$|your age|birth year|year of birth|date of birth.*year|birth time.*year)"
  ),
  list(
    concept = "waist_circumference", required_for = "CHG-WC/CVAI",
    role = "core", module = "biomarkers?\\.dta$",
    name = "^qm002$", label = "^waist (measurement|circumference)$"
  ),
  list(
    concept = "height", required_for = "BMI/CVAI",
    role = "core", module = "biomarkers?\\.dta$",
    name = "^qi002$", label = "^height$"
  ),
  list(
    concept = "weight", required_for = "BMI/CVAI",
    role = "core", module = "biomarkers?\\.dta$",
    name = "^ql002$", label = "^(weight|weight measurement)$"
  ),
  list(
    concept = "total_cholesterol", required_for = "CHG",
    role = "blood", module = ".*\\.dta$",
    name = "^(newcho|bl_cho)$", label = "^total cholesterol"
  ),
  list(
    concept = "hdl_cholesterol", required_for = "CHG/CVAI",
    role = "blood", module = ".*\\.dta$",
    name = "^(newhdl|bl_hdl)$", label = "^hdl cholesterol"
  ),
  list(
    concept = "triglycerides", required_for = "CVAI",
    role = "blood", module = ".*\\.dta$",
    name = "^(newtg|bl_tg)$", label = "^triglycerides"
  ),
  list(
    concept = "fasting_glucose", required_for = "CHG",
    role = "blood", module = ".*\\.dta$",
    name = "^(newglu|bl_glu)$", label = "^glucose \\(mg/dl\\)"
  ),
  list(
    concept = "fasting_flag", required_for = "fasting restriction",
    role = "blood", module = ".*\\.dta$",
    name = "^(qc1_va003|bl_fasting)$", label = "^fasting"
  ),
  list(
    concept = "episodic_memory_items", required_for = "global cognition",
    role = "core", module = "(health_status_and_functioning|cognition)\\.dta$",
    name = "^xwordrecall", label = "(words? recall|recalled words|recall words|word recall|wordlist\\[)"
  ),
  list(
    concept = "orientation_items", required_for = "mental intactness",
    role = "core", module = "(health_status_and_functioning|cognition)\\.dta$",
    name = "a^", label = "(checking (year|month|day|season)|year is correct|month is correct|day is correct)"
  ),
  list(
    concept = "serial_sevens_items", required_for = "mental intactness",
    role = "core", module = "(health_status_and_functioning|cognition)\\.dta$",
    name = "a^", label = "(100.?7|100 minus 7|minus 7)"
  ),
  list(
    concept = "drawing_item", required_for = "mental intactness",
    role = "core", module = "(health_status_and_functioning|cognition)\\.dta$",
    name = "a^", label = "^(draw|draw picture|draw correct|drew the picture or failed)$"
  ),
  list(
    concept = "survey_weight", required_for = "weighted analysis",
    role = "core", module = "(^|/)(weight|weights)\\.dta$",
    name = "weight", label = "weight"
  ),
  list(
    concept = "interview_timing", required_for = "time scale",
    role = "core", module = "(sample_infor|weight|weights)\\.dta$",
    name = "^(iyear|imonth)$", label = "^Interview (Year|Month)$"
  )
)

match_pattern <- function(x, pattern) {
  if (!nzchar(pattern)) rep(FALSE, length(x)) else grepl(pattern, x, ignore.case = TRUE)
}

all_waves <- sort(unique(archive_specs$wave))
field_rows <- list()
field_index <- 0L

for (wave in all_waves) {
  for (concept in concept_specs) {
    matches <- character()
    for (entry in metadata_cache) {
      if (entry$wave != wave || is.null(entry$metadata)) next
      if (!grepl(concept$role, entry$role, ignore.case = TRUE)) next
      if (!grepl(concept$module, entry$member, ignore.case = TRUE)) next
      metadata <- entry$metadata
      hit <- match_pattern(metadata$variable, concept$name) |
        match_pattern(metadata$variable_label, concept$label)
      if (any(hit)) {
        matches <- c(
          matches,
          paste0(
            entry$archive_key, "::", entry$member, "::",
            metadata$variable[hit]
          )
        )
      }
    }
    matches <- sort(unique(matches))
    display_limit <- 25L
    field_index <- field_index + 1L
    field_rows[[field_index]] <- data.frame(
      wave = wave,
      concept = concept$concept,
      required_for = concept$required_for,
      found = length(matches) > 0L,
      match_count = length(matches),
      matched_variables = paste(head(matches, display_limit), collapse = "; "),
      matches_truncated = max(0L, length(matches) - display_limit),
      stringsAsFactors = FALSE
    )
  }
}
field_presence <- do.call(rbind, field_rows)

concept_available <- function(wave, concept) {
  rows <- field_presence$wave == wave & field_presence$concept == concept
  any(field_presence$found[rows])
}

wave_rows <- lapply(all_waves, function(wave) {
  values <- vapply(
    c(
      "individual_id", "sex", "age_or_birth_year", "waist_circumference",
      "height", "weight", "total_cholesterol", "hdl_cholesterol",
      "triglycerides", "fasting_glucose", "fasting_flag",
      "episodic_memory_items", "orientation_items", "serial_sevens_items",
      "drawing_item", "survey_weight", "interview_timing"
    ),
    function(concept) concept_available(wave, concept),
    logical(1L)
  )
  exposure_complete <- all(values[c(
    "individual_id", "sex", "age_or_birth_year", "waist_circumference",
    "height", "weight", "total_cholesterol", "hdl_cholesterol",
    "triglycerides", "fasting_glucose"
  )])
  cognition_complete <- all(values[c(
    "individual_id", "episodic_memory_items", "orientation_items",
    "serial_sevens_items", "drawing_item"
  )])
  data.frame(
    wave = wave,
    has_ID = values[["individual_id"]],
    has_sex = values[["sex"]],
    has_age_or_birth_year = values[["age_or_birth_year"]],
    has_waist = values[["waist_circumference"]],
    has_height = values[["height"]],
    has_weight = values[["weight"]],
    has_total_cholesterol = values[["total_cholesterol"]],
    has_HDL = values[["hdl_cholesterol"]],
    has_triglycerides = values[["triglycerides"]],
    has_glucose = values[["fasting_glucose"]],
    has_fasting_flag = values[["fasting_flag"]],
    has_episodic_memory_items = values[["episodic_memory_items"]],
    has_orientation_items = values[["orientation_items"]],
    has_serial_sevens_items = values[["serial_sevens_items"]],
    has_drawing_item = values[["drawing_item"]],
    has_survey_weight = values[["survey_weight"]],
    has_interview_timing = values[["interview_timing"]],
    exposure_components_complete = exposure_complete,
    global_cognition_components_complete = cognition_complete,
    stringsAsFactors = FALSE
  )
})
wave_capability <- do.call(rbind, wave_rows)

exposure_waves <- wave_capability$wave[
  wave_capability$exposure_components_complete
]
cognition_waves <- wave_capability$wave[
  wave_capability$global_cognition_components_complete
]
post_landmark_cognition <- cognition_waves[cognition_waves > 2015L]

latest_or_na <- function(x) if (length(x)) max(x) else NA_integer_
availability_upper_bounds <- data.frame(
  metric = c(
    "complete_exposure_wave_count",
    "latest_complete_exposure_wave",
    "maximum_exposure_timepoints_upper_bound",
    "supports_two_point_longitudinal_patterns",
    "supports_three_plus_point_exposure_trajectories",
    "complete_cognition_wave_count",
    "latest_complete_cognition_wave",
    "post_2015_cognition_wave_count",
    "latest_post_2015_cognition_wave"
  ),
  value = c(
    as.character(length(exposure_waves)),
    as.character(latest_or_na(exposure_waves)),
    as.character(length(exposure_waves)),
    if (length(exposure_waves) >= 2L) "yes" else "no",
    if (length(exposure_waves) >= 3L) "yes" else "no",
    as.character(length(cognition_waves)),
    as.character(latest_or_na(cognition_waves)),
    as.character(length(post_landmark_cognition)),
    as.character(latest_or_na(post_landmark_cognition))
  ),
  interpretation = c(
    "Waves with ID, sex/age, anthropometry, TC, HDL-C, TG, and glucose metadata",
    "Latest wave meeting the metadata-level exposure-component rule",
    "Availability upper bound, not a complete-case participant count",
    "At least two complete exposure waves are present",
    "At least three complete exposure waves are present",
    "Waves with metadata for episodic memory and all mental-intactness domains",
    "Latest wave meeting the metadata-level cognition rule",
    "Potential outcome waves strictly after the 2015 landmark",
    "Latest potential outcome wave strictly after the 2015 landmark"
  ),
  stringsAsFactors = FALSE
)

anchor_specs <- data.frame(
  wave = c(2011L, 2013L, 2015L, 2018L, 2020L),
  archive_key = c(
    "w2011_core", "w2013_core", "w2015_core", "w2018_core", "w2020_core"
  ),
  member = c(
    "demographic_background.dta", "Demographic_Background.dta",
    "Sample_Infor.dta", "Sample_Infor.dta", "Sample_Infor.dta"
  ),
  stringsAsFactors = FALSE
)

raw_id_stats <- function(x, expected_width) {
  values <- trimws(as.character(x))
  values[is.na(x) | values %in% c("", ".", "NA", "NaN")] <- NA_character_
  nonmissing <- values[!is.na(values)]
  lengths <- nchar(nonmissing, type = "chars")
  length_table <- table(lengths)
  length_summary <- if (length(length_table)) {
    paste(names(length_table), as.integer(length_table), sep = ":", collapse = ";")
  } else {
    ""
  }
  list(
    n_rows = length(values),
    n_missing = sum(is.na(values)),
    n_nonmissing = length(nonmissing),
    n_unique = length(unique(nonmissing)),
    n_duplicate_nonmissing = length(nonmissing) - length(unique(nonmissing)),
    expected_width = expected_width,
    n_expected_width = sum(lengths == expected_width),
    n_digit_only = sum(grepl("^[0-9]+$", nonmissing)),
    observed_lengths = length_summary
  )
}

id_structure_rows <- list()
id_sets <- list()
id_structure_index <- 0L

append_id_structure <- function(
    wave, archive_key, member, id_form, converted, stats,
    household_mismatch = NA_integer_, error = "") {
  id_structure_index <<- id_structure_index + 1L
  id_structure_rows[[id_structure_index]] <<- data.frame(
    wave = wave,
    archive_key = archive_key,
    member = member,
    id_form = id_form,
    official_2011_conversion_applied = converted,
    n_rows = stats$n_rows,
    n_missing = stats$n_missing,
    n_nonmissing = stats$n_nonmissing,
    n_unique = stats$n_unique,
    n_duplicate_nonmissing = stats$n_duplicate_nonmissing,
    expected_width = stats$expected_width,
    n_expected_width = stats$n_expected_width,
    n_digit_only = stats$n_digit_only,
    observed_lengths = stats$observed_lengths,
    household_prefix_mismatch = household_mismatch,
    status = if (nzchar(error)) "error" else "ok",
    error = clean_text(error),
    stringsAsFactors = FALSE
  )
}

empty_stats <- function(width) list(
  n_rows = NA_integer_, n_missing = NA_integer_, n_nonmissing = NA_integer_,
  n_unique = NA_integer_, n_duplicate_nonmissing = NA_integer_,
  expected_width = width, n_expected_width = NA_integer_,
  n_digit_only = NA_integer_, observed_lengths = ""
)

for (i in seq_len(nrow(anchor_specs))) {
  anchor <- anchor_specs[i, , drop = FALSE]
  archive_row <- archive_specs[
    archive_specs$archive_key == anchor$archive_key[[1L]], , drop = FALSE
  ]
  wave <- anchor$wave[[1L]]
  key <- anchor$archive_key[[1L]]
  member <- anchor$member[[1L]]
  error <- ""

  values <- tryCatch(
    charls_read_dta_columns(
      archive_row$archive_path[[1L]],
      member,
      columns = if (wave == 2011L) c("ID", "householdID") else "ID",
      strict = TRUE
    ),
    error = function(e) {
      error <<- clean_text(conditionMessage(e))
      NULL
    }
  )

  if (is.null(values)) {
    append_id_structure(
      wave, key, member,
      if (wave == 2011L) "raw_wave1" else "panel_format",
      FALSE, empty_stats(if (wave == 2011L) 11L else 12L),
      error = error
    )
    next
  }

  if (wave == 2011L) {
    append_id_structure(
      wave, key, member, "raw_wave1", FALSE,
      raw_id_stats(values$ID, 11L)
    )
    id11 <- charls_normalize_fixed_id(
      values$ID, 11L, strict = FALSE, name = "2011 ID"
    )
    hh9 <- charls_normalize_fixed_id(
      values$householdID, 9L, strict = FALSE, name = "2011 householdID"
    )
    mismatch <- sum(
      !is.na(id11) & !is.na(hh9) & substr(id11, 1L, 9L) != hh9
    )
    converted_error <- ""
    converted <- tryCatch(
      charls_convert_2011_ids(values$ID, values$householdID, strict = TRUE)$ID,
      error = function(e) {
        converted_error <<- clean_text(conditionMessage(e))
        NULL
      }
    )
    if (is.null(converted)) {
      append_id_structure(
        wave, key, member, "panel_compatible", TRUE,
        empty_stats(12L), household_mismatch = mismatch,
        error = converted_error
      )
    } else {
      append_id_structure(
        wave, key, member, "panel_compatible", TRUE,
        raw_id_stats(converted, 12L), household_mismatch = mismatch
      )
      id_sets[[as.character(wave)]] <- unique(converted[!is.na(converted)])
    }
  } else {
    normalised_error <- ""
    normalised <- tryCatch(
      charls_normalize_fixed_id(
        values$ID, 12L, strict = TRUE, name = sprintf("%s ID", wave)
      ),
      error = function(e) {
        normalised_error <<- clean_text(conditionMessage(e))
        NULL
      }
    )
    append_id_structure(
      wave, key, member, "panel_format", FALSE,
      if (is.null(normalised)) empty_stats(12L) else raw_id_stats(normalised, 12L),
      error = normalised_error
    )
    if (!is.null(normalised)) {
      id_sets[[as.character(wave)]] <- unique(normalised[!is.na(normalised)])
    }
  }
  rm(values)
}

if (length(id_structure_rows)) {
  id_structure <- do.call(rbind, id_structure_rows)
} else {
  id_structure <- data.frame()
}

overlap_rows <- list()
overlap_index <- 0L
available_id_waves <- sort(as.integer(names(id_sets)))
if (length(available_id_waves) >= 2L) {
  pairs <- utils::combn(available_id_waves, 2L)
  for (column in seq_len(ncol(pairs))) {
    wave_a <- pairs[1L, column]
    wave_b <- pairs[2L, column]
    set_a <- id_sets[[as.character(wave_a)]]
    set_b <- id_sets[[as.character(wave_b)]]
    overlap <- length(intersect(set_a, set_b))
    overlap_index <- overlap_index + 1L
    overlap_rows[[overlap_index]] <- data.frame(
      wave_a = wave_a,
      wave_b = wave_b,
      wave_a_ID_form = if (wave_a == 2011L) "officially converted" else "native 12-digit",
      wave_b_ID_form = if (wave_b == 2011L) "officially converted" else "native 12-digit",
      unique_IDs_wave_a = length(set_a),
      unique_IDs_wave_b = length(set_b),
      overlapping_unique_IDs = overlap,
      percent_of_wave_a = round(100 * overlap / length(set_a), 3L),
      percent_of_wave_b = round(100 * overlap / length(set_b), 3L),
      stringsAsFactors = FALSE
    )
  }
}
if (length(overlap_rows)) {
  id_overlap <- do.call(rbind, overlap_rows)
} else {
  id_overlap <- data.frame(
    wave_a = integer(), wave_b = integer(),
    wave_a_ID_form = character(), wave_b_ID_form = character(),
    unique_IDs_wave_a = integer(), unique_IDs_wave_b = integer(),
    overlapping_unique_IDs = integer(), percent_of_wave_a = numeric(),
    percent_of_wave_b = numeric(), stringsAsFactors = FALSE
  )
}

# Remove all participant-level ID vectors before any output is written.
rm(id_sets)
invisible(gc(verbose = FALSE))

write_aggregate_csv(archive_inventory, "archive_inventory.csv")
write_aggregate_csv(module_inventory, "dta_module_inventory.csv")
write_aggregate_csv(field_presence, "field_presence.csv")
write_aggregate_csv(wave_capability, "wave_capability.csv")
write_aggregate_csv(availability_upper_bounds, "availability_upper_bounds.csv")
write_aggregate_csv(id_structure, "id_structure.csv")
write_aggregate_csv(id_overlap, "id_overlap.csv")

markdown_cell <- function(x) {
  x <- ifelse(is.na(x), "NA", as.character(x))
  x <- gsub("\\|", "\\\\|", x)
  gsub("[\r\n]+", " ", x)
}

markdown_table <- function(data) {
  if (!nrow(data)) return("_No rows available._")
  data[] <- lapply(data, markdown_cell)
  header <- paste0("| ", paste(names(data), collapse = " | "), " |")
  rule <- paste0("| ", paste(rep("---", ncol(data)), collapse = " | "), " |")
  body <- apply(
    data,
    1L,
    function(row) paste0("| ", paste(row, collapse = " | "), " |")
  )
  c(header, rule, body)
}

missing_archives <- archive_inventory$archive_key[
  archive_inventory$status != "ok"
]
profile_failures <- sum(module_inventory$status != "ok")
exposure_count <- length(exposure_waves)
post_landmark_count <- length(post_landmark_cognition)

find_overlap <- function(a, b) {
  row <- id_overlap[id_overlap$wave_a == a & id_overlap$wave_b == b, , drop = FALSE]
  if (nrow(row)) row$overlapping_unique_IDs[[1L]] else NA_integer_
}

report_lines <- c(
  "# CHARLS archive preflight",
  "",
  sprintf("Generated: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  "",
  paste(
    "This report contains archive metadata and aggregate counts only.",
    "No participant ID, hash, record extract, or unpacked DTA is retained."
  ),
  "DTA `nobs` values are row counts and must not automatically be interpreted as participant counts.",
  "",
  "## Archive availability",
  "",
  markdown_table(archive_inventory[, c(
    "archive_key", "wave", "role", "exists", "dta_count", "status"
  )]),
  "",
  "## Wave-level capability upper bounds",
  "",
  markdown_table(wave_capability[, c(
    "wave", "exposure_components_complete",
    "global_cognition_components_complete", "has_fasting_flag",
    "has_survey_weight", "has_interview_timing"
  )]),
  "",
  markdown_table(availability_upper_bounds[, c("metric", "value")]),
  "",
  paste(
    "These are metadata-level upper bounds. They do not establish valid",
    "measurements, fasting eligibility, complete cases, or within-person overlap."
  ),
  "",
  "## ID structure",
  "",
  markdown_table(id_structure[, c(
    "wave", "id_form", "official_2011_conversion_applied", "n_rows",
    "n_unique", "n_duplicate_nonmissing", "observed_lengths",
    "household_prefix_mismatch", "status"
  )]),
  "",
  paste(
    "The 2011 conversion follows the official CHARLS Wave 2 release note:",
    "append `0` to the 9-digit baseline householdID, then combine that",
    "10-digit householdID with the final two characters of the baseline ID."
  ),
  "Source: https://charls.pku.edu.cn/sj/fabushuoming2013.pdf",
  "",
  "## Pairwise structural ID overlap",
  "",
  markdown_table(id_overlap),
  "",
  "## Automated interpretation",
  "",
  sprintf(
    "- Archive problems: %s.",
    if (length(missing_archives)) paste(missing_archives, collapse = ", ") else "none"
  ),
  sprintf("- DTA profile failures: %s.", profile_failures),
  sprintf(
    "- Complete exposure-wave upper bound: %s wave(s); latest: %s.",
    exposure_count, latest_or_na(exposure_waves)
  ),
  sprintf(
    "- Post-2015 complete cognition-wave upper bound: %s wave(s); latest: %s.",
    post_landmark_count, latest_or_na(post_landmark_cognition)
  ),
  sprintf(
    "- Officially converted 2011-to-2013 unique-ID overlap: %s.",
    find_overlap(2011L, 2013L)
  ),
  if (exposure_count == 2L) {
    paste(
      "- The available archives support two-point longitudinal patterns and",
      "two-point TWA/change summaries, but not data-driven three-plus-point",
      "exposure trajectories."
    )
  } else if (exposure_count >= 3L) {
    "- Three or more metadata-complete exposure waves are available."
  } else {
    "- Fewer than two metadata-complete exposure waves are available."
  },
  "",
  "## Output files",
  "",
  "- `archive_inventory.csv`",
  "- `dta_module_inventory.csv`",
  "- `field_presence.csv`",
  "- `wave_capability.csv`",
  "- `availability_upper_bounds.csv`",
  "- `id_structure.csv`",
  "- `id_overlap.csv`"
)

writeLines(
  report_lines,
  con = file.path(output_dir, "preflight_report.md"),
  useBytes = TRUE
)

message(sprintf("Preflight complete. Aggregate outputs: %s", output_dir))
