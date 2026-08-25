# In-memory construction of the 2011/12-2015 exposure panel.
#
# archive_io.R contract
# ---------------------
# Until archive_io.R is implemented, this file uses one deliberately small
# injected interface:
#
#   read_archive_columns(archive_path, member, columns) -> data.frame
#
# The reader must resolve `member` uniquely within `archive_path`, read only the
# requested Stata columns, return them in memory, preserve ID as character, and
# neither print nor persist participant records. It must error when a requested
# member or column is absent or ambiguous. build_exposure_panel() accepts the
# same contract through `archive_reader`; when it is NULL, a sourced function
# named read_archive_columns() is used.
#
# Source analysis/config.R, analysis/R/archive_io.R (when available),
# analysis/R/wave_maps.R, and analysis/R/exposure_scores.R before this file.

.ep_or <- function(x, fallback) {
  if (is.null(x) || length(x) == 0L) fallback else x
}

.ep_global_or <- function(name, fallback = NULL) {
  get0(name, envir = .GlobalEnv, inherits = FALSE, ifnotfound = fallback)
}

.ep_require_score_functions <- function() {
  required <- c(
    "as_plain_numeric", "canonical_charls_id", "compute_bmi",
    "compute_chg", "compute_cvai", "classify_two_point_pattern"
  )
  missing <- required[!vapply(
    required,
    exists,
    logical(1),
    mode = "function",
    inherits = TRUE
  )]
  if (length(missing)) {
    stop(
      "Source exposure_scores.R before build_exposure_panel.R; missing: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.ep_require_columns <- function(data, columns, label) {
  if (!is.data.frame(data)) {
    stop(label, " must be a data.frame.", call. = FALSE)
  }
  missing <- setdiff(unique(columns), names(data))
  if (length(missing)) {
    stop(
      label, " is missing required columns: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.ep_clean_id <- function(id, wave, strict = TRUE) {
  id <- trimws(as.character(id))
  id[id %in% c("", ".", "NA", "<NA>")] <- NA_character_
  valid_source_width <- if (identical(wave, "2011")) {
    nchar(id) %in% c(11L, 12L)
  } else {
    nchar(id) == 12L
  }
  bad_source <- is.na(id) | !valid_source_width | !grepl("^[0-9]+$", id)
  id[bad_source] <- NA_character_
  if (identical(wave, "2011")) {
    id <- canonical_charls_id(id)
  }
  bad <- is.na(id) | nchar(id) != 12L | !grepl("^[0-9]{12}$", id)
  if (strict && any(bad)) {
    stop(
      "Invalid or missing 12-character person ID(s) in wave ", wave,
      ": n=", sum(bad), ".",
      call. = FALSE
    )
  }
  id[bad] <- NA_character_
  id
}

.ep_assert_unique_id <- function(data, label) {
  .ep_require_columns(data, "ID", label)
  duplicated_id <- duplicated(data$ID) | duplicated(data$ID, fromLast = TRUE)
  if (any(duplicated_id)) {
    stop(
      label, " violates the one-row-per-ID contract: duplicated n=",
      sum(duplicated_id), ".",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.ep_resolve_archive_reader <- function(archive_reader = NULL) {
  if (is.function(archive_reader)) {
    return(archive_reader)
  }
  if (exists("read_archive_columns", mode = "function", inherits = TRUE)) {
    return(get("read_archive_columns", mode = "function", inherits = TRUE))
  }
  stop(
    "No archive reader is available. Source archive_io.R or supply a function ",
    "with signature read_archive_columns(archive_path, member, columns).",
    call. = FALSE
  )
}

.ep_read_module <- function(
    archive_reader,
    archive_path,
    member,
    id_source,
    variable_map,
    wave,
    label,
    drop_invalid_id_rows = FALSE) {
  if (is.null(names(variable_map)) || any(!nzchar(names(variable_map)))) {
    stop(label, " variable_map must be named canonical -> source.", call. = FALSE)
  }
  requested <- unique(c(id_source, unname(variable_map)))
  raw <- archive_reader(
    archive_path = unname(archive_path),
    member = unname(member),
    columns = requested
  )
  raw <- as.data.frame(raw, stringsAsFactors = FALSE)
  .ep_require_columns(raw, requested, label)

  clean_id <- .ep_clean_id(
    raw[[id_source]], wave, strict = !drop_invalid_id_rows
  )
  invalid_id <- is.na(clean_id)
  if (any(invalid_id) && !drop_invalid_id_rows) {
    stop(label, " contains invalid ID rows.", call. = FALSE)
  }
  if (any(invalid_id)) {
    raw <- raw[!invalid_id, , drop = FALSE]
    clean_id <- clean_id[!invalid_id]
  }
  standardized <- list(ID = clean_id)
  for (canonical_name in names(variable_map)) {
    standardized[[canonical_name]] <- raw[[unname(variable_map[[canonical_name]])]]
  }
  standardized <- as.data.frame(
    standardized,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  attr(standardized, "invalid_id_rows_dropped") <- sum(invalid_id)
  .ep_assert_unique_id(standardized, label)
  standardized
}

.ep_left_join_one_to_one <- function(anchor, supplement, wave, module) {
  .ep_assert_unique_id(anchor, paste(wave, "anchor"))
  .ep_assert_unique_id(supplement, paste(wave, module))
  overlap <- intersect(setdiff(names(anchor), "ID"), setdiff(names(supplement), "ID"))
  if (length(overlap)) {
    stop(
      "Canonical-name collision while joining ", wave, " ", module, ": ",
      paste(overlap, collapse = ", "),
      call. = FALSE
    )
  }

  matched_index <- match(anchor$ID, supplement$ID)
  supplement_columns <- setdiff(names(supplement), "ID")
  joined <- cbind(
    anchor,
    supplement[matched_index, supplement_columns, drop = FALSE]
  )
  rownames(joined) <- NULL
  qc <- data.frame(
    wave = wave,
    module = module,
    anchor_n = nrow(anchor),
    module_n = nrow(supplement),
    matched_n = sum(!is.na(matched_index)),
    unmatched_anchor_n = sum(is.na(matched_index)),
    invalid_id_rows_dropped = as.integer(
      .ep_or(attr(supplement, "invalid_id_rows_dropped", exact = TRUE), 0L)
    ),
    stringsAsFactors = FALSE
  )
  list(data = joined, qc = qc)
}

.ep_assemble_wave <- function(blood, supplements, wave) {
  .ep_assert_unique_id(blood, paste(wave, "blood"))
  current <- blood
  qc <- data.frame(
    wave = wave,
    module = "blood_anchor",
    anchor_n = nrow(blood),
    module_n = nrow(blood),
    matched_n = nrow(blood),
    unmatched_anchor_n = 0L,
    invalid_id_rows_dropped = as.integer(
      .ep_or(attr(blood, "invalid_id_rows_dropped", exact = TRUE), 0L)
    ),
    stringsAsFactors = FALSE
  )
  for (module in names(supplements)) {
    joined <- .ep_left_join_one_to_one(current, supplements[[module]], wave, module)
    current <- joined$data
    qc <- rbind(qc, joined$qc)
  }
  list(data = current, qc = qc)
}

.ep_named_value <- function(x, name, label) {
  if (is.null(x) || is.null(names(x)) || !name %in% names(x)) {
    stop(label, " is missing named entry `", name, "`.", call. = FALSE)
  }
  unname(x[[name]])
}

.ep_member <- function(archive_members, wave, module) {
  if (is.null(archive_members[[wave]])) {
    stop("archive_members is missing `", wave, "`.", call. = FALSE)
  }
  .ep_named_value(archive_members[[wave]], module, paste0("archive_members$", wave))
}

.ep_read_exposure_sources <- function(
    archive_paths,
    archive_members,
    wave_maps,
    archive_reader,
    wave2011_interview_map) {
  reader <- .ep_resolve_archive_reader(archive_reader)
  required_paths <- c(
    "wave2011_questionnaire", "wave2011_blood",
    "wave2015_questionnaire", "wave2015_blood"
  )
  for (name in required_paths) {
    .ep_named_value(archive_paths, name, "archive_paths")
  }
  if (is.null(wave_maps$wave2011) || is.null(wave_maps$wave2015)) {
    stop("wave_maps must contain wave2011 and wave2015.", call. = FALSE)
  }

  map11 <- wave_maps$wave2011
  map15 <- wave_maps$wave2015
  blood11 <- .ep_read_module(
    reader,
    .ep_named_value(archive_paths, "wave2011_blood", "archive_paths"),
    .ep_member(archive_members, "wave2011", "blood"),
    map11$id,
    map11$blood,
    "2011",
    "2011 blood"
  )
  biomarker11 <- .ep_read_module(
    reader,
    .ep_named_value(archive_paths, "wave2011_questionnaire", "archive_paths"),
    .ep_member(archive_members, "wave2011", "biomarker"),
    map11$id,
    map11$biomarker,
    "2011",
    "2011 biomarker"
  )
  demographic11 <- .ep_read_module(
    reader,
    .ep_named_value(archive_paths, "wave2011_questionnaire", "archive_paths"),
    .ep_member(archive_members, "wave2011", "demographic"),
    map11$id,
    map11$demographic,
    "2011",
    "2011 demographic"
  )
  date11 <- .ep_read_module(
    reader,
    .ep_named_value(archive_paths, "wave2011_questionnaire", "archive_paths"),
    .ep_member(archive_members, "wave2011", "weight"),
    map11$id,
    wave2011_interview_map,
    "2011",
    "2011 interview date",
    drop_invalid_id_rows = TRUE
  )
  assembled11 <- .ep_assemble_wave(
    blood11,
    list(
      biomarker = biomarker11,
      demographic = demographic11,
      interview_date = date11
    ),
    "2011"
  )

  blood15 <- .ep_read_module(
    reader,
    .ep_named_value(archive_paths, "wave2015_blood", "archive_paths"),
    .ep_member(archive_members, "wave2015", "blood"),
    map15$id,
    map15$blood,
    "2015",
    "2015 blood"
  )
  biomarker15 <- .ep_read_module(
    reader,
    .ep_named_value(archive_paths, "wave2015_questionnaire", "archive_paths"),
    .ep_member(archive_members, "wave2015", "biomarker"),
    map15$id,
    map15$biomarker,
    "2015",
    "2015 biomarker"
  )
  demographic15 <- .ep_read_module(
    reader,
    .ep_named_value(archive_paths, "wave2015_questionnaire", "archive_paths"),
    .ep_member(archive_members, "wave2015", "demographic"),
    map15$id,
    map15$demographic,
    "2015",
    "2015 demographic"
  )
  sample15 <- .ep_read_module(
    reader,
    .ep_named_value(archive_paths, "wave2015_questionnaire", "archive_paths"),
    .ep_member(archive_members, "wave2015", "sample"),
    map15$id,
    map15$sample,
    "2015",
    "2015 sample"
  )
  assembled15 <- .ep_assemble_wave(
    blood15,
    list(
      biomarker = biomarker15,
      demographic = demographic15,
      sample = sample15
    ),
    "2015"
  )

  list(
    wave2011 = assembled11$data,
    wave2015 = assembled15$data,
    join_qc = rbind(assembled11$qc, assembled15$qc)
  )
}

.ep_numeric <- function(x) {
  suppressWarnings(as_plain_numeric(x))
}

.ep_first_finite <- function(primary, fallback) {
  primary <- .ep_numeric(primary)
  fallback <- .ep_numeric(fallback)
  use_fallback <- !is.finite(primary) & is.finite(fallback)
  primary[use_fallback] <- fallback[use_fallback]
  primary[!is.finite(primary)] <- NA_real_
  primary
}

.ep_valid_birth_year <- function(x, interview_year) {
  x <- .ep_numeric(x)
  interview_year <- .ep_numeric(interview_year)
  valid <- is.finite(x) & is.finite(interview_year) & x > 0 & x <= interview_year
  x[!valid] <- NA_real_
  x
}

.ep_valid_birth_month <- function(x) {
  x <- .ep_numeric(x)
  x[!is.finite(x) | x < 1 | x > 12] <- NA_real_
  x
}

.ep_normalize_sex <- function(x) {
  text <- tolower(trimws(as.character(x)))
  number <- suppressWarnings(.ep_numeric(x))
  out <- rep(NA_character_, length(text))
  out[text %in% c("1", "m", "male", "man") | number == 1] <- "male"
  out[text %in% c("2", "f", "female", "woman") | number == 2] <- "female"
  out
}

.ep_binary_status <- function(x, yes_code, no_code) {
  x <- .ep_numeric(x)
  out <- rep(NA_integer_, length(x))
  out[is.finite(x) & x == yes_code] <- 1L
  out[is.finite(x) & x == no_code] <- 0L
  out
}

.ep_decimal_interview_time <- function(year, month) {
  year <- .ep_numeric(year)
  month <- .ep_numeric(month)
  valid <- is.finite(year) & is.finite(month) & month >= 1 & month <= 12
  out <- rep(NA_real_, length(year))
  out[valid] <- year[valid] + (month[valid] - 0.5) / 12
  out
}

.ep_completed_age <- function(birth_year, birth_month, interview_year, interview_month) {
  birth_year <- .ep_numeric(birth_year)
  birth_month <- .ep_numeric(birth_month)
  interview_year <- .ep_numeric(interview_year)
  interview_month <- .ep_numeric(interview_month)
  valid <- is.finite(birth_year) & is.finite(birth_month) &
    is.finite(interview_year) & is.finite(interview_month) &
    birth_month >= 1 & birth_month <= 12 &
    interview_month >= 1 & interview_month <= 12
  out <- rep(NA_real_, length(birth_year))
  out[valid] <- interview_year[valid] - birth_year[valid] -
    as.integer(interview_month[valid] < birth_month[valid])
  out[out < 0] <- NA_real_
  out
}

.ep_suffix_wave <- function(data, wave) {
  out <- data
  non_id <- setdiff(names(out), "ID")
  names(out)[match(non_id, names(out))] <- paste0(non_id, "_", wave)
  out
}

.ep_inner_join_waves <- function(wave2011, wave2015) {
  .ep_assert_unique_id(wave2011, "2011 assembled exposure data")
  .ep_assert_unique_id(wave2015, "2015 assembled exposure data")
  index15 <- match(wave2011$ID, wave2015$ID)
  keep <- !is.na(index15)
  if (!any(keep)) {
    stop("No cross-wave IDs matched after 2011 conversion.", call. = FALSE)
  }
  left <- .ep_suffix_wave(wave2011[keep, , drop = FALSE], "2011")
  right <- .ep_suffix_wave(
    wave2015[index15[keep], , drop = FALSE],
    "2015"
  )
  joined <- cbind(left, right[, setdiff(names(right), "ID"), drop = FALSE])
  rownames(joined) <- NULL
  qc <- data.frame(
    wave = "cross_wave",
    module = "2011_blood_to_2015_blood",
    anchor_n = nrow(wave2011),
    module_n = nrow(wave2015),
    matched_n = sum(keep),
    unmatched_anchor_n = sum(!keep),
    invalid_id_rows_dropped = 0L,
    stringsAsFactors = FALSE
  )
  list(data = joined, qc = qc)
}

.ep_component_flags <- function(x, label, positive = TRUE) {
  x <- .ep_numeric(x)
  missing <- !is.finite(x)
  flags <- list()
  flags[[paste0("missing_", label)]] <- missing
  if (positive) {
    flags[[paste0("nonpositive_", label)]] <- !missing & x <= 0
  }
  flags
}

.ep_clean_anthropometric <- function(
    x, label, invalid_codes = c(993, 999), maximum = Inf,
    minimum = -Inf) {
  source <- .ep_numeric(x)
  invalid_source_code <- is.finite(source) & source %in% invalid_codes
  outside_documented_range <- is.finite(source) & !invalid_source_code &
    is.finite(maximum) & source > maximum
  below_prespecified_minimum <- is.finite(source) & !invalid_source_code &
    is.finite(minimum) & source < minimum
  value <- source
  value[
    invalid_source_code | outside_documented_range |
      below_prespecified_minimum
  ] <- NA_real_
  flags <- list()
  flags[[paste0("invalid_source_code_", label)]] <- invalid_source_code
  flags[[paste0("outside_documented_range_", label)]] <- outside_documented_range
  flags[[paste0("below_prespecified_minimum_", label)]] <-
    below_prespecified_minimum
  list(source = source, value = value, flags = flags)
}

.ep_union_flags <- function(...) {
  collections <- list(...)
  out <- list()
  for (collection in collections) {
    for (name in names(collection)) {
      value <- as.logical(collection[[name]])
      value[is.na(value)] <- FALSE
      if (is.null(out[[name]])) {
        out[[name]] <- value
      } else {
        out[[name]] <- out[[name]] | value
      }
    }
  }
  out
}

.ep_collapse_flags <- function(flags) {
  if (!length(flags)) {
    return(character())
  }
  n <- length(flags[[1L]])
  out <- rep("", n)
  for (name in names(flags)) {
    flag <- as.logical(flags[[name]])
    flag[is.na(flag)] <- FALSE
    out[flag] <- ifelse(
      nzchar(out[flag]),
      paste0(out[flag], ";", name),
      name
    )
  }
  out[!nzchar(out)] <- NA_character_
  out
}

.ep_derive_visit <- function(
    panel,
    wave,
    analysis_sex,
    sex_discordant,
    age_raw,
    age_fixed,
    fasting_yes_code,
    fasting_no_code,
    tg_top_code_mg_dl,
    anthropometric_invalid_codes = c(993, 999),
    height_min_cm = 100,
    height_max_cm = 210,
    weight_max_kg = 150) {
  value <- function(name) panel[[paste0(name, "_", wave)]]
  tc <- .ep_numeric(value("tc_mg_dl"))
  hdl <- .ep_numeric(value("hdl_mg_dl"))
  glucose <- .ep_numeric(value("glucose_mg_dl"))
  tg <- .ep_numeric(value("tg_mg_dl"))
  waist_clean <- .ep_clean_anthropometric(
    value("waist_cm"), "waist", anthropometric_invalid_codes
  )
  height_clean <- .ep_clean_anthropometric(
    value("height_cm"), "height", anthropometric_invalid_codes,
    height_max_cm, height_min_cm
  )
  weight_clean <- .ep_clean_anthropometric(
    value("weight_kg"), "weight", anthropometric_invalid_codes, weight_max_kg
  )
  waist <- waist_clean$value
  height <- height_clean$value
  weight <- weight_clean$value
  fasting <- .ep_binary_status(
    value("fasting"), fasting_yes_code, fasting_no_code
  )
  top_coded <- if (identical(wave, "2015")) {
    .ep_binary_status(value("tg_top_coded"), 1, 0)
  } else {
    rep(NA_integer_, length(tc))
  }

  bmi <- compute_bmi(weight, height)
  chg_all_sample <- compute_chg(tc, glucose, hdl)
  chg <- chg_all_sample
  chg[is.na(fasting) | fasting != 1L] <- NA_real_
  wc <- positive_or_na(waist)
  cvai_raw <- compute_cvai(
    analysis_sex, age_raw, bmi, waist, tg, hdl
  )
  cvai_agefixed <- compute_cvai(
    analysis_sex, age_fixed, bmi, waist, tg, hdl
  )
  chg_wc <- chg * wc
  chg_cvai_raw <- chg * cvai_raw
  chg_cvai_agefixed <- chg * cvai_agefixed

  tg_symmetric_cap <- tg
  finite_tg <- is.finite(tg_symmetric_cap)
  tg_symmetric_cap[finite_tg] <- pmin(
    tg_symmetric_cap[finite_tg], tg_top_code_mg_dl
  )
  cvai_agefixed_symmetric_cap <- compute_cvai(
    analysis_sex,
    age_fixed,
    bmi,
    waist,
    tg_symmetric_cap,
    hdl
  )
  chg_cvai_symmetric_cap <- chg * cvai_agefixed_symmetric_cap
  if (identical(wave, "2015")) {
    chg_cvai_excluding_topcode <- chg_cvai_agefixed
    chg_cvai_excluding_topcode[is.na(top_coded) | top_coded == 1L] <- NA_real_
    topcode_value_mismatch <-
      (top_coded == 1L & (!is.finite(tg) | abs(tg - tg_top_code_mg_dl) > 1e-8)) |
      (top_coded == 0L & is.finite(tg) & tg > tg_top_code_mg_dl)
    topcode_value_mismatch[is.na(topcode_value_mismatch)] <- FALSE
  } else {
    chg_cvai_excluding_topcode <- chg_cvai_agefixed
    topcode_value_mismatch <- rep(FALSE, length(tc))
  }

  chg_flags <- .ep_union_flags(
    .ep_component_flags(tc, "tc"),
    .ep_component_flags(glucose, "glucose"),
    .ep_component_flags(hdl, "hdl"),
    list(
      missing_fasting_status = is.na(fasting),
      nonfasting = !is.na(fasting) & fasting == 0L
    )
  )
  waist_flags <- .ep_union_flags(
    .ep_component_flags(waist, "waist"), waist_clean$flags
  )
  shared_cvai_flags <- .ep_union_flags(
    .ep_component_flags(weight, "weight"), weight_clean$flags,
    .ep_component_flags(height, "height"), height_clean$flags,
    waist_flags,
    .ep_component_flags(tg, "tg"),
    .ep_component_flags(hdl, "hdl"),
    list(
      missing_sex = is.na(analysis_sex) & !sex_discordant,
      sex_discordant = sex_discordant
    )
  )
  cvai_fixed_flags <- .ep_union_flags(
    shared_cvai_flags,
    list(missing_age_fixed = !is.finite(age_fixed))
  )
  cvai_raw_flags <- .ep_union_flags(
    shared_cvai_flags,
    list(missing_age_raw = !is.finite(age_raw))
  )
  chg_wc_flags <- .ep_union_flags(chg_flags, waist_flags)
  chg_cvai_flags <- .ep_union_flags(chg_flags, cvai_fixed_flags)
  topcode_sensitivity_flags <- .ep_union_flags(
    chg_cvai_flags,
    if (identical(wave, "2015")) {
      list(
        missing_topcode_flag = is.na(top_coded),
        tg_top_coded = !is.na(top_coded) & top_coded == 1L
      )
    } else {
      list()
    }
  )

  list(
    tc_mg_dl = tc,
    hdl_mg_dl = hdl,
    glucose_mg_dl = glucose,
    tg_mg_dl = tg,
    waist_cm_source = waist_clean$source,
    height_cm_source = height_clean$source,
    weight_kg_source = weight_clean$source,
    waist_cm = waist,
    height_cm = height,
    weight_kg = weight,
    fasting_yes = fasting,
    tg_top_coded = top_coded,
    tg_topcode_value_mismatch = topcode_value_mismatch,
    tg_mg_dl_symmetric_cap = tg_symmetric_cap,
    bmi = bmi,
    chg_all_sample = chg_all_sample,
    chg = chg,
    wc = wc,
    cvai_raw = cvai_raw,
    cvai_agefixed = cvai_agefixed,
    cvai = cvai_agefixed,
    chg_wc = chg_wc,
    chg_cvai_raw = chg_cvai_raw,
    chg_cvai_agefixed = chg_cvai_agefixed,
    chg_cvai = chg_cvai_agefixed,
    cvai_agefixed_symmetric_cap = cvai_agefixed_symmetric_cap,
    chg_cvai_symmetric_cap = chg_cvai_symmetric_cap,
    chg_cvai_excluding_topcode = chg_cvai_excluding_topcode,
    chg_missing_reason = .ep_collapse_flags(chg_flags),
    cvai_raw_missing_reason = .ep_collapse_flags(cvai_raw_flags),
    cvai_agefixed_missing_reason = .ep_collapse_flags(cvai_fixed_flags),
    chg_wc_missing_reason = .ep_collapse_flags(chg_wc_flags),
    chg_cvai_missing_reason = .ep_collapse_flags(chg_cvai_flags),
    chg_cvai_topcode_sensitivity_missing_reason =
      .ep_collapse_flags(topcode_sensitivity_flags)
  )
}

.ep_add_visit_derivations <- function(panel, derived, wave) {
  for (name in names(derived)) {
    panel[[paste0(name, "_", wave)]] <- derived[[name]]
  }
  panel
}

.ep_two_point_metrics_years <- function(x_early, x_late, interval_years) {
  x_early <- .ep_numeric(x_early)
  x_late <- .ep_numeric(x_late)
  interval_years <- .ep_numeric(interval_years)
  complete_values <- is.finite(x_early) & is.finite(x_late)
  valid_interval <- is.finite(interval_years) & interval_years > 0
  twa <- rep(NA_real_, length(x_early))
  cumulative <- rep(NA_real_, length(x_early))
  annual_change <- rep(NA_real_, length(x_early))
  full <- complete_values & valid_interval
  twa[full] <- (x_early[full] + x_late[full]) / 2
  cumulative[full] <- twa[full] * interval_years[full]
  annual_change[full] <- (x_late[full] - x_early[full]) / interval_years[full]
  data.frame(
    twa = twa,
    cumulative = cumulative,
    annual_change = annual_change
  )
}

.ep_add_metric_set <- function(panel, stem, early_column, late_column) {
  metrics <- .ep_two_point_metrics_years(
    panel[[early_column]],
    panel[[late_column]],
    panel$exposure_interval_years
  )
  panel[[paste0(stem, "_twa")]] <- metrics$twa
  panel[[paste0(stem, "_cumulative")]] <- metrics$cumulative
  panel[[paste0(stem, "_annual_change")]] <- metrics$annual_change
  panel
}

.ep_threshold_table <- function(x_early, x_late, sex, exposure) {
  x_early <- .ep_numeric(x_early)
  x_late <- .ep_numeric(x_late)
  sex <- as.character(sex)
  groups <- c("male", "female")
  rows <- lapply(groups, function(group) {
    reference <- !is.na(sex) & sex == group &
      is.finite(x_early) & is.finite(x_late)
    data.frame(
      exposure = exposure,
      sex = group,
      threshold = if (any(reference, na.rm = TRUE)) {
        stats::median(x_early[reference], na.rm = TRUE)
      } else {
        NA_real_
      },
      reference_n = sum(reference, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.ep_apply_patterns <- function(panel, stem, early_column, late_column) {
  threshold_table <- .ep_threshold_table(
    panel[[early_column]],
    panel[[late_column]],
    panel$sex,
    stem
  )
  threshold_vector <- stats::setNames(
    threshold_table$threshold,
    threshold_table$sex
  )
  panel[[paste0(stem, "_pattern")]] <- classify_two_point_pattern(
    panel[[early_column]],
    panel[[late_column]],
    panel$sex,
    threshold_vector
  )
  list(panel = panel, thresholds = threshold_table)
}

# Pure core: accepts already standardized, in-memory wave frames and performs no
# file I/O. Required canonical names correspond to names(exposure_wave_maps).
build_exposure_panel_from_frames <- function(
    wave2011,
    wave2015,
    constants = get0("analysis_constants", inherits = TRUE, ifnotfound = list()),
    source_join_qc = NULL) {
  .ep_require_score_functions()
  required11 <- c(
    "ID", "tc_mg_dl", "hdl_mg_dl", "glucose_mg_dl", "tg_mg_dl",
    "fasting", "waist_cm", "height_cm", "weight_kg", "sex",
    "birth_year", "birth_month", "age_reported",
    "interview_year", "interview_month"
  )
  required15 <- c(
    "ID", "tc_mg_dl", "hdl_mg_dl", "glucose_mg_dl", "tg_mg_dl",
    "fasting", "tg_top_coded", "waist_cm", "height_cm", "weight_kg",
    "sex", "birth_year", "birth_month", "birth_year_fallback",
    "birth_month_fallback", "interview_year", "interview_month"
  )
  .ep_require_columns(wave2011, required11, "wave2011")
  .ep_require_columns(wave2015, required15, "wave2015")

  wave2011$ID <- .ep_clean_id(wave2011$ID, "2011")
  wave2015$ID <- .ep_clean_id(wave2015$ID, "2015")
  cross_wave <- .ep_inner_join_waves(wave2011, wave2015)
  panel <- cross_wave$data

  sex11 <- .ep_normalize_sex(panel$sex_2011)
  sex15 <- .ep_normalize_sex(panel$sex_2015)
  if ("sex_preload_2015" %in% names(panel)) {
    sex15_preload <- .ep_normalize_sex(panel$sex_preload_2015)
    sex15[is.na(sex15)] <- sex15_preload[is.na(sex15)]
  }
  sex_discordant <- !is.na(sex11) & !is.na(sex15) & sex11 != sex15
  panel$sex_2011_harmonized <- sex11
  panel$sex_2015_harmonized <- sex15
  panel$sex_discordant <- sex_discordant
  panel$sex <- sex11
  panel$sex[sex_discordant] <- NA_character_

  time11 <- .ep_decimal_interview_time(
    panel$interview_year_2011,
    panel$interview_month_2011
  )
  time15 <- .ep_decimal_interview_time(
    panel$interview_year_2015,
    panel$interview_month_2015
  )
  interval <- time15 - time11
  interval[!is.finite(interval) | interval <= 0] <- NA_real_
  panel$interview_time_2011 <- time11
  panel$interview_time_2015 <- time15
  panel$exposure_interval_years <- interval

  age11_derived <- .ep_completed_age(
    panel$birth_year_2011,
    panel$birth_month_2011,
    panel$interview_year_2011,
    panel$interview_month_2011
  )
  age11_reported <- .ep_numeric(panel$age_reported_2011)
  age11_reported[
    !is.finite(age11_reported) | age11_reported < 0 |
      age11_reported > 120
  ] <- NA_real_
  age11 <- .ep_first_finite(age11_reported, age11_derived)

  age15_primary <- .ep_completed_age(
    panel$birth_year_2015,
    panel$birth_month_2015,
    panel$interview_year_2015,
    panel$interview_month_2015
  )
  age15_fallback <- .ep_completed_age(
    panel$birth_year_fallback_2015,
    panel$birth_month_fallback_2015,
    panel$interview_year_2015,
    panel$interview_month_2015
  )
  age15 <- .ep_first_finite(age15_primary, age15_fallback)
  dob_pair_source15 <- ifelse(
    is.finite(age15_primary), "primary",
    ifelse(is.finite(age15_fallback), "fallback", NA_character_)
  )
  # Compatibility columns are deliberately identical: year and month are
  # selected as one validated DOB pair and are never mixed across sources.
  panel$birth_year_source_2015 <- dob_pair_source15
  panel$birth_month_source_2015 <- dob_pair_source15
  panel$dob_pair_source_2015 <- dob_pair_source15
  panel$age_raw_2011 <- age11
  panel$age_raw_2015 <- age15
  panel$age_fixed_2011 <- age11
  panel$age_fixed_2015 <- age11

  if ("education_2011" %in% names(panel)) {
    panel$education_2011 <- .ep_numeric(panel$education_2011)
  }
  if (all(c("education_update_2015", "education_2011") %in% names(panel))) {
    education15 <- .ep_numeric(panel$education_update_2015)
    carry_forward <- is.finite(education15) & education15 == 12
    education15[carry_forward] <- panel$education_2011[carry_forward]
    panel$education_2015_provisional_direct_or_2011 <- education15
  }

  fasting_yes_code <- .ep_or(constants$fasting_yes_code, 1)
  fasting_no_code <- .ep_or(constants$fasting_no_code, 2)
  anthropometric_invalid_codes <- .ep_or(
    constants$anthropometric_invalid_codes, c(993, 999)
  )
  height_max_cm <- .ep_or(constants$height_max_cm, 210)
  height_min_cm <- .ep_or(constants$height_min_cm, 100)
  weight_max_kg <- .ep_or(constants$weight_max_kg, 150)
  tg_top_code <- .ep_or(constants$tg_2015_top_code_mg_dl, 500)

  derived11 <- .ep_derive_visit(
    panel = panel,
    wave = "2011",
    analysis_sex = panel$sex,
    sex_discordant = panel$sex_discordant,
    age_raw = panel$age_raw_2011,
    age_fixed = panel$age_fixed_2011,
    fasting_yes_code = fasting_yes_code,
    fasting_no_code = fasting_no_code,
    tg_top_code_mg_dl = tg_top_code,
    anthropometric_invalid_codes = anthropometric_invalid_codes,
    height_min_cm = height_min_cm,
    height_max_cm = height_max_cm,
    weight_max_kg = weight_max_kg
  )
  panel <- .ep_add_visit_derivations(panel, derived11, "2011")
  derived15 <- .ep_derive_visit(
    panel = panel,
    wave = "2015",
    analysis_sex = panel$sex,
    sex_discordant = panel$sex_discordant,
    age_raw = panel$age_raw_2015,
    age_fixed = panel$age_fixed_2015,
    fasting_yes_code = fasting_yes_code,
    fasting_no_code = fasting_no_code,
    tg_top_code_mg_dl = tg_top_code,
    anthropometric_invalid_codes = anthropometric_invalid_codes,
    height_min_cm = height_min_cm,
    height_max_cm = height_max_cm,
    weight_max_kg = weight_max_kg
  )
  panel <- .ep_add_visit_derivations(panel, derived15, "2015")
  panel$fasting_both_yes <-
    panel$fasting_yes_2011 == 1L & panel$fasting_yes_2015 == 1L
  panel$fasting_both_yes[is.na(panel$fasting_both_yes)] <- FALSE

  metric_sets <- list(
    chg = c("chg_2011", "chg_2015"),
    wc = c("wc_2011", "wc_2015"),
    cvai_raw = c("cvai_raw_2011", "cvai_raw_2015"),
    cvai_agefixed = c("cvai_agefixed_2011", "cvai_agefixed_2015"),
    cvai = c("cvai_2011", "cvai_2015"),
    chg_wc = c("chg_wc_2011", "chg_wc_2015"),
    chg_cvai_raw = c("chg_cvai_raw_2011", "chg_cvai_raw_2015"),
    chg_cvai_agefixed = c(
      "chg_cvai_agefixed_2011", "chg_cvai_agefixed_2015"
    ),
    chg_cvai = c("chg_cvai_2011", "chg_cvai_2015"),
    chg_cvai_symmetric_cap = c(
      "chg_cvai_symmetric_cap_2011", "chg_cvai_symmetric_cap_2015"
    ),
    chg_cvai_excluding_topcode = c(
      "chg_cvai_excluding_topcode_2011",
      "chg_cvai_excluding_topcode_2015"
    )
  )
  for (stem in names(metric_sets)) {
    panel <- .ep_add_metric_set(
      panel,
      stem,
      metric_sets[[stem]][1L],
      metric_sets[[stem]][2L]
    )
  }

  chg_wc_patterns <- .ep_apply_patterns(
    panel, "chg_wc", "chg_wc_2011", "chg_wc_2015"
  )
  panel <- chg_wc_patterns$panel
  chg_cvai_patterns <- .ep_apply_patterns(
    panel, "chg_cvai", "chg_cvai_2011", "chg_cvai_2015"
  )
  panel <- chg_cvai_patterns$panel

  panel$chg_wc_window_complete <-
    is.finite(panel$chg_wc_2011) & is.finite(panel$chg_wc_2015)
  panel$chg_cvai_window_complete <-
    is.finite(panel$chg_cvai_2011) & is.finite(panel$chg_cvai_2015)

  join_qc <- rbind(source_join_qc, cross_wave$qc)
  rownames(join_qc) <- NULL
  thresholds <- rbind(
    chg_wc_patterns$thresholds,
    chg_cvai_patterns$thresholds
  )
  rownames(thresholds) <- NULL
  attr(panel, "exposure_join_qc") <- join_qc
  attr(panel, "exposure_pattern_thresholds") <- thresholds
  attr(panel, "exposure_build_rules") <- list(
    primary_exposure = .ep_or(constants$primary_exposure, "chg_wc_twa"),
    key_secondary_exposure = .ep_or(
      constants$key_secondary_exposure,
      "chg_cvai_twa"
    ),
    cvai_longitudinal_age = "2011/12 age fixed at both visits",
    assessment_dob =
      "validated complete DOB pair; primary then complete fallback; no mixing",
    education_2015 = paste(
      "provisional direct-or-2011 field is not authorized for analysis;",
      "audited 2013 recursive history is not implemented here"
    ),
    fasting = "binary Yes/No; no fasting-duration inference",
    anthropometric_invalid_codes = anthropometric_invalid_codes,
    height_min_cm = height_min_cm,
    height_max_cm = height_max_cm,
    weight_max_kg = weight_max_kg,
    tg_2015_top_code_mg_dl = tg_top_code,
    pattern_cutpoint = "sex-specific 2011/12 median among complete windows"
  )
  class(panel) <- unique(c("charls_exposure_panel", class(panel)))
  panel
}

# Public archive-backed builder. No participant records are written or printed.
build_exposure_panel <- function(
    archive_paths = .ep_global_or("archive_paths", NULL),
    archive_members = .ep_global_or("archive_members", NULL),
    wave_maps = get0("exposure_wave_maps", inherits = TRUE, ifnotfound = NULL),
    constants = get0("analysis_constants", inherits = TRUE, ifnotfound = list()),
    archive_reader = NULL,
    wave2011_interview_map = c(
      interview_year = "iyear",
      interview_month = "imonth"
    )) {
  .ep_require_score_functions()
  if (is.null(archive_paths) || is.null(archive_members) || is.null(wave_maps)) {
    stop(
      "Source config.R and wave_maps.R, or pass archive_paths, ",
      "archive_members, and wave_maps explicitly.",
      call. = FALSE
    )
  }
  sources <- .ep_read_exposure_sources(
    archive_paths = archive_paths,
    archive_members = archive_members,
    wave_maps = wave_maps,
    archive_reader = archive_reader,
    wave2011_interview_map = wave2011_interview_map
  )
  build_exposure_panel_from_frames(
    wave2011 = sources$wave2011,
    wave2015 = sources$wave2015,
    constants = constants,
    source_join_qc = sources$join_qc
  )
}

.ep_count_status <- function(values, labels, variable, wave) {
  status <- labels(values)
  counts <- table(factor(status, levels = unique(status)), useNA = "no")
  data.frame(
    variable = variable,
    wave = wave,
    status = names(counts),
    n = as.integer(counts),
    stringsAsFactors = FALSE
  )
}

.ep_reason_count <- function(values, exposure, wave) {
  values <- values[!is.na(values) & nzchar(values)]
  if (!length(values)) {
    return(data.frame(
      exposure = character(),
      wave = character(),
      reason = character(),
      n = integer(),
      stringsAsFactors = FALSE
    ))
  }
  reasons <- unlist(strsplit(values, ";", fixed = TRUE), use.names = FALSE)
  counts <- sort(table(reasons), decreasing = TRUE)
  data.frame(
    exposure = exposure,
    wave = wave,
    reason = names(counts),
    n = as.integer(counts),
    stringsAsFactors = FALSE
  )
}

# Aggregate-only QC. The returned tables never contain IDs or row-level values.
exposure_panel_qc <- function(panel) {
  if (!is.data.frame(panel)) {
    stop("panel must be a data.frame.", call. = FALSE)
  }
  .ep_require_columns(
    panel,
    c(
      "fasting_yes_2011", "fasting_yes_2015", "tg_top_coded_2015",
      "chg_wc_2011", "chg_wc_2015", "chg_cvai_2011", "chg_cvai_2015",
      "chg_wc_pattern", "chg_cvai_pattern"
    ),
    "panel"
  )

  sample_flow <- data.frame(
    metric = c(
      "cross_wave_panel",
      "fasting_yes_at_both_visits",
      "complete_chg_wc_window",
      "complete_chg_cvai_window",
      "positive_exposure_interval"
    ),
    n = c(
      nrow(panel),
      sum(panel$fasting_both_yes, na.rm = TRUE),
      sum(is.finite(panel$chg_wc_2011) & is.finite(panel$chg_wc_2015)),
      sum(is.finite(panel$chg_cvai_2011) & is.finite(panel$chg_cvai_2015)),
      sum(is.finite(panel$exposure_interval_years) &
        panel$exposure_interval_years > 0)
    ),
    stringsAsFactors = FALSE
  )

  fasting_label <- function(x) {
    ifelse(is.na(x), "missing", ifelse(x == 1L, "yes", "no"))
  }
  fasting <- rbind(
    .ep_count_status(panel$fasting_yes_2011, fasting_label, "fasting", "2011"),
    .ep_count_status(panel$fasting_yes_2015, fasting_label, "fasting", "2015")
  )
  topcode_label <- function(x) {
    ifelse(is.na(x), "missing", ifelse(x == 1L, "yes", "no"))
  }
  top_coding <- .ep_count_status(
    panel$tg_top_coded_2015,
    topcode_label,
    "tg_top_coded",
    "2015"
  )
  top_coding <- rbind(
    top_coding,
    data.frame(
      variable = "tg_topcode_value_mismatch",
      wave = "2015",
      status = "yes",
      n = sum(panel$tg_topcode_value_mismatch_2015, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  )

  reason_specs <- list(
    c("chg_missing_reason_2011", "chg", "2011"),
    c("chg_missing_reason_2015", "chg", "2015"),
    c("cvai_agefixed_missing_reason_2011", "cvai_agefixed", "2011"),
    c("cvai_agefixed_missing_reason_2015", "cvai_agefixed", "2015"),
    c("chg_wc_missing_reason_2011", "chg_wc", "2011"),
    c("chg_wc_missing_reason_2015", "chg_wc", "2015"),
    c("chg_cvai_missing_reason_2011", "chg_cvai", "2011"),
    c("chg_cvai_missing_reason_2015", "chg_cvai", "2015"),
    c(
      "chg_cvai_topcode_sensitivity_missing_reason_2015",
      "chg_cvai_excluding_topcode",
      "2015"
    )
  )
  missing_reasons <- do.call(rbind, lapply(reason_specs, function(spec) {
    .ep_reason_count(panel[[spec[1L]]], spec[2L], spec[3L])
  }))
  rownames(missing_reasons) <- NULL

  exposure_specs <- list(
    c("chg", "chg_2011", "chg_2015"),
    c("wc", "wc_2011", "wc_2015"),
    c("cvai_raw", "cvai_raw_2011", "cvai_raw_2015"),
    c("cvai_agefixed", "cvai_agefixed_2011", "cvai_agefixed_2015"),
    c("chg_wc", "chg_wc_2011", "chg_wc_2015"),
    c("chg_cvai", "chg_cvai_2011", "chg_cvai_2015")
  )
  exposure_completeness <- do.call(rbind, lapply(exposure_specs, function(spec) {
    data.frame(
      exposure = spec[1L],
      wave = c("2011", "2015", "both"),
      complete_n = c(
        sum(is.finite(panel[[spec[2L]]])),
        sum(is.finite(panel[[spec[3L]]])),
        sum(is.finite(panel[[spec[2L]]]) & is.finite(panel[[spec[3L]]]))
      ),
      denominator_n = nrow(panel),
      stringsAsFactors = FALSE
    )
  }))
  rownames(exposure_completeness) <- NULL

  pattern_counts <- do.call(rbind, lapply(
    c("chg_wc_pattern", "chg_cvai_pattern"),
    function(column) {
      value <- as.character(panel[[column]])
      value[is.na(value)] <- "missing"
      counts <- table(factor(
        value,
        levels = c("low-low", "low-high", "high-low", "high-high", "missing")
      ))
      data.frame(
        exposure = sub("_pattern$", "", column),
        pattern = names(counts),
        n = as.integer(counts),
        stringsAsFactors = FALSE
      )
    }
  ))

  list(
    sample_flow = sample_flow,
    source_joins = attr(panel, "exposure_join_qc", exact = TRUE),
    fasting = fasting,
    top_coding = top_coding,
    missing_reasons = missing_reasons,
    exposure_completeness = exposure_completeness,
    pattern_counts = pattern_counts,
    pattern_thresholds = attr(
      panel,
      "exposure_pattern_thresholds",
      exact = TRUE
    ),
    build_rules = attr(panel, "exposure_build_rules", exact = TRUE)
  )
}

# Pure synthetic self-check: no archive access, no file writes, no printing.
run_build_exposure_panel_self_tests <- function() {
  .ep_require_score_functions()
  ids11 <- c("12345678901", "12345678902", "98765432101", "98765432102")
  ids15 <- canonical_charls_id(ids11)
  wave2011 <- data.frame(
    ID = ids11,
    tc_mg_dl = c(180, 200, 190, 210),
    hdl_mg_dl = c(50, 45, 55, 60),
    glucose_mg_dl = c(90, 110, 95, 105),
    tg_mg_dl = c(120, 140, 600, 160),
    fasting = c(1, 1, 1, 1),
    blood_weight = c(1, 1, 1, 1),
    waist_cm = c(80, 90, 78, 88),
    height_cm = c(170, 172, 160, 162),
    weight_kg = c(65, 75, 55, 63),
    sex = c(1, 1, 2, 2),
    birth_year = c(1955, 1950, 1960, 1958),
    birth_month = c(6, 7, 8, 9),
    age_reported = c(56, 61, 51, 53),
    education = c(4, 5, 3, 6),
    interview_year = c(2011, 2011, 2011, 2011),
    interview_month = c(7, 8, 9, 10),
    stringsAsFactors = FALSE
  )
  wave2015 <- data.frame(
    ID = ids15,
    tc_mg_dl = c(185, 205, 195, 215),
    hdl_mg_dl = c(51, 46, 56, 61),
    glucose_mg_dl = c(92, 112, 97, 107),
    tg_mg_dl = c(125, 145, 500, 165),
    fasting = c(1, 2, 1, 1),
    tg_top_coded = c(0, 0, 1, 0),
    blood_weight = c(1, 1, 1, 1),
    waist_cm = c(81, 91, 79, 89),
    height_cm = c(170, 172, 160, 162),
    weight_kg = c(66, 76, 56, 64),
    sex = c(1, 1, 2, 2),
    sex_preload = c(1, 1, 2, 2),
    birth_year = c(1955, 1950, 1960, 1958),
    birth_month = c(6, 7, 8, 9),
    birth_year_fallback = c(1955, 1950, 1960, 1958),
    birth_month_fallback = c(6, 7, 8, 9),
    education_update = c(12, 6, 12, 7),
    interview_year = c(2015, 2015, 2015, 2015),
    interview_month = c(7, 8, 9, 10),
    stringsAsFactors = FALSE
  )
  constants <- list(
    primary_exposure = "chg_wc_twa",
    key_secondary_exposure = "chg_cvai_twa",
    fasting_yes_code = 1,
    fasting_no_code = 2,
    anthropometric_invalid_codes = c(993, 999),
    height_min_cm = 100,
    height_max_cm = 210,
    weight_max_kg = 150,
    tg_2015_top_code_mg_dl = 500
  )
  panel <- build_exposure_panel_from_frames(
    wave2011,
    wave2015,
    constants = constants
  )
  qc <- exposure_panel_qc(panel)

  stopifnot(
    nrow(panel) == 4L,
    identical(panel$ID, ids15),
    all(is.finite(panel$exposure_interval_years)),
    is.finite(panel$chg_wc_twa[1L]),
    is.na(panel$chg_wc_2015[2L]),
    grepl("nonfasting", panel$chg_wc_missing_reason_2015[2L], fixed = TRUE),
    is.finite(panel$chg_cvai_2015[3L]),
    is.na(panel$chg_cvai_excluding_topcode_2015[3L]),
    panel$tg_mg_dl_symmetric_cap_2011[3L] == 500,
    any(abs(panel$cvai_raw_2015 - panel$cvai_agefixed_2015) > 0, na.rm = TRUE),
    identical(
      levels(panel$chg_wc_pattern),
      c("low-low", "low-high", "high-low", "high-high")
    ),
    is.list(qc),
    all(vapply(
      qc[vapply(qc, is.data.frame, logical(1))],
      function(x) !"ID" %in% names(x),
      logical(1)
    )),
    all(is.finite(attr(panel, "exposure_pattern_thresholds")$reference_n)),
    is.na(.ep_clean_id("1234567890A", "2011", strict = FALSE)),
    is.na(.ep_two_point_metrics_years(1, 2, NA_real_)$twa)
  )

  wave2015_bad <- wave2015
  wave2015_bad$waist_cm[1L] <- 999
  wave2015_bad$height_cm[2L] <- 993
  wave2015_bad$weight_kg[3L] <- 999
  wave2015_bad$birth_month[4L] <- 999
  bad_panel <- build_exposure_panel_from_frames(
    wave2011, wave2015_bad, constants = constants
  )
  stopifnot(
    is.na(bad_panel$chg_wc_2015[1L]),
    grepl(
      "invalid_source_code_waist",
      bad_panel$chg_wc_missing_reason_2015[1L], fixed = TRUE
    ),
    is.na(bad_panel$chg_cvai_2015[2L]),
    grepl(
      "invalid_source_code_height",
      bad_panel$chg_cvai_missing_reason_2015[2L], fixed = TRUE
    ),
    is.na(bad_panel$chg_cvai_2015[3L]),
    grepl(
      "invalid_source_code_weight",
      bad_panel$chg_cvai_missing_reason_2015[3L], fixed = TRUE
    ),
    identical(bad_panel$birth_month_source_2015[4L], "fallback"),
    is.finite(bad_panel$age_raw_2015[4L])
  )
  wave2015_low_height <- wave2015
  wave2015_low_height$height_cm[1L] <- 99.9
  low_height_panel <- build_exposure_panel_from_frames(
    wave2011, wave2015_low_height, constants = constants
  )
  stopifnot(
    is.na(low_height_panel$chg_cvai_2015[1L]),
    grepl(
      "below_prespecified_minimum_height",
      low_height_panel$chg_cvai_missing_reason_2015[1L], fixed = TRUE
    )
  )
  invisible(TRUE)
}
