# In-memory construction of wave-specific alive/death tracking states.
#
# The builder reads only the explicitly mapped Sample_Infor columns, preserves
# IDs only in memory, and performs no persistent writes. Aggregate QC helpers
# deliberately omit identifiers and participant rows.

.ft_require_dependencies <- function() {
  required <- c("charls_normalize_fixed_id")
  missing <- required[!vapply(
    required, exists, logical(1L), mode = "function", inherits = TRUE
  )]
  if (length(missing)) {
    stop(
      "Source archive_io.R before build_followup_tracking.R; missing: ",
      paste(missing, collapse = ", "), call. = FALSE
    )
  }
  invisible(TRUE)
}

.ft_require_columns <- function(data, columns, label) {
  if (!is.data.frame(data)) stop(label, " must be a data.frame.", call. = FALSE)
  missing <- setdiff(columns, names(data))
  if (length(missing)) {
    stop(label, " is missing: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  invisible(TRUE)
}

.ft_numeric <- function(x) {
  output <- suppressWarnings(as.numeric(x))
  output[!is.finite(output)] <- NA_real_
  output
}

.ft_standardize_wave <- function(data, wave, map) {
  .ft_require_dependencies()
  wave <- as.integer(wave)
  if (!wave %in% c(2015L, 2018L, 2020L)) {
    stop("Tracking wave must be 2015, 2018, or 2020.", call. = FALSE)
  }
  required_map <- c("id", "died", "interview_year", "interview_month")
  if (!all(required_map %in% names(map))) {
    stop("Tracking map is incomplete for wave ", wave, ".", call. = FALSE)
  }
  .ft_require_columns(data, unname(map[required_map]), paste0("wave ", wave))
  id <- charls_normalize_fixed_id(
    data[[map[["id"]]]], 12L, strict = TRUE,
    name = paste0(wave, " tracking ID")
  )
  if (anyNA(id) || any(!nzchar(id)) || anyDuplicated(id)) {
    stop("Wave ", wave, " tracking IDs must be complete and unique.",
         call. = FALSE)
  }
  died_raw <- .ft_numeric(data[[map[["died"]]]])
  invalid_died <- !is.na(died_raw) & !(died_raw %in% c(0, 1))
  if (any(invalid_died)) {
    stop("Wave ", wave, " has nonbinary `died` values.", call. = FALSE)
  }
  year <- .ft_numeric(data[[map[["interview_year"]]]])
  month <- .ft_numeric(data[[map[["interview_month"]]]])
  valid_date <- !is.na(year) & !is.na(month) & month %in% 1:12
  data.frame(
    ID = id,
    wave = wave,
    died = as.logical(died_raw),
    alive = ifelse(is.na(died_raw), NA, died_raw == 0),
    interview_year = ifelse(valid_date, year, NA_real_),
    interview_month = ifelse(valid_date, month, NA_real_),
    tracking_date_available = valid_date,
    stringsAsFactors = FALSE
  )
}

#' Build 2015/2018/2020 Sample_Infor tracking in long format.
build_followup_tracking_panel <- function(
    archive_paths,
    archive_members,
    tracking_maps,
    archive_reader = NULL) {
  .ft_require_dependencies()
  if (is.null(archive_reader)) {
    archive_reader <- get0(
      "charls_read_dta_columns", mode = "function", inherits = TRUE
    )
  }
  if (!is.function(archive_reader)) {
    stop("A compatible archive reader is required.", call. = FALSE)
  }
  waves <- c(2015L, 2018L, 2020L)
  path_keys <- c(`2015` = "wave2015_questionnaire", `2018` = "wave2018",
                 `2020` = "wave2020")
  rows <- lapply(waves, function(wave) {
    wave_key <- paste0("wave", wave)
    map <- tracking_maps[[wave_key]]
    if (is.null(map)) stop("Missing tracking map for ", wave_key, ".",
                           call. = FALSE)
    archive <- archive_paths[[path_keys[[as.character(wave)]]]]
    member <- archive_members[[wave_key]][["sample"]]
    if (is.null(archive) || is.null(member)) {
      stop("Missing archive/member configuration for ", wave_key, ".",
           call. = FALSE)
    }
    columns <- unique(unname(map[c(
      "id", "died", "interview_year", "interview_month"
    )]))
    frame <- archive_reader(archive, member, columns)
    .ft_standardize_wave(frame, wave, map)
  })
  panel <- do.call(rbind, rows)
  rownames(panel) <- NULL
  key <- paste(panel$wave, panel$ID, sep = "::")
  if (anyDuplicated(key)) {
    stop("The long tracking panel contains duplicated wave-person keys.",
         call. = FALSE)
  }
  panel
}

followup_tracking_panel_qc <- function(panel) {
  .ft_require_columns(
    panel,
    c(
      "ID", "wave", "died", "alive", "interview_year",
      "interview_month", "tracking_date_available"
    ),
    "tracking panel"
  )
  waves <- sort(unique(as.integer(panel$wave)))
  do.call(rbind, lapply(waves, function(wave) {
    rows <- panel$wave == wave
    data.frame(
      wave = wave,
      records_n = sum(rows),
      unique_ids_n = length(unique(panel$ID[rows])),
      alive_n = sum(panel$alive[rows] %in% TRUE),
      died_n = sum(panel$died[rows] %in% TRUE),
      death_status_missing_n = sum(is.na(panel$died[rows])),
      tracking_date_available_n = sum(
        panel$tracking_date_available[rows] %in% TRUE
      ),
      stringsAsFactors = FALSE
    )
  }))
}

#' Aggregate integrity checks against the long cognition panel.
followup_tracking_cognition_qc <- function(tracking_panel, cognition_panel) {
  .ft_require_columns(
    cognition_panel,
    c("ID", "wave", "protocol_harmonized_cognition"),
    "cognition panel"
  )
  waves <- c(2015L, 2018L, 2020L)
  do.call(rbind, lapply(waves, function(wave) {
    tracking <- tracking_panel[tracking_panel$wave == wave, , drop = FALSE]
    cognition <- cognition_panel[cognition_panel$wave == wave,
      c("ID", "protocol_harmonized_cognition"), drop = FALSE]
    if (anyDuplicated(tracking$ID) || anyDuplicated(cognition$ID)) {
      stop("Tracking/cognition keys must be unique within wave ", wave, ".",
           call. = FALSE)
    }
    index <- match(tracking$ID, cognition$ID)
    score <- cognition$protocol_harmonized_cognition[index]
    score_available <- is.finite(score)
    data.frame(
      wave = wave,
      tracking_records_n = nrow(tracking),
      cognition_source_matched_n = sum(!is.na(index)),
      valid_score_n = sum(score_available),
      died_with_valid_score_n = sum(
        tracking$died %in% TRUE & score_available
      ),
      alive_with_valid_score_n = sum(
        tracking$alive %in% TRUE & score_available
      ),
      alive_without_valid_score_n = sum(
        tracking$alive %in% TRUE & !score_available
      ),
      unknown_death_status_with_valid_score_n = sum(
        is.na(tracking$died) & score_available
      ),
      stringsAsFactors = FALSE
    )
  }))
}

run_build_followup_tracking_self_tests <- function() {
  if (!exists("charls_normalize_fixed_id", mode = "function", inherits = TRUE)) {
    charls_normalize_fixed_id <- function(x, width, strict, name) {
      value <- as.character(x)
      if (strict && any(nchar(value) != width)) stop(name, " invalid")
      value
    }
  }
  map <- c(
    id = "ID", died = "died", interview_year = "iyear",
    interview_month = "imonth"
  )
  frame <- data.frame(
    ID = c("000000000001", "000000000002", "000000000003"),
    died = c(0, 1, NA),
    iyear = c(2018, NA, 2018),
    imonth = c(7, NA, 13),
    stringsAsFactors = FALSE
  )
  standardized <- .ft_standardize_wave(frame, 2018, map)
  qc <- followup_tracking_panel_qc(standardized)
  cognition <- data.frame(
    ID = frame$ID,
    wave = 2018L,
    protocol_harmonized_cognition = c(10, NA, 12),
    stringsAsFactors = FALSE
  )
  joint <- followup_tracking_cognition_qc(standardized, cognition)
  joint <- joint[joint$wave == 2018L, , drop = FALSE]
  stopifnot(
    qc$records_n == 3L,
    qc$alive_n == 1L,
    qc$died_n == 1L,
    qc$death_status_missing_n == 1L,
    qc$tracking_date_available_n == 1L,
    joint$died_with_valid_score_n == 0L,
    joint$alive_with_valid_score_n == 1L,
    joint$unknown_death_status_with_valid_score_n == 1L
  )
  invalid <- frame
  invalid$died[1L] <- 2
  failed <- try(.ft_standardize_wave(invalid, 2018, map), silent = TRUE)
  stopifnot(inherits(failed, "try-error"))
  invisible(TRUE)
}
