# In-memory construction of the longitudinal CHARLS cognition panel.
#
# Public dependency contracts
# ---------------------------
# archive_io.R currently provides:
#
#   charls_read_dta_columns(archive, member, columns) -> data.frame
#   charls_2011_id_to_panel(id, strict = TRUE) -> character
#   charls_normalize_fixed_id(x, width, strict = TRUE, name) -> character
#
# The reader is required to materialise only the requested columns in a
# session-scoped temporary location and must not print or persist records.
# A replacement `archive_reader` supplied to build_cognition_panel() must use
# the same three-argument contract.
#
# cognition_scores.R may continue to add process flags, but its stable public
# scorer contract is:
#
#   score_charls_cognition(data, wave, multiselect_encoding) -> data.frame
#
# with one output row per input row and, at minimum, immediate_recall,
# delayed_recall, episodic_memory, orientation, serial_7, drawing,
# mental_intactness, protocol_harmonized_cognition, global_cognition, and
# proxy_excluded. Additional scorer columns are preserved in the long panel.
#
# This file performs no persistent writes and does not print participant rows.

.cp_or <- function(x, fallback) {
  if (is.null(x) || length(x) == 0L) fallback else x
}

.cp_global_or <- function(name, fallback = NULL) {
  get0(name, envir = .GlobalEnv, inherits = FALSE, ifnotfound = fallback)
}

.cp_required_score_columns <- c(
  "immediate_recall",
  "delayed_recall",
  "episodic_memory",
  "orientation",
  "serial_7",
  "drawing",
  "mental_intactness",
  "protocol_harmonized_cognition",
  "global_cognition",
  "proxy_excluded"
)

.cp_require_dependencies <- function() {
  functions <- c(
    "charls_2011_id_to_panel",
    "charls_normalize_fixed_id",
    "score_charls_cognition"
  )
  missing <- functions[!vapply(
    functions,
    exists,
    logical(1),
    mode = "function",
    inherits = TRUE
  )]
  if (length(missing)) {
    stop(
      "Source archive_io.R and cognition_scores.R before this file; missing: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.cp_require_columns <- function(data, columns, label) {
  if (!is.data.frame(data)) {
    stop(label, " must be a data.frame.", call. = FALSE)
  }
  if (anyDuplicated(names(data))) {
    stop(label, " contains duplicated column names.", call. = FALSE)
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

.cp_scorer_input_columns <- function(wave_map, wave) {
  if (is.null(wave_map$id)) {
    stop("Cognition map for wave ", wave, " has no ID field.", call. = FALSE)
  }
  # The unified primary and conventional scores use the first learning trial.
  # Later trials remain reserved for score_charls_learning_sensitivity().
  first_trial <- if (length(wave_map$immediate_trials)) {
    wave_map$immediate_trials[[1L]]
  } else {
    character()
  }
  scorer_specific <- switch(
    as.character(wave),
    `2018` = "dc028_w4_1",
    `2020` = c("dc010_1", paste0("dc011_s", 1:5)),
    character()
  )
  unique(c(
    wave_map$id,
    first_trial,
    wave_map$delayed,
    wave_map$orientation,
    wave_map$serial_status,
    wave_map$serial_answers,
    wave_map$drawing,
    wave_map$proxy,
    scorer_specific
  ))
}

.cp_resolve_reader <- function(archive_reader = NULL) {
  if (is.function(archive_reader)) {
    return(archive_reader)
  }
  if (exists("charls_read_dta_columns", mode = "function", inherits = TRUE)) {
    return(get(
      "charls_read_dta_columns",
      mode = "function",
      inherits = TRUE
    ))
  }
  stop(
    "No archive reader is available; source archive_io.R or supply one.",
    call. = FALSE
  )
}

.cp_standardize_requested_names <- function(data, requested, label) {
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  index <- match(tolower(requested), tolower(names(data)))
  if (anyNA(index)) {
    stop(
      label, " reader omitted required columns: ",
      paste(requested[is.na(index)], collapse = ", "),
      call. = FALSE
    )
  }
  output <- data[, index, drop = FALSE]
  names(output) <- requested
  output
}

.cp_read_columns <- function(reader, archive, member, columns, label) {
  result <- reader(
    archive = unname(archive),
    member = unname(member),
    columns = unique(columns)
  )
  .cp_standardize_requested_names(result, unique(columns), label)
}

.cp_normalize_id <- function(id, wave, label, strict = TRUE) {
  output <- if (identical(as.character(wave), "2011")) {
    charls_2011_id_to_panel(id, strict = strict)
  } else {
    charls_normalize_fixed_id(
      id,
      width = 12L,
      strict = strict,
      name = paste(wave, label, "ID")
    )
  }
  if (strict && anyNA(output)) {
    stop(
      wave, " ", label, " has missing normalized IDs: n=", sum(is.na(output)),
      ".",
      call. = FALSE
    )
  }
  output
}

.cp_assert_unique_id <- function(data, label) {
  .cp_require_columns(data, "ID", label)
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

.cp_as_numeric <- function(x) {
  if (inherits(x, "haven_labelled") || inherits(x, "haven_labelled_spss")) {
    x <- haven::zap_labels(haven::zap_missing(x))
  }
  suppressWarnings(as.numeric(x))
}

.cp_month_index <- function(year, month) {
  year <- .cp_as_numeric(year)
  month <- .cp_as_numeric(month)
  valid <- is.finite(year) & is.finite(month) &
    year == trunc(year) & month == trunc(month) & month >= 1 & month <= 12
  output <- rep(NA_real_, length(year))
  output[valid] <- year[valid] * 12 + month[valid] - 1
  output
}

.cp_any_source_response <- function(data, id_column) {
  columns <- setdiff(names(data), id_column)
  if (!length(columns)) {
    return(rep(FALSE, nrow(data)))
  }
  rowSums(!is.na(data[, columns, drop = FALSE])) > 0L
}

.cp_score_wave_from_frames <- function(
    cognition,
    dates,
    wave,
    wave_map,
    date_map,
    scorer,
    multiselect_encoding) {
  scorer_columns <- .cp_scorer_input_columns(wave_map, wave)
  .cp_require_columns(cognition, scorer_columns, paste(wave, "cognition"))
  .cp_require_columns(
    dates,
    c(wave_map$id, date_map$year, date_map$month),
    paste(wave, "date module")
  )

  cognition$ID <- .cp_normalize_id(
    cognition[[wave_map$id]], wave, "cognition"
  )
  date_id <- .cp_normalize_id(
    dates[[wave_map$id]], wave, "date module", strict = FALSE
  )
  invalid_date_id <- is.na(date_id)
  if (any(invalid_date_id)) {
    dates <- dates[!invalid_date_id, , drop = FALSE]
    date_id <- date_id[!invalid_date_id]
  }
  dates$ID <- date_id
  .cp_assert_unique_id(cognition, paste(wave, "cognition"))
  .cp_assert_unique_id(dates, paste(wave, "date module"))

  date_index <- match(cognition$ID, dates$ID)
  interview_year <- dates[[date_map$year]][date_index]
  interview_month <- dates[[date_map$month]][date_index]
  month_index <- .cp_month_index(interview_year, interview_month)

  score_input <- cognition[, scorer_columns, drop = FALSE]
  scores <- scorer(
    data = score_input,
    wave = as.character(wave),
    multiselect_encoding = multiselect_encoding
  )
  scores <- as.data.frame(scores, stringsAsFactors = FALSE)
  if (nrow(scores) != nrow(cognition)) {
    stop(
      "The cognition scorer changed row count for wave ", wave, ".",
      call. = FALSE
    )
  }
  .cp_require_columns(scores, .cp_required_score_columns, paste(wave, "scores"))

  component_columns <- c(
    "immediate_recall", "delayed_recall", "orientation", "serial_7", "drawing"
  )
  protocol_components <- c(
    "immediate_recall", "orientation", "serial_7", "drawing"
  )
  source_any <- .cp_any_source_response(score_input, wave_map$id)
  proxy_flag_available_wave <- length(wave_map$proxy) == 1L

  output <- data.frame(
    ID = cognition$ID,
    wave = as.integer(wave),
    interview_year = .cp_as_numeric(interview_year),
    interview_month = .cp_as_numeric(interview_month),
    interview_month_index = month_index,
    date_row_linked = !is.na(date_index),
    date_valid = is.finite(month_index),
    cognition_source_any_response = source_any,
    cognition_source_all_missing = !source_any,
    stringsAsFactors = FALSE
  )
  output <- cbind(output, scores)
  output$conventional_global_cognition <- output$global_cognition
  output$protocol_score_available <-
    is.finite(.cp_as_numeric(output$protocol_harmonized_cognition))
  output$conventional_score_available <-
    is.finite(.cp_as_numeric(output$conventional_global_cognition))
  output$protocol_components_complete <- rowSums(
    !is.na(output[, protocol_components, drop = FALSE])
  ) == length(protocol_components)
  output$conventional_components_complete <- rowSums(
    !is.na(output[, component_columns, drop = FALSE])
  ) == length(component_columns)
  output$any_core_component_missing <- rowSums(
    is.na(output[, component_columns, drop = FALSE])
  ) > 0L
  output$proxy_flag_available_wave <- proxy_flag_available_wave
  output$proxy_status_known <- !is.na(output$proxy_excluded)
  output$protocol_score_out_of_range <-
    !is.na(output$protocol_harmonized_cognition) &
    (output$protocol_harmonized_cognition < 0 |
      output$protocol_harmonized_cognition > 21)
  output$conventional_score_out_of_range <-
    !is.na(output$conventional_global_cognition) &
    (output$conventional_global_cognition < 0 |
      output$conventional_global_cognition > 21)
  output$process_issue <-
    !output$date_valid |
    output$cognition_source_all_missing |
    !output$protocol_score_available |
    output$protocol_score_out_of_range |
    output$conventional_score_out_of_range |
    (!is.na(output$proxy_excluded) & output$proxy_excluded)

  qc <- data.frame(
    wave = as.integer(wave),
    cognition_source_n = nrow(cognition),
    date_source_n = nrow(dates),
    date_linked_n = sum(!is.na(date_index)),
    date_unlinked_n = sum(is.na(date_index)),
    date_valid_n = sum(is.finite(month_index)),
    date_invalid_id_rows_dropped = sum(invalid_date_id),
    stringsAsFactors = FALSE
  )
  rownames(output) <- NULL
  list(data = output, join_qc = qc)
}

.cp_rbind_fill <- function(data_list) {
  all_names <- unique(unlist(lapply(data_list, names), use.names = FALSE))
  aligned <- lapply(data_list, function(data) {
    missing <- setdiff(all_names, names(data))
    for (name in missing) data[[name]] <- NA
    data[, all_names, drop = FALSE]
  })
  output <- do.call(rbind, aligned)
  rownames(output) <- NULL
  output
}

.cp_add_time_scales <- function(panel) {
  panel$wave_order <- match(panel$wave, c(2011L, 2013L, 2015L, 2018L, 2020L))
  landmark <- panel[
    panel$wave == 2015L,
    c("ID", "interview_month_index"),
    drop = FALSE
  ]
  .cp_assert_unique_id(landmark, "2015 landmark cognition panel")
  landmark_index <- match(panel$ID, landmark$ID)
  panel$landmark_interview_month_index <-
    landmark$interview_month_index[landmark_index]
  panel$time_months <-
    panel$interview_month_index - panel$landmark_interview_month_index
  panel$time_years <- panel$time_months / 12

  panel$time_months_from_first_observed <- NA_real_
  rows_by_id <- split(seq_len(nrow(panel)), panel$ID)
  for (rows in rows_by_id) {
    available <- panel$interview_month_index[rows]
    available <- available[is.finite(available)]
    if (length(available)) {
      panel$time_months_from_first_observed[rows] <-
        panel$interview_month_index[rows] - min(available)
    }
  }
  ordering <- order(panel$ID, panel$wave_order, na.last = TRUE)
  panel <- panel[ordering, , drop = FALSE]
  rownames(panel) <- NULL
  panel
}

# Pure core. `wave_frames` is a named list whose five elements each contain
# `cognition` and `dates` data.frames. It performs no archive or file I/O.
build_cognition_panel_from_frames <- function(
    wave_frames,
    wave_maps = get0("cognition_wave_maps", inherits = TRUE, ifnotfound = NULL),
    date_maps = get0("cognition_date_maps", inherits = TRUE, ifnotfound = NULL),
    scorer = get0("score_charls_cognition", inherits = TRUE, ifnotfound = NULL),
    multiselect_encoding = c("option_code", "response_slots"),
    source_join_qc = NULL) {
  .cp_require_dependencies()
  multiselect_encoding <- match.arg(multiselect_encoding)
  if (is.null(wave_maps) || is.null(date_maps) || !is.function(scorer)) {
    stop("wave_maps, date_maps, and scorer must be available.", call. = FALSE)
  }
  waves <- c("2011", "2013", "2015", "2018", "2020")
  required_names <- paste0("wave", waves)
  missing <- setdiff(required_names, names(wave_frames))
  if (length(missing)) {
    stop(
      "wave_frames is missing: ", paste(missing, collapse = ", "),
      call. = FALSE
    )
  }

  scored <- vector("list", length(waves))
  join_qc <- source_join_qc
  for (i in seq_along(waves)) {
    wave <- waves[i]
    key <- paste0("wave", wave)
    frame <- wave_frames[[key]]
    if (!is.list(frame) ||
        !all(c("cognition", "dates") %in% names(frame))) {
      stop(key, " must contain cognition and dates data.frames.", call. = FALSE)
    }
    result <- .cp_score_wave_from_frames(
      cognition = frame$cognition,
      dates = frame$dates,
      wave = wave,
      wave_map = wave_maps[[key]],
      date_map = date_maps[[key]],
      scorer = scorer,
      multiselect_encoding = multiselect_encoding
    )
    scored[[i]] <- result$data
    join_qc <- rbind(join_qc, result$join_qc)
  }

  panel <- .cp_rbind_fill(scored)
  panel <- .cp_add_time_scales(panel)
  rownames(join_qc) <- NULL
  attr(panel, "cognition_join_qc") <- join_qc
  attr(panel, "cognition_build_rules") <- list(
    primary_score = "protocol_harmonized_cognition",
    conventional_score = "conventional_global_cognition",
    primary_learning_trial = 1L,
    time_origin = "participant-specific 2015 interview year-month",
    date_precision = "month",
    id_rule = "official Wave 1 to panel-compatible ID conversion"
  )
  class(panel) <- unique(c("charls_cognition_panel", class(panel)))
  panel
}

.cp_named_value <- function(x, name, label) {
  if (is.null(x) || is.null(names(x)) || !name %in% names(x)) {
    stop(label, " is missing named entry `", name, "`.", call. = FALSE)
  }
  unname(x[[name]])
}

.cp_member_for_role <- function(archive_members, wave_key, role) {
  members <- archive_members[[wave_key]]
  if (is.null(members) || is.null(names(members)) || !role %in% names(members)) {
    stop(
      "archive_members$", wave_key, " has no `", role, "` member.",
      call. = FALSE
    )
  }
  unname(members[[role]])
}

.cp_read_wave_frames <- function(
    wave,
    archive,
    archive_members,
    wave_map,
    date_map,
    cognition_member_role,
    reader) {
  wave_key <- paste0("wave", wave)
  cognition_member <- .cp_member_for_role(
    archive_members,
    wave_key,
    cognition_member_role
  )
  date_member <- .cp_member_for_role(
    archive_members,
    wave_key,
    date_map$member_role
  )
  cognition_columns <- .cp_scorer_input_columns(wave_map, wave)
  date_columns <- unique(c(wave_map$id, date_map$year, date_map$month))
  list(
    cognition = .cp_read_columns(
      reader,
      archive,
      cognition_member,
      cognition_columns,
      paste(wave, "cognition")
    ),
    dates = .cp_read_columns(
      reader,
      archive,
      date_member,
      date_columns,
      paste(wave, "date module")
    )
  )
}

# Archive-backed builder. All five waves are read column-selectively, scored,
# and merged in memory. No raw response item is returned in the final panel.
build_cognition_panel <- function(
    archive_paths = .cp_global_or("archive_paths", NULL),
    archive_members = .cp_global_or("archive_members", NULL),
    wave_maps = get0("cognition_wave_maps", inherits = TRUE, ifnotfound = NULL),
    date_maps = get0("cognition_date_maps", inherits = TRUE, ifnotfound = NULL),
    archive_reader = NULL,
    scorer = get0("score_charls_cognition", inherits = TRUE, ifnotfound = NULL),
    multiselect_encoding = c("option_code", "response_slots"),
    archive_path_keys = c(
      wave2011 = "wave2011_questionnaire",
      wave2013 = "wave2013",
      wave2015 = "wave2015_questionnaire",
      wave2018 = "wave2018",
      wave2020 = "wave2020"
    ),
    cognition_member_roles = c(
      wave2011 = "health",
      wave2013 = "health",
      wave2015 = "health",
      wave2018 = "cognition",
      wave2020 = "health"
    )) {
  .cp_require_dependencies()
  multiselect_encoding <- match.arg(multiselect_encoding)
  if (is.null(archive_paths) || is.null(archive_members) ||
      is.null(wave_maps) || is.null(date_maps)) {
    stop(
      "Source config.R and wave_maps.R, or pass their objects explicitly.",
      call. = FALSE
    )
  }
  if (!is.function(scorer)) {
    stop("scorer must be a function.", call. = FALSE)
  }
  reader <- .cp_resolve_reader(archive_reader)
  waves <- c("2011", "2013", "2015", "2018", "2020")
  wave_frames <- vector("list", length(waves))
  names(wave_frames) <- paste0("wave", waves)
  for (wave in waves) {
    key <- paste0("wave", wave)
    archive_key <- .cp_named_value(archive_path_keys, key, "archive_path_keys")
    archive <- .cp_named_value(archive_paths, archive_key, "archive_paths")
    cognition_role <- .cp_named_value(
      cognition_member_roles,
      key,
      "cognition_member_roles"
    )
    wave_frames[[key]] <- .cp_read_wave_frames(
      wave = wave,
      archive = archive,
      archive_members = archive_members,
      wave_map = wave_maps[[key]],
      date_map = date_maps[[key]],
      cognition_member_role = cognition_role,
      reader = reader
    )
  }
  build_cognition_panel_from_frames(
    wave_frames = wave_frames,
    wave_maps = wave_maps,
    date_maps = date_maps,
    scorer = scorer,
    multiselect_encoding = multiselect_encoding
  )
}

.cp_count_flag <- function(panel, column) {
  value <- panel[[column]]
  status <- ifelse(
    is.na(value),
    "missing",
    ifelse(as.logical(value), "yes", "no")
  )
  counts <- table(factor(status, levels = c("yes", "no", "missing")))
  data.frame(
    wave = NA_integer_,
    flag = column,
    status = names(counts),
    n = as.integer(counts),
    stringsAsFactors = FALSE
  )
}

# Aggregate-only quality control. No returned table contains ID values.
cognition_panel_qc <- function(panel) {
  if (!is.data.frame(panel)) {
    stop("panel must be a data.frame.", call. = FALSE)
  }
  required <- c(
    "ID", "wave", "date_valid", "time_months",
    .cp_required_score_columns,
    "conventional_global_cognition",
    "protocol_score_available",
    "conventional_score_available",
    "protocol_components_complete",
    "conventional_components_complete",
    "process_issue"
  )
  .cp_require_columns(panel, required, "cognition panel")
  waves <- c(2011L, 2013L, 2015L, 2018L, 2020L)

  wave_flow <- do.call(rbind, lapply(waves, function(wave) {
    rows <- panel$wave == wave
    data.frame(
      wave = wave,
      records_n = sum(rows),
      unique_ids_n = length(unique(panel$ID[rows])),
      valid_date_n = sum(panel$date_valid[rows], na.rm = TRUE),
      protocol_score_n = sum(panel$protocol_score_available[rows], na.rm = TRUE),
      conventional_score_n = sum(
        panel$conventional_score_available[rows], na.rm = TRUE
      ),
      proxy_excluded_n = sum(panel$proxy_excluded[rows] %in% TRUE, na.rm = TRUE),
      process_issue_n = sum(panel$process_issue[rows], na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }))

  score_columns <- c(
    "protocol_harmonized_cognition",
    "conventional_global_cognition",
    "immediate_recall",
    "delayed_recall",
    "episodic_memory",
    "orientation",
    "serial_7",
    "drawing",
    "mental_intactness"
  )
  score_availability <- do.call(rbind, lapply(waves, function(wave) {
    rows <- panel$wave == wave
    do.call(rbind, lapply(score_columns, function(score) {
      value <- .cp_as_numeric(panel[[score]][rows])
      data.frame(
        wave = wave,
        score = score,
        observed_n = sum(is.finite(value)),
        missing_n = sum(!is.finite(value)),
        stringsAsFactors = FALSE
      )
    }))
  }))
  rownames(score_availability) <- NULL

  valid_ranges <- list(
    protocol_harmonized_cognition = c(0, 21),
    conventional_global_cognition = c(0, 21),
    immediate_recall = c(0, 10),
    delayed_recall = c(0, 10),
    episodic_memory = c(0, 10),
    orientation = c(0, 5),
    serial_7 = c(0, 5),
    drawing = c(0, 1),
    mental_intactness = c(0, 11)
  )
  range_checks <- do.call(rbind, lapply(names(valid_ranges), function(score) {
    value <- .cp_as_numeric(panel[[score]])
    limits <- valid_ranges[[score]]
    data.frame(
      score = score,
      expected_min = limits[1L],
      expected_max = limits[2L],
      out_of_range_n = sum(
        is.finite(value) & (value < limits[1L] | value > limits[2L])
      ),
      stringsAsFactors = FALSE
    )
  }))

  flag_columns <- c(
    "date_row_linked",
    "date_valid",
    "cognition_source_any_response",
    "cognition_source_all_missing",
    "protocol_components_complete",
    "conventional_components_complete",
    "any_core_component_missing",
    "proxy_excluded",
    "proxy_status_known",
    "protocol_score_out_of_range",
    "conventional_score_out_of_range",
    "process_issue"
  )
  process_flags <- do.call(rbind, lapply(waves, function(wave) {
    rows <- panel$wave == wave
    do.call(rbind, lapply(flag_columns, function(column) {
      counted <- .cp_count_flag(panel[rows, , drop = FALSE], column)
      counted$wave <- wave
      counted
    }))
  }))
  rownames(process_flags) <- NULL

  time_qc <- do.call(rbind, lapply(waves, function(wave) {
    rows <- panel$wave == wave
    time <- .cp_as_numeric(panel$time_months[rows])
    data.frame(
      wave = wave,
      time_months_observed_n = sum(is.finite(time)),
      time_months_missing_n = sum(!is.finite(time)),
      stringsAsFactors = FALSE
    )
  }))

  duplicate_id_wave_n <- sum(duplicated(panel[c("ID", "wave")]))
  list(
    integrity = data.frame(
      metric = c("rows", "duplicate_id_wave_rows"),
      n = c(nrow(panel), duplicate_id_wave_n),
      stringsAsFactors = FALSE
    ),
    source_joins = attr(panel, "cognition_join_qc", exact = TRUE),
    wave_flow = wave_flow,
    score_availability = score_availability,
    range_checks = range_checks,
    process_flags = process_flags,
    time_qc = time_qc,
    build_rules = attr(panel, "cognition_build_rules", exact = TRUE)
  )
}

.cp_set_synthetic_recall <- function(data, columns, score) {
  word_columns <- columns[seq_len(10L)]
  for (j in seq_along(word_columns)) {
    data[[word_columns[j]]] <- if (score >= j) j else 0
  }
  if (length(columns) >= 11L) data[[columns[11L]]] <- 0
  if (length(columns) >= 12L) data[[columns[12L]]] <- 0
  if (length(columns) >= 13L) data[[columns[13L]]] <- 0
  data
}

.cp_synthetic_cognition <- function(wave, wave_map, id) {
  columns <- .cp_scorer_input_columns(wave_map, wave)
  data <- as.data.frame(
    stats::setNames(rep(list(0), length(columns)), columns),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  data[[wave_map$id]] <- id
  data <- .cp_set_synthetic_recall(data, wave_map$immediate_trials[[1L]], 5)
  data <- .cp_set_synthetic_recall(data, wave_map$delayed, 4)

  if (wave %in% c("2011", "2013", "2015")) {
    data$dc001s1 <- 1
    data$dc001s2 <- 2
    data$dc001s3 <- 3
    data$dc002 <- 1
    data$dc003 <- 1
  } else {
    for (column in wave_map$orientation) data[[column]] <- 1
  }
  expected <- c(93, 86, 79, 72, 65)
  for (i in seq_along(wave_map$serial_answers)) {
    data[[wave_map$serial_answers[i]]] <- expected[i]
  }
  for (column in wave_map$serial_status) data[[column]] <- 1
  data[[wave_map$drawing]] <- 1

  if (wave == "2011") data[[wave_map$proxy]] <- 0
  if (wave == "2015") data[[wave_map$proxy]] <- 0
  if (wave == "2018") data$dc028_w4_1 <- 0
  if (wave == "2020") {
    data[[wave_map$proxy]] <- 2
    data$dc010_1 <- 1
    for (column in paste0("dc011_s", 1:5)) data[[column]] <- 0
  }
  data
}

# Synthetic, dependency-only self-check. It performs no archive access, writes,
# or participant-level printing.
run_build_cognition_panel_self_tests <- function() {
  .cp_require_dependencies()
  wave_maps <- get0("cognition_wave_maps", inherits = TRUE, ifnotfound = NULL)
  date_maps <- get0("cognition_date_maps", inherits = TRUE, ifnotfound = NULL)
  if (is.null(wave_maps) || is.null(date_maps)) {
    stop("Source wave_maps.R before running the self-check.", call. = FALSE)
  }
  waves <- c("2011", "2013", "2015", "2018", "2020")
  id11 <- "12345678901"
  id12 <- charls_2011_id_to_panel(id11)
  frames <- vector("list", length(waves))
  names(frames) <- paste0("wave", waves)
  for (wave in waves) {
    key <- paste0("wave", wave)
    raw_id <- if (wave == "2011") id11 else id12
    cognition <- .cp_synthetic_cognition(wave, wave_maps[[key]], raw_id)
    dates <- data.frame(
      ID = raw_id,
      iyear = as.integer(wave),
      imonth = 7L,
      stringsAsFactors = FALSE
    )
    names(dates)[1L] <- wave_maps[[key]]$id
    frames[[key]] <- list(cognition = cognition, dates = dates)
  }

  panel <- build_cognition_panel_from_frames(
    wave_frames = frames,
    wave_maps = wave_maps,
    date_maps = date_maps,
    scorer = score_charls_cognition
  )
  qc <- cognition_panel_qc(panel)
  expected_time <- c(`2011` = -48, `2013` = -24, `2015` = 0, `2018` = 36, `2020` = 60)
  observed_time <- stats::setNames(panel$time_months, as.character(panel$wave))

  stopifnot(
    nrow(panel) == 5L,
    length(unique(panel$ID)) == 1L,
    identical(unique(panel$ID), id12),
    all(is.finite(panel$protocol_harmonized_cognition)),
    all(is.finite(panel$conventional_global_cognition)),
    isTRUE(all.equal(observed_time[names(expected_time)], expected_time)),
    all(panel$date_valid),
    all(panel$protocol_score_available),
    all(panel$conventional_score_available),
    all(!panel$protocol_score_out_of_range),
    all(!panel$conventional_score_out_of_range),
    is.list(qc),
    all(vapply(
      qc[vapply(qc, is.data.frame, logical(1))],
      function(x) !"ID" %in% names(x),
      logical(1)
    ))
  )
  invisible(TRUE)
}
