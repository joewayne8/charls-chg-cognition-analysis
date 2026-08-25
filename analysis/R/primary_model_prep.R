# Pure preparation helpers for the locked B-continuous primary analysis.
#
# These functions perform no file I/O and fit no model. Participant keys remain
# in memory only. Persistent QC returned by this module is aggregate and
# identifier-free.

.pm_require_columns <- function(data, columns, label) {
  if (!is.data.frame(data)) {
    stop("`", label, "` must be a data.frame.", call. = FALSE)
  }
  missing <- setdiff(columns, names(data))
  if (length(missing)) {
    stop("`", label, "` is missing: ", paste(missing, collapse = ", "),
         ".", call. = FALSE)
  }
  invisible(TRUE)
}

.pm_numeric <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  output <- suppressWarnings(as.numeric(x))
  output[!is.finite(output)] <- NA_real_
  output
}

.pm_logical <- function(x, label) {
  if (is.logical(x)) return(x)
  if (is.numeric(x) || is.integer(x)) {
    invalid <- !is.na(x) & !x %in% c(0, 1)
    if (any(invalid)) {
      stop("`", label, "` must contain only 0, 1, or NA.", call. = FALSE)
    }
    return(as.logical(x))
  }
  stop("`", label, "` must be logical or 0/1.", call. = FALSE)
}

.pm_assert_unique <- function(data, columns, label) {
  .pm_require_columns(data, columns, label)
  invalid_component <- any(vapply(data[columns], function(value) {
    text <- as.character(value)
    anyNA(value) || any(!nzchar(text))
  }, logical(1L)))
  key <- do.call(paste, c(lapply(data[columns], as.character), sep = "\r"))
  if (invalid_component || anyDuplicated(key)) {
    stop("`", label, "` has invalid or duplicated keys.", call. = FALSE)
  }
  invisible(TRUE)
}

.pm_constant_within_id <- function(data, columns, id = "ID") {
  groups <- split(seq_len(nrow(data)), as.character(data[[id]]))
  all(vapply(groups, function(rows) {
    all(vapply(columns, function(column) {
      value <- data[[column]][rows]
      if (is.factor(value)) value <- as.character(value)
      key <- ifelse(is.na(value), "<PM_NA>", paste0("<PM_VALUE>", value))
      length(unique(key)) == 1L
    }, logical(1L)))
  }, logical(1L)))
}

#' Freeze B-landmark exposure standardization before future-score selection.
derive_b_landmark_exposure_standardization <- function(
    membership,
    exposure_panel,
    marker = "CHG-WC",
    exposure_column = "chg_wc_twa",
    membership_flag = "b_landmark_eligible") {
  .pm_require_columns(
    membership, c("ID", "marker", membership_flag), "membership"
  )
  .pm_require_columns(exposure_panel, c("ID", exposure_column),
                      "exposure_panel")
  .pm_assert_unique(exposure_panel, "ID", "exposure_panel")
  member <- membership[membership$marker == marker, , drop = FALSE]
  .pm_assert_unique(member, c("marker", "ID"), "marker membership")
  eligible <- .pm_logical(member[[membership_flag]], membership_flag)
  eligible[is.na(eligible)] <- FALSE
  ids <- as.character(member$ID[eligible])
  index <- match(ids, as.character(exposure_panel$ID))
  value <- .pm_numeric(exposure_panel[[exposure_column]][index])
  if (!length(ids) || anyNA(index) || any(!is.finite(value))) {
    stop("The frozen landmark spine lacks complete exposure values.",
         call. = FALSE)
  }
  center <- mean(value)
  scale <- stats::sd(value)
  if (!is.finite(scale) || scale <= 0) {
    stop("The frozen landmark exposure SD is invalid.", call. = FALSE)
  }
  output <- list(
    exposure = "marker_value_for_primary_model",
    source_column = exposure_column,
    marker = marker,
    center = center,
    scale = scale,
    reference_n = length(value),
    source = paste0(membership_flag, " before B-continuous selection")
  )
  class(output) <- c("charls_exposure_standardization", "list")
  output
}

.pm_tracking_value <- function(tracking_panel, ids, wave, column) {
  source <- tracking_panel[tracking_panel$wave == wave, , drop = FALSE]
  .pm_assert_unique(source, c("wave", "ID"), "tracking wave")
  source[[column]][match(ids, as.character(source$ID))]
}

#' Construct the participant-wide frame used only for covariate imputation.
prepare_b_continuous_imputation_frame <- function(
    b_continuous_long,
    cognition_panel,
    tracking_panel,
    standardization,
    marker = "CHG-WC",
    covariates = .ih_locked_covariates,
    cluster = "communityID") {
  required <- c(
    "ID", "marker", "cohort", "wave", "analysis_time_years",
    "protocol_harmonized_cognition", "marker_value_for_primary_model",
    cluster, covariates
  )
  .pm_require_columns(b_continuous_long, required, "b_continuous_long")
  .pm_require_columns(tracking_panel, c("ID", "wave", "died"),
                      "tracking_panel")
  .pm_require_columns(
    cognition_panel,
    c(
      "ID", "wave", "interview_month_index", "date_valid",
      "cognition_source_any_response", "protocol_score_available",
      "proxy_excluded", "proxy_status_known", "any_core_component_missing",
      "process_issue"
    ),
    "cognition_panel"
  )
  data <- b_continuous_long[
    b_continuous_long$marker == marker, , drop = FALSE
  ]
  if (!nrow(data) || any(data$cohort != "Cohort B-continuous")) {
    stop("The requested B-continuous marker input is empty or mislabeled.",
         call. = FALSE)
  }
  .pm_assert_unique(data, c("ID", "wave"), "B-continuous long input")
  ids <- unique(as.character(data$ID))
  if (anyNA(ids) || any(!nzchar(ids))) {
    stop("B-continuous IDs must be complete.", call. = FALSE)
  }
  constant_columns <- c(
    "marker_value_for_primary_model", cluster, covariates
  )
  if (!.pm_constant_within_id(data, constant_columns)) {
    stop("Baseline fields are not constant within participant.",
         call. = FALSE)
  }
  first <- match(ids, as.character(data$ID))
  cluster_value <- as.character(data[[cluster]][first])
  if (anyNA(cluster_value) || any(!nzchar(cluster_value))) {
    stop("The CR2 clustering key must be complete.", call. = FALSE)
  }
  raw_exposure <- .pm_numeric(
    data$marker_value_for_primary_model[first]
  )
  if (any(!is.finite(raw_exposure))) {
    stop("The B-continuous primary exposure must be complete.",
         call. = FALSE)
  }
  if (!is.list(standardization) ||
      any(!is.finite(c(standardization$center, standardization$scale))) ||
      standardization$scale <= 0) {
    stop("The frozen exposure standardization is invalid.", call. = FALSE)
  }
  participant <- data.frame(
    ID = ids,
    communityID = cluster_value,
    exposure_z = (raw_exposure - standardization$center) /
      standardization$scale,
    stringsAsFactors = FALSE
  )
  if (cluster != "communityID") {
    names(participant)[names(participant) == "communityID"] <- cluster
  }
  for (column in covariates) participant[[column]] <- data[[column]][first]

  waves <- c(2015L, 2018L, 2020L)
  for (wave in waves) {
    source <- data[data$wave == wave, , drop = FALSE]
    index <- match(ids, as.character(source$ID))
    score <- .pm_numeric(source$protocol_harmonized_cognition[index])
    time <- .pm_numeric(source$analysis_time_years[index])
    participant[[paste0("cognition_", wave)]] <- score
    participant[[paste0("cognition_observed_", wave)]] <-
      is.finite(score) & is.finite(time)
    participant[[paste0("cognition_time_", wave)]] <- time
    full_cognition <- cognition_panel[cognition_panel$wave == wave, , drop = FALSE]
    .pm_assert_unique(
      full_cognition, c("wave", "ID"), "full cognition wave"
    )
    cognition_index <- match(ids, as.character(full_cognition$ID))
    participant[[paste0("cognition_visit_record_", wave)]] <-
      !is.na(cognition_index)
    participant[[paste0("cognition_date_", wave)]] <- .pm_numeric(
      full_cognition$interview_month_index[cognition_index]
    )
    for (column in c(
      "date_valid", "cognition_source_any_response",
      "protocol_score_available", "proxy_excluded", "proxy_status_known",
      "any_core_component_missing", "process_issue"
    )) {
      participant[[paste0(column, "_", wave)]] <- .pm_logical(
        full_cognition[[column]][cognition_index], paste0(column, "_", wave)
      )
    }
    died <- .pm_tracking_value(tracking_panel, ids, wave, "died")
    participant[[paste0("died_", wave)]] <-
      .pm_logical(died, paste0("died_", wave))
    participant[[paste0("tracking_status_known_", wave)]] <- !is.na(died)
    tracking_year <- .pm_tracking_value(
      tracking_panel, ids, wave, "interview_year"
    )
    tracking_month <- .pm_tracking_value(
      tracking_panel, ids, wave, "interview_month"
    )
    tracking_year <- .pm_numeric(tracking_year)
    tracking_month <- .pm_numeric(tracking_month)
    tracking_date <- rep(NA_real_, length(ids))
    tracking_date_valid <- is.finite(tracking_year) &
      is.finite(tracking_month) & tracking_month %in% 1:12
    tracking_date[tracking_date_valid] <-
      tracking_year[tracking_date_valid] * 12 +
      tracking_month[tracking_date_valid] - 1
    participant[[paste0("tracking_date_", wave)]] <- tracking_date
  }
  if (any(!participant$cognition_observed_2015) ||
      any(!(participant$cognition_observed_2018 |
            participant$cognition_observed_2020))) {
    stop("The participant-wide frame conflicts with B-continuous eligibility.",
         call. = FALSE)
  }
  state_for_wave <- function(wave) {
    observed <- participant[[paste0("cognition_observed_", wave)]]
    died <- participant[[paste0("died_", wave)]]
    proxy <- participant[[paste0("proxy_excluded_", wave)]]
    process <- participant[[paste0("process_issue_", wave)]]
    tracking_known <- participant[[paste0("tracking_status_known_", wave)]]
    state <- rep("unknown_or_lost", nrow(participant))
    state[!is.na(tracking_known) & tracking_known &
            (is.na(died) | !died)] <- "alive_cognition_unobserved"
    state[!is.na(process) & process] <- "proxy_or_nonassessment"
    state[!is.na(proxy) & proxy] <- "proxy_or_nonassessment"
    state[!is.na(died) & died] <- "death"
    state[observed] <- "observed_direct_cognition"
    state
  }
  response_history <- paste(
    state_for_wave(2018L), state_for_wave(2020L), sep = "__to__"
  )
  participant$followup_response_history <- factor(
    response_history, levels = sort(unique(response_history))
  )
  for (wave in waves[-1L]) {
    cognition_date <- participant[[paste0("cognition_date_", wave)]]
    tracking_date <- participant[[paste0("tracking_date_", wave)]]
    visit_month <- cognition_date
    use_tracking <- !is.finite(visit_month) & is.finite(tracking_date)
    visit_month[use_tracking] <- tracking_date[use_tracking]
    participant[[paste0("best_visit_month_", wave)]] <- visit_month
  }
  impute_columns <- covariates
  predictor_columns <- c(
    "exposure_z",
    paste0("cognition_", waves),
    "followup_response_history",
    paste0("best_visit_month_", waves[-1L])
  )
  qc <- data.frame(
    marker = marker,
    participants_n = nrow(participant),
    clusters_n = length(unique(participant[[cluster]])),
    baseline_cognition_observed_n = sum(
      participant$cognition_observed_2015
    ),
    followup_2018_observed_n = sum(
      participant$cognition_observed_2018
    ),
    followup_2020_observed_n = sum(
      participant$cognition_observed_2020
    ),
    covariate_missing_cells_n = sum(vapply(
      participant[covariates], function(x) sum(is.na(x)), integer(1L)
    )),
    stringsAsFactors = FALSE
  )
  list(
    participant_data = participant,
    impute_columns = impute_columns,
    predictor_columns = predictor_columns,
    id_columns = c("ID", cluster),
    auxiliary_dictionary = data.frame(
      variable = c(
        "followup_response_history", "best_visit_month_2018",
        "best_visit_month_2020"
      ),
      role = c(
        paste(
          "combined visit observation, follow-up/death, proxy, and",
          "nonassessment history"
        ),
        "2018 cognition date with tracking-date fallback",
        "2020 cognition date with tracking-date fallback"
      ),
      stringsAsFactors = FALSE
    ),
    aggregate_qc = qc
  )
}

#' Attach one safely completed covariate set back to all observed long rows.
attach_completed_covariates_to_long <- function(
    b_continuous_long,
    completed_participants,
    covariates = .ih_locked_covariates,
    id = "ID",
    cluster = "communityID") {
  .pm_require_columns(
    b_continuous_long, c(id, cluster, covariates), "b_continuous_long"
  )
  .pm_require_columns(
    completed_participants, c(id, cluster, covariates),
    "completed_participants"
  )
  .pm_assert_unique(completed_participants, id, "completed_participants")
  long_ids <- unique(as.character(b_continuous_long[[id]]))
  completed_ids <- as.character(completed_participants[[id]])
  if (!setequal(long_ids, completed_ids)) {
    stop("Completed covariates do not cover exactly the long participants.",
         call. = FALSE)
  }
  index <- match(as.character(b_continuous_long[[id]]), completed_ids)
  completed_cluster <- as.character(completed_participants[[cluster]][index])
  if (anyNA(completed_cluster) ||
      any(completed_cluster != as.character(b_continuous_long[[cluster]]))) {
    stop("The clustering key changed during covariate completion.",
         call. = FALSE)
  }
  protected <- c(
    "protocol_harmonized_cognition", "analysis_time_years",
    "marker_value_for_primary_model", "wave", id, cluster
  )
  before <- b_continuous_long[intersect(protected, names(b_continuous_long))]
  output <- b_continuous_long
  for (column in covariates) output[[column]] <-
    completed_participants[[column]][index]
  if (any(vapply(output[covariates], anyNA, logical(1L)))) {
    stop("A completed long dataset retains missing adjustment covariates.",
         call. = FALSE)
  }
  after <- output[names(before)]
  if (!identical(before, after)) {
    stop("A protected long-analysis field changed during attachment.",
         call. = FALSE)
  }
  output
}

run_primary_model_prep_self_tests <- function() {
  ids <- sprintf("%012d", 1:4)
  long <- expand.grid(
    ID = ids, wave = c(2015L, 2018L, 2020L),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  long <- long[!(long$ID == ids[4L] & long$wave == 2018L), ]
  long$marker <- "CHG-WC"
  long$cohort <- "Cohort B-continuous"
  long$analysis_time_years <- c(`2015` = 0, `2018` = 3, `2020` = 5)[
    as.character(long$wave)
  ]
  long$protocol_harmonized_cognition <- 14 -
    0.2 * long$analysis_time_years
  long$marker_value_for_primary_model <- c(400, 450, 500, 550)[
    match(long$ID, ids)
  ]
  long$communityID <- c("A", "A", "B", "B")[match(long$ID, ids)]
  for (column in .ih_locked_covariates) long[[column]] <- 1
  long$age_2011 <- c(55, 60, 65, 70)[match(long$ID, ids)]
  long$sex <- factor(c("male", "female", "male", "female")[
                       match(long$ID, ids)
                     ],
                     levels = c("male", "female"))
  long$education_group <- rep("primary", nrow(long))
  long$urban_residence <- factor(
    rep("rural", nrow(long)), levels = c("rural", "urban")
  )
  long$smoking <- factor(
    rep("never", nrow(long)), levels = c("never", "former", "current")
  )
  long$alcohol <- factor(
    rep("never", nrow(long)),
    levels = c("never", "former", "less_than_monthly", "more_than_monthly")
  )
  membership <- data.frame(
    ID = ids, marker = "CHG-WC", b_landmark_eligible = TRUE,
    stringsAsFactors = FALSE
  )
  exposure <- data.frame(
    ID = ids, chg_wc_twa = c(400, 450, 500, 550),
    stringsAsFactors = FALSE
  )
  tracking <- expand.grid(
    ID = ids, wave = c(2015L, 2018L, 2020L),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  tracking$died <- FALSE
  standardization <- derive_b_landmark_exposure_standardization(
    membership, exposure
  )
  prepared <- prepare_b_continuous_imputation_frame(
    long, data.frame(
      ID = tracking$ID,
      wave = tracking$wave,
      interview_month_index = ifelse(
        tracking$wave == 2015L, 2015 * 12,
        ifelse(tracking$wave == 2018L, 2018 * 12, 2020 * 12)
      ),
      date_valid = TRUE,
      cognition_source_any_response = TRUE,
      protocol_score_available = TRUE,
      proxy_excluded = FALSE,
      proxy_status_known = TRUE,
      any_core_component_missing = FALSE,
      process_issue = FALSE,
      stringsAsFactors = FALSE
    ), tracking, standardization
  )
  completed <- prepared$participant_data
  completed$age_2011[1L] <- 59
  attached <- attach_completed_covariates_to_long(long, completed)
  stopifnot(
    nrow(prepared$participant_data) == 4L,
    prepared$aggregate_qc$participants_n == 4L,
    prepared$aggregate_qc$followup_2018_observed_n == 3L,
    all(attached$age_2011[attached$ID == ids[1L]] == 59),
    identical(
      attached$protocol_harmonized_cognition,
      long$protocol_harmonized_cognition
    )
  )
  invisible(TRUE)
}
