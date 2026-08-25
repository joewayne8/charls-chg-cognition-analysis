# Inverse-probability-of-cognitive-observation sensitivity for Cohort B.
#
# The source population is the marker-specific B4 landmark spine, not the
# future-score-selected B-continuous input. Death is kept outside the cognitive
# observation model. Missing visits may be followed by a later observed visit;
# each follow-up contribution therefore uses its visit-specific conditional
# observation probability and does not impose monotone dropout. This module
# performs no file I/O. Participant
# keys occur only in returned in-memory analysis data; every diagnostic table
# is aggregate and identifier-free.

.iw_locked_covariates <- c(
  "age_2011", "sex", "education_group", "urban_residence",
  "partnered", "smoking", "alcohol", "cesd10",
  "adl_any_limitation", "hypertension", "diabetes", "heart_problems",
  "stroke"
)

.iw_marker_twa <- c(`CHG-WC` = "chg_wc_twa", `CHG-CVAI` = "chg_cvai_twa")

.iw_locked_prior_auxiliaries <- c(
  "prior_visit_state", "prior_cognition_filled",
  "prior_cognition_missing", "prior_visit_month_years",
  "prior_source_any_response", "prior_proxy_excluded",
  "prior_process_issue"
)

.iw_locked_history_hierarchy <- data.frame(
  predictor = .iw_locked_prior_auxiliaries,
  semantic_priority = c(2L, 3L, 1L, 4L, 5L, 6L, 7L),
  denominator_action = c(
    rep("retain", 6L), "exclude_exact_structural_redundancy"
  ),
  rationale = c(
    "retains unknown/lost state beyond direct cognition missingness",
    "retains the latest available prior cognition value",
    "primary indicator of whether direct prior cognition was observed",
    "retains actual prior visit timing",
    "retains source-response and source-linkage information",
    "retains the proxy-specific process flag when informative",
    paste(
      "derived composite; its yes and unknown indicators are exact linear",
      "combinations of prior cognition missingness and source unknown status"
    )
  ),
  stringsAsFactors = FALSE
)

.iw_locked_denominator_history_by_wave <- list(
  `2018` = character(),
  `2020` = .iw_locked_history_hierarchy$predictor[
    .iw_locked_history_hierarchy$denominator_action == "retain"
  ]
)

.iw_locked_numerator_predictors <- character()

.iw_separation_probability_tolerance <- 1e-8

.iw_require_columns <- function(data, columns, label) {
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

.iw_numeric <- function(x, label = "numeric variable") {
  if (is.factor(x)) x <- as.character(x)
  output <- suppressWarnings(as.numeric(x))
  output[!is.finite(output)] <- NA_real_
  output
}

.iw_logical <- function(x, label) {
  if (is.logical(x)) return(x)
  if (is.numeric(x) || is.integer(x)) {
    invalid <- !is.na(x) & !x %in% c(0, 1)
    if (any(invalid)) {
      stop("`", label, "` must contain only 0, 1, or NA.", call. = FALSE)
    }
    return(as.logical(x))
  }
  stop("`", label, "` must be logical or coded 0/1.", call. = FALSE)
}

.iw_safe_history_state <- function(x, label) {
  value <- .iw_logical(x, label)
  factor(
    ifelse(is.na(value), "unknown", ifelse(value, "yes", "no")),
    levels = c("no", "yes", "unknown")
  )
}

.iw_safe_prior_visit_state_component <- function(x) {
  value <- as.character(x)
  allowed <- c(
    "landmark_observed", "observed_direct_cognition",
    "known_alive_cognition_unobserved", "unknown_or_lost", "known_death"
  )
  if (any(!is.na(value) & !value %in% allowed)) {
    stop("`prior_visit_state` contains an unsupported state.", call. = FALSE)
  }
  factor(
    ifelse(
      is.na(value), "unknown_state",
      ifelse(value == "unknown_or_lost", "unknown_or_lost",
             "not_unknown_or_lost")
    ),
    levels = c("not_unknown_or_lost", "unknown_or_lost", "unknown_state")
  )
}

.iw_verify_process_history_redundancy <- function(data, marker) {
  .iw_require_columns(
    data,
    c(
      "wave", "cognitive_observation_risk", "prior_cognition_missing",
      "prior_source_any_response", "prior_process_issue"
    ),
    "safe-coded IPCW history"
  )
  rows <- data$wave == 2020L &
    data$cognitive_observation_risk %in% TRUE
  cognition_missing <- as.character(data$prior_cognition_missing[rows])
  source_response <- as.character(data$prior_source_any_response[rows])
  process_issue <- as.character(data$prior_process_issue[rows])
  if (!length(process_issue) || any(cognition_missing == "unknown") ||
      any(
        source_response == "unknown" & cognition_missing != "yes"
      )) {
    stop(
      "The locked 2020 process-history redundancy contract is not assessable.",
      call. = FALSE
    )
  }
  expected_process_issue <- ifelse(
    source_response == "unknown", "unknown",
    ifelse(cognition_missing == "yes", "yes", "no")
  )
  mismatch_n <- sum(process_issue != expected_process_issue)
  if (mismatch_n != 0L) {
    stop(
      "The locked 2020 process-history redundancy contract changed; ",
      "`prior_process_issue` cannot be structurally excluded.",
      call. = FALSE
    )
  }
  data.frame(
    marker = marker,
    wave = 2020L,
    risk_set_n = length(process_issue),
    candidate_predictor = "prior_process_issue",
    denominator_action = "exclude_exact_structural_redundancy",
    retained_equivalent_information = paste(
      "prior_cognition_missing + prior_source_any_response unknown status"
    ),
    exact_alias_1 = paste(
      "prior_process_issueunknown =",
      "prior_source_any_responseunknown"
    ),
    exact_alias_2 = paste(
      "prior_process_issueyes = prior_cognition_missingyes -",
      "prior_source_any_responseunknown"
    ),
    mismatch_n = mismatch_n,
    redundancy_verified = TRUE,
    selection_rule =
      "fixed semantic hierarchy; no data-driven coefficient selection",
    stringsAsFactors = FALSE
  )
}

.iw_assert_unique <- function(data, columns, label) {
  .iw_require_columns(data, columns, label)
  parts <- lapply(data[columns], function(x) as.character(x))
  invalid <- any(vapply(parts, function(x) anyNA(x) || any(!nzchar(x)),
                        logical(1L)))
  key <- do.call(paste, c(parts, sep = "\r"))
  if (invalid || anyDuplicated(key)) {
    stop("`", label, "` has incomplete or duplicated keys.", call. = FALSE)
  }
  invisible(TRUE)
}

.iw_lookup <- function(panel, ids, wave, column, label) {
  source <- panel[.iw_numeric(panel$wave) == wave, , drop = FALSE]
  .iw_assert_unique(source, c("ID", "wave"), paste0(label, " wave ", wave))
  source[[column]][match(ids, as.character(source$ID))]
}

.iw_valid_cognition <- function(panel, ids, wave) {
  source <- panel[.iw_numeric(panel$wave) == wave, , drop = FALSE]
  .iw_assert_unique(source, c("ID", "wave"), paste0("cognition wave ", wave))
  index <- match(ids, as.character(source$ID))
  score <- .iw_numeric(source$protocol_harmonized_cognition[index])
  month <- .iw_numeric(source$interview_month_index[index])
  available <- .iw_logical(
    source$protocol_score_available[index],
    paste0("protocol_score_available_", wave)
  )
  date_valid <- .iw_logical(
    source$date_valid[index], paste0("date_valid_", wave)
  )
  proxy <- if ("proxy_excluded" %in% names(source)) {
    .iw_logical(source$proxy_excluded[index], paste0("proxy_", wave))
  } else {
    rep(NA, length(ids))
  }
  valid <- !is.na(available) & available & !is.na(date_valid) & date_valid &
    is.finite(score) & score >= 0 & score <= 21 & is.finite(month)
  if (any(valid & !is.na(proxy) & proxy)) {
    stop("A valid direct cognition row is marked proxy-excluded.",
         call. = FALSE)
  }
  list(score = score, month = month, valid = valid, source_index = index)
}

.iw_observed_value <- function(x) {
  output <- !is.na(x)
  if (is.character(x) || is.factor(x)) {
    output <- output & nzchar(trimws(as.character(x)))
  }
  output
}

.iw_missingness_table <- function(data, columns, marker) {
  data.frame(
    marker = marker,
    variable = columns,
    missing_n = vapply(data[columns], function(x) {
      sum(!.iw_observed_value(x))
    }, integer(1L)),
    participants_n = nrow(data),
    stringsAsFactors = FALSE
  )
}

#' Build the marker-specific B4 participant-wave spine for IPCW.
#'
#' `completed_covariates` must contain one row per source participant. It may be
#' the observed baseline panel for an aggregate audit, but all 13 covariates
#' must be complete before fitting weights. In the formal MI analysis it should
#' be a safely completed B4-wide covariate dataset from one imputation, not the
#' future-score-selected B-continuous imputation frame.
prepare_b_continuous_ipcw_spine <- function(
    membership,
    exposure_panel,
    cognition_panel,
    tracking_panel,
    completed_covariates,
    standardization,
    marker = "CHG-WC",
    covariates = .iw_locked_covariates,
    source_flag = "b_continuous_ipcw_source_eligible",
    cluster = "communityID") {
  if (!marker %in% names(.iw_marker_twa)) {
    stop("Unsupported marker: ", marker, ".", call. = FALSE)
  }
  if (!identical(source_flag, "b_continuous_ipcw_source_eligible")) {
    stop("The IPCW source must be the locked pre-B-C1 B4 flag.",
         call. = FALSE)
  }
  if (!identical(covariates, .iw_locked_covariates)) {
    stop("The locked 13-covariate IPCW source contract was changed.",
         call. = FALSE)
  }
  if (!is.character(covariates) || anyNA(covariates) ||
      any(!nzchar(covariates)) || anyDuplicated(covariates)) {
    stop("`covariates` must contain unique nonblank names.", call. = FALSE)
  }
  .iw_require_columns(
    membership, c("ID", "marker", source_flag), "membership"
  )
  .iw_require_columns(
    exposure_panel, c("ID", unname(.iw_marker_twa[marker])), "exposure_panel"
  )
  .iw_require_columns(
    cognition_panel,
    c(
      "ID", "wave", "protocol_harmonized_cognition",
      "protocol_score_available", "date_valid", "interview_month_index"
    ),
    "cognition_panel"
  )
  .iw_require_columns(
    tracking_panel,
    c("ID", "wave", "died", "interview_year", "interview_month"),
    "tracking_panel"
  )
  .iw_require_columns(
    completed_covariates, unique(c("ID", cluster, covariates)),
    "completed_covariates"
  )
  .iw_assert_unique(exposure_panel, "ID", "exposure_panel")
  .iw_assert_unique(completed_covariates, "ID", "completed_covariates")
  member <- membership[membership$marker == marker, , drop = FALSE]
  .iw_assert_unique(member, c("marker", "ID"), "marker membership")
  eligible <- .iw_logical(member[[source_flag]], source_flag)
  eligible[is.na(eligible)] <- FALSE
  ids <- as.character(member$ID[eligible])
  if (!length(ids)) stop("The marker-specific B4 source is empty.", call. = FALSE)

  exposure_index <- match(ids, as.character(exposure_panel$ID))
  covariate_index <- match(ids, as.character(completed_covariates$ID))
  if (anyNA(exposure_index) || anyNA(covariate_index)) {
    stop("The B4 source is not fully represented in source panels.",
         call. = FALSE)
  }
  raw_exposure <- .iw_numeric(
    exposure_panel[[unname(.iw_marker_twa[marker])]][exposure_index]
  )
  if (any(!is.finite(raw_exposure))) {
    stop("B4 source participants lack finite marker TWA values.",
         call. = FALSE)
  }
  expected_source_column <- unname(.iw_marker_twa[marker])
  required_standardization_fields <- c(
    "marker", "source_column", "center", "scale", "reference_n", "source"
  )
  if (!inherits(standardization, "charls_exposure_standardization") ||
      !all(required_standardization_fields %in% names(standardization)) ||
      any(!is.finite(c(standardization$center, standardization$scale))) ||
      standardization$scale <= 0 ||
      length(standardization$reference_n) != 1L ||
      !is.finite(standardization$reference_n) ||
      standardization$reference_n != length(ids) ||
      !identical(as.character(standardization$marker), marker) ||
      !identical(
        as.character(standardization$source_column), expected_source_column
      ) ||
      length(standardization$source) != 1L ||
      is.na(standardization$source) ||
      !nzchar(trimws(as.character(standardization$source)))) {
    stop("The frozen B4 exposure standardization is invalid.",
         call. = FALSE)
  }
  source_center <- mean(raw_exposure)
  source_scale <- stats::sd(raw_exposure)
  numeric_match <- function(x, y) {
    isTRUE(all.equal(
      as.numeric(x), as.numeric(y), tolerance = 1e-10,
      check.attributes = FALSE
    ))
  }
  if (!numeric_match(standardization$center, source_center) ||
      !numeric_match(standardization$scale, source_scale)) {
    stop(
      "Exposure standardization does not match the current marker-specific B4 source.",
      call. = FALSE
    )
  }

  participant <- data.frame(
    ID = ids,
    marker = marker,
    communityID = as.character(completed_covariates[[cluster]][covariate_index]),
    exposure_z = (raw_exposure - standardization$center) /
      standardization$scale,
    stringsAsFactors = FALSE
  )
  if (cluster != "communityID") {
    names(participant)[names(participant) == "communityID"] <- cluster
  }
  if (anyNA(participant[[cluster]]) || any(!nzchar(participant[[cluster]]))) {
    stop("The B4 clustering field is incomplete.", call. = FALSE)
  }
  for (column in covariates) {
    participant[[column]] <- completed_covariates[[column]][covariate_index]
  }

  waves <- c(2015L, 2018L, 2020L)
  cognition <- setNames(vector("list", length(waves)), waves)
  died <- setNames(vector("list", length(waves)), waves)
  tracking_month <- setNames(vector("list", length(waves)), waves)
  process_columns <- c(
    "cognition_source_any_response", "proxy_excluded", "process_issue"
  )
  for (wave in waves) {
    cognition[[as.character(wave)]] <-
      .iw_valid_cognition(cognition_panel, ids, wave)
    died[[as.character(wave)]] <- .iw_logical(
      .iw_lookup(tracking_panel, ids, wave, "died", "tracking"),
      paste0("died_", wave)
    )
    tracking_year <- .iw_numeric(.iw_lookup(
      tracking_panel, ids, wave, "interview_year", "tracking"
    ))
    tracking_calendar_month <- .iw_numeric(.iw_lookup(
      tracking_panel, ids, wave, "interview_month", "tracking"
    ))
    tracking_valid <- is.finite(tracking_year) &
      is.finite(tracking_calendar_month) & tracking_calendar_month %in% 1:12
    tracking_month[[as.character(wave)]] <- rep(NA_real_, length(ids))
    tracking_month[[as.character(wave)]][tracking_valid] <-
      tracking_year[tracking_valid] * 12 +
      tracking_calendar_month[tracking_valid] - 1
  }
  if (any(!cognition[["2015"]]$valid) ||
      any(!is.na(died[["2015"]]) & died[["2015"]])) {
    stop("The B4 spine must have valid direct 2015 cognition and no 2015 death.",
         call. = FALSE)
  }
  baseline_month <- cognition[["2015"]]$month
  baseline_score <- cognition[["2015"]]$score

  row_list <- vector("list", length(waves))
  prior_dead <- rep(FALSE, length(ids))
  prior_state <- rep("landmark_observed", length(ids))
  prior_score <- baseline_score
  prior_month <- baseline_month
  prior_process <- setNames(vector("list", length(process_columns)),
                            process_columns)
  baseline_source <- cognition_panel[
    .iw_numeric(cognition_panel$wave) == 2015L, , drop = FALSE
  ]
  for (column in process_columns) {
    prior_process[[column]] <- if (column %in% names(baseline_source)) {
      .iw_logical(
        baseline_source[[column]][match(ids, as.character(baseline_source$ID))],
        paste0(column, "_2015")
      )
    } else {
      rep(NA, length(ids))
    }
  }

  for (j in seq_along(waves)) {
    wave <- waves[j]
    key <- as.character(wave)
    score_info <- cognition[[key]]
    current_died <- died[[key]]
    if (any(score_info$valid & (!is.na(current_died) & current_died)) ||
        any(score_info$valid & prior_dead) ||
        any((!is.na(current_died) & !current_died) & prior_dead)) {
      stop("Cognition/alive status occurs at or after a known prior death.",
           call. = FALSE)
    }
    known_dead <- prior_dead | (!is.na(current_died) & current_died)
    risk <- !known_dead
    observed <- score_info$valid
    state <- ifelse(
      known_dead, "known_death",
      ifelse(observed, "observed_direct_cognition",
             ifelse(!is.na(current_died) & !current_died,
                    "known_alive_cognition_unobserved", "unknown_or_lost"))
    )
    analysis_time <- rep(NA_real_, length(ids))
    analysis_time[observed] <-
      (score_info$month[observed] - baseline_month[observed]) / 12
    if (any(observed & (!is.finite(analysis_time) | analysis_time < 0)) ||
        any(wave > 2015L & observed & analysis_time <= 0)) {
      stop("Observed cognition has invalid actual time from 2015.",
           call. = FALSE)
    }
    prior_missing <- !is.finite(prior_score)
    prior_filled <- prior_score
    prior_filled[prior_missing] <- baseline_score[prior_missing]
    row <- participant
    row$wave <- wave
    row$protocol_harmonized_cognition <- score_info$score
    row$analysis_time_years <- analysis_time
    best_visit_month <- score_info$month
    use_tracking_now <- !is.finite(best_visit_month) &
      is.finite(tracking_month[[key]])
    best_visit_month[use_tracking_now] <-
      tracking_month[[key]][use_tracking_now]
    if (wave > 2015L) {
      invalid_current_order <- is.finite(best_visit_month) &
        best_visit_month <= baseline_month
      invalid_prior_order <- is.finite(best_visit_month) &
        is.finite(prior_month) & best_visit_month <= prior_month
      if (any(invalid_current_order | invalid_prior_order)) {
        stop("Follow-up visit months are not chronologically ordered.",
             call. = FALSE)
      }
    }
    row$best_visit_month <- best_visit_month
    row$cognition_observed <- observed
    row$known_dead_by_visit <- known_dead
    row$cognitive_observation_risk <- risk
    row$visit_state <- factor(
      state,
      levels = c(
        "observed_direct_cognition", "known_alive_cognition_unobserved",
        "unknown_or_lost", "known_death"
      )
    )
    row$prior_visit_state <- factor(
      prior_state,
      levels = c(
        "landmark_observed", "observed_direct_cognition",
        "known_alive_cognition_unobserved", "unknown_or_lost", "known_death"
      )
    )
    row$prior_cognition_filled <- prior_filled
    row$prior_cognition_missing <- prior_missing
    row$prior_visit_month_years <- (prior_month - baseline_month) / 12
    row$prior_source_any_response <-
      prior_process$cognition_source_any_response
    row$prior_proxy_excluded <- prior_process$proxy_excluded
    row$prior_process_issue <- prior_process$process_issue
    row_list[[j]] <- row

    if (wave < 2020L) {
      prior_state <- state
      prior_score <- score_info$score
      prior_score[!observed] <- NA_real_
      prior_month <- score_info$month
      use_tracking <- !is.finite(prior_month) &
        is.finite(tracking_month[[key]])
      prior_month[use_tracking] <- tracking_month[[key]][use_tracking]
      prior_month[!is.finite(prior_month)] <- baseline_month[
        !is.finite(prior_month)
      ]
      source <- cognition_panel[
        .iw_numeric(cognition_panel$wave) == wave, , drop = FALSE
      ]
      for (column in process_columns) {
        prior_process[[column]] <- if (column %in% names(source)) {
          .iw_logical(
            source[[column]][match(ids, as.character(source$ID))],
            paste0(column, "_", wave)
          )
        } else {
          rep(NA, length(ids))
        }
      }
    }
    prior_dead <- known_dead
  }
  spine <- do.call(rbind, row_list)
  spine <- spine[order(spine$ID, spine$wave), , drop = FALSE]
  rownames(spine) <- NULL

  flow <- do.call(rbind, lapply(waves, function(wave) {
    x <- spine[spine$wave == wave, , drop = FALSE]
    data.frame(
      marker = marker,
      wave = wave,
      B4_source_n = nrow(x),
      cognitive_observation_risk_n = sum(x$cognitive_observation_risk),
      observed_direct_cognition_n = sum(x$cognition_observed),
      known_alive_unobserved_n = sum(
        x$visit_state == "known_alive_cognition_unobserved"
      ),
      unknown_or_lost_n = sum(x$visit_state == "unknown_or_lost"),
      known_death_n = sum(x$visit_state == "known_death"),
      stringsAsFactors = FALSE
    )
  }))
  missingness <- .iw_missingness_table(participant, covariates, marker)
  source_qc <- data.frame(
    marker = marker,
    B4_source_n = length(ids),
    clusters_n = length(unique(participant[[cluster]])),
    complete_adjustment_participants_n = sum(rowSums(vapply(
      participant[covariates], .iw_observed_value, logical(length(ids))
    )) == length(covariates)),
    source_flag = source_flag,
    exposure_standardization_center = standardization$center,
    exposure_standardization_scale = standardization$scale,
    future_score_selection_used_to_define_source = FALSE,
    stringsAsFactors = FALSE
  )
  output <- list(
    spine = spine,
    aggregate_flow = flow,
    aggregate_covariate_missingness = missingness,
    aggregate_source_qc = source_qc,
    standardization_contract = list(
      marker = marker,
      source_column = expected_source_column,
      center = as.numeric(standardization$center),
      scale = as.numeric(standardization$scale),
      reference_n = as.integer(standardization$reference_n),
      source = as.character(standardization$source)
    ),
    interface_contract = data.frame(
      item = c(
        "source population", "death handling", "return after missed visit",
        "weight time structure", "stabilizing numerator",
        "prior-history redundancy policy",
        "covariate imputation requirement"
      ),
      specification = c(
        paste0(marker, " ", source_flag, " (B4)"),
        "known death excluded from cognitive-observation risk; not coded nonresponse",
        paste(
          "allowed; the 2020 visit-specific weight conditions on full nonredundant",
          "pre-2020 history without multiplying a realised 2018 ratio"
        ),
        "visit-specific conditional observation weight; baseline fixed at 1",
        paste(
          "wave-specific intercept-only marginal observation probability;",
          "no history-only numerator"
        ),
        paste(
          "retain cognition missingness and source status; exclude the derived",
          "process-issue composite only after exact redundancy verification"
        ),
        "complete all 13 baseline covariates on the B4 source within each MI"
      ),
      stringsAsFactors = FALSE
    )
  )
  class(output) <- c("charls_ipcw_spine", "list")
  output
}

#' Convert an incomplete-covariate B4 spine to participant-wide MI input.
#'
#' This adapter closes the interface gap with `impute_baseline_covariates()`:
#' use its returned `participant_data`, `impute_columns`, `predictor_columns`,
#' and `id_columns`, then pass each safely completed participant dataset back to
#' `prepare_b_continuous_ipcw_spine()`. Do not use the future-score-selected
#' `prepare_b_continuous_imputation_frame()` for IPCW selection models.
prepare_b4_ipcw_imputation_frame <- function(
    prepared,
    covariates = .iw_locked_covariates,
    cluster = "communityID") {
  if (!inherits(prepared, "charls_ipcw_spine")) {
    stop("`prepared` must come from prepare_b_continuous_ipcw_spine().",
         call. = FALSE)
  }
  if (!identical(covariates, .iw_locked_covariates)) {
    stop("The locked 13-covariate IPCW imputation contract was changed.",
         call. = FALSE)
  }
  data <- prepared$spine
  .iw_require_columns(
    data,
    unique(c(
      "ID", "marker", "wave", cluster, "exposure_z", covariates,
      "protocol_harmonized_cognition", "cognition_observed", "visit_state",
      "best_visit_month"
    )),
    "B4 IPCW spine"
  )
  landmark <- data[data$wave == 2015L, , drop = FALSE]
  .iw_assert_unique(landmark, "ID", "B4 landmark rows")
  ids <- as.character(landmark$ID)
  participant <- landmark[
    , unique(c("ID", cluster, "exposure_z", covariates)), drop = FALSE
  ]
  state <- list()
  for (wave in c(2015L, 2018L, 2020L)) {
    source <- data[data$wave == wave, , drop = FALSE]
    .iw_assert_unique(source, "ID", paste0("B4 wave ", wave))
    index <- match(ids, as.character(source$ID))
    score <- .iw_numeric(source$protocol_harmonized_cognition[index])
    observed <- .iw_logical(
      source$cognition_observed[index], paste0("cognition_observed_", wave)
    )
    score[!observed] <- NA_real_
    participant[[paste0("cognition_", wave)]] <- score
    participant[[paste0("cognition_observed_", wave)]] <- observed
    participant[[paste0("best_visit_month_", wave)]] <- .iw_numeric(
      source$best_visit_month[index]
    )
    state[[as.character(wave)]] <- as.character(source$visit_state[index])
  }
  participant$followup_response_history <- factor(
    paste(state[["2018"]], state[["2020"]], sep = "__to__")
  )
  predictors <- c(
    "exposure_z", "cognition_2015", "cognition_2018", "cognition_2020",
    "followup_response_history", "best_visit_month_2018",
    "best_visit_month_2020"
  )
  missingness <- .iw_missingness_table(participant, covariates,
                                       unique(data$marker))
  output <- list(
    participant_data = participant,
    impute_columns = covariates,
    predictor_columns = predictors,
    id_columns = c("ID", cluster),
    auxiliary_dictionary = data.frame(
      variable = c(
        "followup_response_history", "best_visit_month_2018",
        "best_visit_month_2020"
      ),
      role = c(
        "combined B4 response/death/unresolved history",
        "2018 cognition month with tracking-month fallback",
        "2020 cognition month with tracking-month fallback"
      ),
      stringsAsFactors = FALSE
    ),
    aggregate_qc = data.frame(
      marker = unique(as.character(data$marker)),
      B4_participants_n = nrow(participant),
      B4_clusters_n = length(unique(participant[[cluster]])),
      covariate_missing_cells_n = sum(missingness$missing_n),
      followup_2018_observed_n = sum(participant$cognition_observed_2018),
      followup_2020_observed_n = sum(participant$cognition_observed_2020),
      future_score_selection_used = FALSE,
      stringsAsFactors = FALSE
    ),
    aggregate_covariate_missingness = missingness
  )
  class(output) <- c("charls_b4_ipcw_imputation_frame", "list")
  output
}

.iw_predictor_has_information <- function(x) {
  observed <- x[.iw_observed_value(x)]
  length(observed) > 1L && length(unique(as.character(observed))) > 1L
}

.iw_fit_logit <- function(data, response, predictors, label) {
  .iw_require_columns(data, c(response, predictors), label)
  y <- .iw_logical(data[[response]], response)
  if (anyNA(y) || length(unique(y)) != 2L) {
    stop(label, " needs both observed and unobserved outcomes.", call. = FALSE)
  }
  missing_predictor <- vapply(
    data[predictors], function(x) any(!.iw_observed_value(x)), logical(1L)
  )
  if (any(missing_predictor)) {
    stop(
      label, " has missing predictors: ",
      paste(predictors[missing_predictor], collapse = ", "), ".",
      call. = FALSE
    )
  }
  used <- predictors[vapply(
    data[predictors], .iw_predictor_has_information, logical(1L)
  )]
  formula <- stats::reformulate(used, response = response)
  frame <- stats::model.frame(
    formula, data = data, na.action = stats::na.fail,
    drop.unused.levels = TRUE
  )
  design <- stats::model.matrix(formula, frame)
  design_rank <- qr(design)$rank
  if (design_rank != ncol(design)) {
    stop(label, " has an aliased or rank-deficient design matrix.",
         call. = FALSE)
  }
  warnings <- character()
  fit <- withCallingHandlers(
    stats::glm(
      formula, data = frame, family = stats::binomial(),
      na.action = stats::na.fail, model = FALSE, x = FALSE, y = FALSE
    ),
    warning = function(warning) {
      warnings <<- unique(c(warnings, conditionMessage(warning)))
      invokeRestart("muffleWarning")
    }
  )
  probability <- as.numeric(stats::predict(fit, type = "response"))
  coefficient <- stats::coef(fit)
  separation_warning <- any(grepl(
    "did not converge|fitted probabilities numerically 0 or 1|separation",
    warnings, ignore.case = TRUE
  ))
  extreme_probability <- any(
    probability <= .iw_separation_probability_tolerance |
      probability >= 1 - .iw_separation_probability_tolerance
  )
  if (!isTRUE(fit$converged) || any(!is.finite(probability)) ||
      any(probability <= 0 | probability >= 1) ||
      any(!is.finite(coefficient)) || length(warnings) ||
      separation_warning || extreme_probability) {
    stop(label, " failed convergence, alias, or separation checks.",
         call. = FALSE)
  }
  list(
    probability = probability,
    formula = paste(deparse(formula), collapse = " "),
    requested_predictors = predictors,
    used_predictors = used,
    dropped_constant_predictors = setdiff(predictors, used),
    design_columns = colnames(design),
    design_rank = design_rank,
    coefficients_n = length(coefficient),
    converged = isTRUE(fit$converged),
    finite_coefficients = all(is.finite(coefficient)),
    separation_detected = FALSE,
    warnings = warnings
  )
}

.iw_probability_diagnostics <- function(
    marker, wave, model, probability, response, fit) {
  q <- stats::quantile(
    probability, c(0, 0.01, 0.05, 0.5, 0.95, 0.99, 1), names = FALSE
  )
  data.frame(
    marker = marker,
    wave = wave,
    probability_model = model,
    risk_set_n = length(probability),
    observed_n = sum(response),
    observed_rate = mean(response),
    probability_min = q[1L],
    probability_p01 = q[2L],
    probability_p05 = q[3L],
    probability_median = q[4L],
    probability_p95 = q[5L],
    probability_p99 = q[6L],
    probability_max = q[7L],
    probability_below_0_01_n = sum(probability < 0.01),
    probability_above_0_99_n = sum(probability > 0.99),
    fitted_coefficients_n = fit$coefficients_n,
    design_columns = paste(fit$design_columns, collapse = ";"),
    design_rank = fit$design_rank,
    converged = fit$converged,
    finite_coefficients = fit$finite_coefficients,
    separation_detected = fit$separation_detected,
    warnings_n = length(fit$warnings),
    formula = fit$formula,
    dropped_constant_predictors = paste(
      fit$dropped_constant_predictors, collapse = ";"
    ),
    stringsAsFactors = FALSE
  )
}

#' Estimate stabilized visit-specific observation weights on the B4 spine.
#'
#' Denominator models use exposure, exact 2015 cognition, and the locked
#' baseline adjustment set. The 2020 model additionally uses the exact locked
#' 2018 response, state, cognition, visit-month, source, and proxy history;
#' these are unavailable by design to the 2018 model. The derived process-issue
#' composite is captured and safe-coded, then excluded by a fixed semantic
#' hierarchy only after its exact redundancy with cognition missingness and
#' source-unknown status is verified. Each wave has an intercept-only numerator,
#' so its scalar marginal observation probability cancels on within-wave
#' normalization. Follow-up weights are visit-specific: the realised 2018 ratio
#' is never multiplied into a 2020 contribution. Exact whitelists, rather than a
#' name prefix, prohibit current/future fields.
estimate_b_continuous_ipcw <- function(
    prepared,
    covariates = .iw_locked_covariates,
    prior_auxiliaries = .iw_locked_prior_auxiliaries,
    numerator_predictors = .iw_locked_numerator_predictors,
    truncate = c(0.01, 0.99)) {
  if (!inherits(prepared, "charls_ipcw_spine")) {
    stop("`prepared` must come from prepare_b_continuous_ipcw_spine().",
         call. = FALSE)
  }
  if (!identical(covariates, .iw_locked_covariates)) {
    stop("The locked 13-covariate IPCW weight contract was changed.",
         call. = FALSE)
  }
  if (!is.list(prepared$standardization_contract)) {
    stop("The IPCW spine lacks its validated B4 standardization contract.",
         call. = FALSE)
  }
  if (!is.numeric(truncate) || length(truncate) != 2L ||
      any(!is.finite(truncate)) || truncate[1L] < 0 ||
      truncate[2L] > 1 || truncate[1L] >= truncate[2L]) {
    stop("`truncate` must be two ordered probabilities in [0, 1].",
         call. = FALSE)
  }
  if (!identical(prior_auxiliaries, .iw_locked_prior_auxiliaries) ||
      !identical(numerator_predictors, .iw_locked_numerator_predictors)) {
    stop("The locked prior-history predictor whitelist was changed.",
         call. = FALSE)
  }
  data <- prepared$spine
  .iw_require_columns(
    data,
    unique(c(
      "ID", "marker", "wave", "exposure_z",
      "protocol_harmonized_cognition", "analysis_time_years",
      "cognition_observed", "cognitive_observation_risk",
      covariates, prior_auxiliaries, numerator_predictors
    )),
    "IPCW spine"
  )
  marker <- unique(as.character(data$marker))
  if (length(marker) != 1L) stop("IPCW spine mixes markers.", call. = FALSE)
  data$prior_visit_state <- .iw_safe_prior_visit_state_component(
    data$prior_visit_state
  )
  safe_history_fields <- c(
    "prior_cognition_missing", "prior_source_any_response",
    "prior_proxy_excluded", "prior_process_issue"
  )
  for (column in safe_history_fields) {
    data[[column]] <- .iw_safe_history_state(data[[column]], column)
  }
  for (column in c("prior_cognition_filled", "prior_visit_month_years")) {
    data[[column]] <- .iw_numeric(data[[column]], column)
    if (any(!is.finite(data[[column]]))) {
      stop("`", column, "` must be finite after safe history coding.",
           call. = FALSE)
      }
  }
  structural_history_qc <- .iw_verify_process_history_redundancy(data, marker)
  baseline <- data[data$wave == 2015L, , drop = FALSE]
  .iw_assert_unique(baseline, "ID", "IPCW landmark rows")
  baseline_score <- baseline$protocol_harmonized_cognition[
    match(data$ID, baseline$ID)
  ]
  data$cognition_2015 <- .iw_numeric(baseline_score)
  denominator_baseline_predictors <- unique(c(
    "exposure_z", "cognition_2015", covariates
  ))
  if (any(vapply(
    data[covariates], function(x) any(!.iw_observed_value(x)), logical(1L)
  ))) {
    stop(
      "IPCW models require B4-wide completed baseline covariates for each MI; ",
      "the selected B-continuous imputation frame is insufficient.",
      call. = FALSE
    )
  }

  data$.iw_denominator_p <- NA_real_
  data$.iw_numerator_p <- NA_real_
  data$.iw_visit_ratio <- 1
  probability_qc <- list()
  model_specification <- list()

  for (wave in c(2018L, 2020L)) {
    risk_rows <- which(
      data$wave == wave & data$cognitive_observation_risk %in% TRUE
    )
    risk <- data[risk_rows, , drop = FALSE]
    risk$.iw_response <- .iw_logical(
      risk$cognition_observed, paste0("cognition_observed_", wave)
    )
    wave_prior_predictors <- .iw_locked_denominator_history_by_wave[[
      as.character(wave)
    ]]
    wave_history_candidates <- if (wave == 2020L) {
      prior_auxiliaries
    } else {
      character()
    }
    structurally_excluded <- setdiff(
      wave_history_candidates, wave_prior_predictors
    )
    denominator_predictors <- unique(c(
      denominator_baseline_predictors, wave_prior_predictors
    ))
    denominator <- .iw_fit_logit(
      risk, ".iw_response", denominator_predictors,
      paste0(marker, " denominator model at ", wave)
    )
    numerator <- .iw_fit_logit(
      risk, ".iw_response", numerator_predictors,
      paste0(marker, " numerator model at ", wave)
    )
    pd <- denominator$probability
    pn <- numerator$probability
    response <- risk$.iw_response
    ratio <- pn / pd
    if (any(!is.finite(ratio)) || any(ratio <= 0)) {
      stop("Nonfinite stabilized visit-specific observation ratio.",
           call. = FALSE)
    }
    data$.iw_denominator_p[risk_rows] <- pd
    data$.iw_numerator_p[risk_rows] <- pn
    data$.iw_visit_ratio[risk_rows] <- ratio
    probability_qc[[length(probability_qc) + 1L]] <- rbind(
      .iw_probability_diagnostics(
        marker, wave, "denominator", pd, response, denominator
      ),
      .iw_probability_diagnostics(
        marker, wave, "numerator", pn, response, numerator
      )
    )
    model_specification[[length(model_specification) + 1L]] <- data.frame(
      marker = marker,
      wave = wave,
      model = c("denominator", "numerator"),
      formula = c(denominator$formula, numerator$formula),
      candidate_predictors = c(
        paste(
          unique(c(denominator_baseline_predictors, wave_history_candidates)),
          collapse = ";"
        ),
        paste(numerator_predictors, collapse = ";")
      ),
      requested_predictors = c(
        paste(denominator$requested_predictors, collapse = ";"),
        paste(numerator$requested_predictors, collapse = ";")
      ),
      used_predictors = c(
        paste(denominator$used_predictors, collapse = ";"),
        paste(numerator$used_predictors, collapse = ";")
      ),
      dropped_constant_predictors = c(
        paste(denominator$dropped_constant_predictors, collapse = ";"),
        paste(numerator$dropped_constant_predictors, collapse = ";")
      ),
      structurally_excluded_predictors = c(
        paste(structurally_excluded, collapse = ";"), ""
      ),
      structural_exclusion_rule = c(
        if (length(structurally_excluded)) {
          "fixed semantic hierarchy after exact redundancy verification"
        } else {
          "none"
        },
        "none"
      ),
      structural_redundancy_verified = c(
        if (wave == 2020L) {
          structural_history_qc$redundancy_verified
        } else {
          NA
        },
        NA
      ),
      design_columns = c(
        paste(denominator$design_columns, collapse = ";"),
        paste(numerator$design_columns, collapse = ";")
      ),
      design_rank = c(denominator$design_rank, numerator$design_rank),
      visit_specific_conditional_observation_weight = TRUE,
      prior_visit_ratio_multiplied = FALSE,
      numerator_intercept_only = TRUE,
      observation_weight_ratio =
        "Pr(R_t=1)/Pr(R_t=1 | locked previsit predictors)",
      only_previsit_information = TRUE,
      death_coded_as_nonresponse = FALSE,
      unknown_or_lost_coded_as_nonresponse = TRUE,
      stringsAsFactors = FALSE
    )
  }

  analysis <- data[data$cognition_observed %in% TRUE, , drop = FALSE]
  if (any(!is.finite(analysis$.iw_visit_ratio) |
          analysis$.iw_visit_ratio <= 0)) {
    stop("Observed outcome rows lack positive raw stabilized weights.",
         call. = FALSE)
  }
  raw <- analysis$.iw_visit_ratio
  analysis$ipcw_raw_stabilized <- raw
  analysis$ipcw_normalized <- NA_real_
  analysis$ipcw_truncated <- NA_real_
  ess <- function(w) sum(w)^2 / sum(w^2)
  wave_weight_qc <- list()
  for (wave in c(2015L, 2018L, 2020L)) {
    rows <- which(analysis$wave == wave)
    wave_raw <- raw[rows]
    if (!length(rows)) {
      stop("Every analysis wave must contain observed outcome rows.",
           call. = FALSE)
    }
    if (wave == 2015L) {
      normalized_wave <- rep(1, length(rows))
      final_wave <- normalized_wave
      cut_wave <- c(1, 1)
      truncated_low <- 0L
      truncated_high <- 0L
      policy <- "baseline fixed at 1; never normalized or truncated"
    } else {
      normalized_wave <- wave_raw / mean(wave_raw)
      cut_wave <- stats::quantile(
        normalized_wave, truncate, names = FALSE, type = 7
      )
      truncated_wave <- pmin(
        pmax(normalized_wave, cut_wave[1L]), cut_wave[2L]
      )
      final_wave <- truncated_wave / mean(truncated_wave)
      truncated_low <- sum(normalized_wave < cut_wave[1L])
      truncated_high <- sum(normalized_wave > cut_wave[2L])
      policy <- "normalized and truncated within observed follow-up wave"
    }
    analysis$ipcw_normalized[rows] <- normalized_wave
    analysis$ipcw_truncated[rows] <- final_wave
    wave_weight_qc[[length(wave_weight_qc) + 1L]] <- data.frame(
      marker = marker,
      wave = wave,
      observed_outcome_rows_n = length(rows),
      participants_n = length(unique(analysis$ID[rows])),
      raw_weight_min = min(wave_raw),
      raw_weight_max = max(wave_raw),
      normalized_pretruncate_mean = mean(normalized_wave),
      normalized_pretruncate_min = min(normalized_wave),
      normalized_pretruncate_p01 = cut_wave[1L],
      normalized_pretruncate_p99 = cut_wave[2L],
      normalized_pretruncate_max = max(normalized_wave),
      truncated_low_n = truncated_low,
      truncated_high_n = truncated_high,
      final_weight_mean = mean(final_wave),
      final_weight_min = min(final_wave),
      final_weight_max = max(final_wave),
      pretruncate_effective_sample_size = ess(normalized_wave),
      final_effective_sample_size = ess(final_wave),
      weight_policy = policy,
      stringsAsFactors = FALSE
    )
  }
  wave_weight_qc <- do.call(rbind, wave_weight_qc)
  normalized <- analysis$ipcw_normalized
  final <- analysis$ipcw_truncated
  weight_qc <- data.frame(
    marker = marker,
    analysis_observations_n = length(final),
    analysis_participants_n = length(unique(analysis$ID)),
    raw_weight_min = min(raw),
    raw_weight_max = max(raw),
    normalized_pretruncate_mean = mean(normalized),
    normalized_pretruncate_min = min(normalized),
    normalized_pretruncate_p01 = stats::quantile(
      normalized, 0.01, names = FALSE, type = 7
    ),
    normalized_pretruncate_p99 = stats::quantile(
      normalized, 0.99, names = FALSE, type = 7
    ),
    normalized_pretruncate_max = max(normalized),
    normalized_pretruncate_above_5_n = sum(normalized > 5),
    normalized_pretruncate_above_10_n = sum(normalized > 10),
    normalized_pretruncate_below_0_1_n = sum(normalized < 0.1),
    truncated_low_n = sum(wave_weight_qc$truncated_low_n),
    truncated_high_n = sum(wave_weight_qc$truncated_high_n),
    final_weight_mean = mean(final),
    final_weight_min = min(final),
    final_weight_max = max(final),
    pretruncate_effective_sample_size = ess(normalized),
    final_effective_sample_size = ess(final),
    truncation_lower_probability = truncate[1L],
    truncation_upper_probability = truncate[2L],
    truncation_scope = "within observed follow-up wave",
    baseline_truncation_policy =
      "baseline fixed at 1; never normalized or truncated",
    weight_time_structure = "visit-specific conditional observation weight",
    prior_visit_ratio_multiplied = FALSE,
    numerator_intercept_only = TRUE,
    stringsAsFactors = FALSE
  )
  weight_contract <- list(
    marker = marker,
    covariates = covariates,
    denominator_baseline_predictors = denominator_baseline_predictors,
    prior_auxiliaries = prior_auxiliaries,
    numerator_predictors = numerator_predictors,
    history_semantic_hierarchy = .iw_locked_history_hierarchy,
    denominator_history_predictors_by_wave =
      .iw_locked_denominator_history_by_wave,
    structural_history_diagnostics = structural_history_qc,
    weight_time_structure =
      "visit-specific conditional observation weight",
    prior_visit_ratio_multiplied = FALSE,
    numerator_model =
      "wave-specific intercept-only marginal observation probability",
    numerator_intercept_only = TRUE,
    observation_weight_ratio =
      "Pr(R_t=1)/Pr(R_t=1 | locked previsit predictors)",
    prior_history_coding = list(
      prior_cognition_missing = "no/yes/unknown factor",
      prior_visit_state = paste(
        "unknown-or-lost component; combined with prior_cognition_missing",
        "to retain response/state information without deterministic aliasing"
      ),
      prior_source_any_response = "no/yes/unknown factor",
      prior_proxy_excluded = "no/yes/unknown factor",
      prior_process_issue = paste(
        "no/yes/unknown factor retained for audit, then excluded from the",
        "denominator after exact redundancy verification"
      ),
      constant_columns = "requested, then dropped and recorded before fitting"
    ),
    methodological_amendment = paste(
      "pre-formal correction: no cumulative/path product and no history-only",
      "stabilizing numerator under the working-independent marginal GEE;",
      "fixed semantic exclusion of an exactly redundant process composite"
    ),
    model_specification = do.call(rbind, model_specification),
    truncation_probabilities = as.numeric(truncate),
    truncation_scope = "within observed follow-up wave",
    baseline_truncation_policy =
      "baseline fixed at 1; never normalized or truncated",
    standardization = prepared$standardization_contract
  )
  output <- list(
    analysis_data = analysis,
    probability_diagnostics = do.call(rbind, probability_qc),
    weight_diagnostics = weight_qc,
    wave_weight_diagnostics = wave_weight_qc,
    model_specification = do.call(rbind, model_specification),
    structural_history_diagnostics = structural_history_qc,
    weight_contract = weight_contract,
    aggregate_flow = prepared$aggregate_flow,
    estimand_note = data.frame(
      estimand = paste0(
        "B4-source marginal cognition trajectory association per 1-SD ",
        marker, " TWA under modeled alive-cognition observation"
      ),
      selection_correction = paste(
        "all B4 landmark rows plus observed follow-up rows; future-score",
        "selection is not used to define the weighted source"
      ),
      missingness_pattern = "nonmonotone return allowed",
      weight_time_structure = paste(
        "visit-specific conditional observation weights; 2020 conditions on",
        "full nonredundant previsit history without multiplying the realised 2018 ratio"
      ),
      numerator_specification = paste(
        "wave-specific intercept-only marginal observation probability;",
        "the scalar cancels under within-wave normalization"
      ),
      prior_history_redundancy = paste(
        "prior_process_issue is excluded by fixed semantic priority only after",
        "zero-mismatch exact redundancy verification"
      ),
      stringsAsFactors = FALSE
    )
  )
  class(output) <- c("charls_b_continuous_ipcw", "list")
  output
}

.iw_constant_within_id <- function(x, id) {
  all(vapply(split(seq_along(id), id), function(i) {
    value <- x[i]
    if (is.factor(value)) value <- as.character(value)
    key <- ifelse(is.na(value), "<NA>", paste0("<V>", value))
    length(unique(key)) == 1L
  }, logical(1L)))
}

.iw_cluster_sandwich <- function(X, residual, weight, cluster) {
  bread_inv <- solve(crossprod(X, weight * X))
  scores <- rowsum(X * as.numeric(weight * residual), group = cluster,
                   reorder = FALSE)
  meat <- crossprod(scores)
  clusters <- nrow(scores)
  n <- nrow(X)
  p <- ncol(X)
  correction <- if (clusters > 1L && n > p) {
    (clusters / (clusters - 1)) * ((n - 1) / (n - p))
  } else {
    1
  }
  correction * bread_inv %*% meat %*% bread_inv
}

# A one-way digest of the protected participant-to-community mapping. The
# mapping itself must never leave memory; only this whole-map SHA-256 digest is
# carried in the cross-imputation contract.
.iw_cluster_mapping_sha256 <- function(id, community) {
  if (!requireNamespace("digest", quietly = TRUE)) {
    stop("Package `digest` is required for the protected cluster-mapping contract.",
         call. = FALSE)
  }
  mapping <- unique(data.frame(
    participant = as.character(id),
    community = as.character(community),
    stringsAsFactors = FALSE
  ))
  mapping <- mapping[order(mapping$participant, mapping$community), , drop = FALSE]
  encoded <- paste0(
    nchar(mapping$participant, type = "bytes"), ":",
    mapping$participant, "|",
    nchar(mapping$community, type = "bytes"), ":",
    mapping$community
  )
  digest::digest(
    paste(encoded, collapse = "\n"), algo = "sha256", serialize = FALSE
  )
}

#' Fit the weighted marginal Gaussian GEE with two sandwich inferences.
#'
#' With identity link and working independence this estimating equation is
#' weighted least squares. The primary sandwich covariance clusters the score
#' contributions by CHARLS community/PSU. A participant-clustered covariance is
#' retained as an explicitly labelled sensitivity. Both use the identical
#' point estimate; neither is a mixed-model or survey-design estimator.
fit_ipcw_marginal_gee <- function(
    weighted,
    covariates = .iw_locked_covariates,
    id = "ID",
    community = "communityID",
    outcome = "protocol_harmonized_cognition",
    time = "analysis_time_years",
    exposure = "exposure_z",
    weight = "ipcw_truncated",
    conf_level = 0.95) {
  if (!inherits(weighted, "charls_b_continuous_ipcw")) {
    stop("`weighted` must come from estimate_b_continuous_ipcw().",
         call. = FALSE)
  }
  if (!identical(covariates, .iw_locked_covariates)) {
    stop("The locked 13-covariate GEE adjustment contract was changed.",
         call. = FALSE)
  }
  if (!identical(id, "ID") || !identical(community, "communityID")) {
    stop(
      "The locked participant and CHARLS community/PSU cluster variables were changed.",
      call. = FALSE
    )
  }
  data <- weighted$analysis_data
  .iw_require_columns(
    data,
    unique(c(id, community, outcome, time, exposure, weight, covariates)),
    "weighted GEE data"
  )
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("`conf_level` must be strictly between 0 and 1.", call. = FALSE)
  }
  id_value <- as.character(data[[id]])
  community_value <- as.character(data[[community]])
  y <- .iw_numeric(data[[outcome]])
  t <- .iw_numeric(data[[time]])
  z <- .iw_numeric(data[[exposure]])
  w <- .iw_numeric(data[[weight]])
  if (anyNA(id_value) || any(!nzchar(id_value)) ||
      anyNA(community_value) || any(!nzchar(community_value)) ||
      any(!is.finite(y) | y < 0 | y > 21) ||
      any(!is.finite(t) | t < 0) || any(!is.finite(z)) ||
      any(!is.finite(w) | w <= 0)) {
    stop("Weighted GEE structural fields are invalid.", call. = FALSE)
  }
  if (!.iw_constant_within_id(community_value, id_value)) {
    stop("Each participant must map to exactly one CHARLS community/PSU.",
         call. = FALSE)
  }
  communities <- length(unique(community_value))
  if (communities < 2L) {
    stop("Community-cluster inference requires at least two communities/PSUs.",
         call. = FALSE)
  }
  if (!.iw_constant_within_id(z, id_value)) {
    stop("Standardized exposure is not constant within participant.",
         call. = FALSE)
  }
  for (column in covariates) {
    if (any(!.iw_observed_value(data[[column]])) ||
        !.iw_constant_within_id(data[[column]], id_value)) {
      stop("Baseline covariate `", column,
           "` is missing or varies within participant.", call. = FALSE)
    }
  }
  baseline_count <- table(id_value[t == 0])
  if (any(!unique(id_value) %in% names(baseline_count)) ||
      any(baseline_count != 1L)) {
    stop("Every B4 participant must contribute exactly one 2015 baseline row.",
         call. = FALSE)
  }
  model_data <- data.frame(
    .iw_y = y, .iw_time = t, .iw_exposure_z = z,
    stringsAsFactors = FALSE
  )
  internal <- paste0(".iw_cov_", seq_along(covariates))
  factor_levels <- setNames(vector("list", length(covariates)), covariates)
  covariate_classes <- setNames(character(length(covariates)), covariates)
  for (j in seq_along(covariates)) {
    x <- data[[covariates[j]]]
    if (is.character(x) || is.logical(x)) x <- factor(x)
    model_data[[internal[j]]] <- x
    factor_levels[[covariates[j]]] <- if (is.factor(x)) {
      levels(x)
    } else {
      character()
    }
    covariate_classes[[covariates[j]]] <- class(x)[1L]
  }
  formula <- stats::reformulate(
    c(
      ".iw_time", ".iw_exposure_z", ".iw_time:.iw_exposure_z",
      internal, paste0(".iw_time:", internal)
    ),
    response = ".iw_y"
  )
  frame <- stats::model.frame(
    formula, data = model_data, na.action = stats::na.fail,
    drop.unused.levels = FALSE
  )
  X <- stats::model.matrix(formula, frame)
  if (qr(X)$rank != ncol(X)) {
    stop("The prespecified weighted GEE design matrix is rank deficient.",
         call. = FALSE)
  }
  beta <- as.numeric(solve(crossprod(X, w * X), crossprod(X, w * y)))
  names(beta) <- colnames(X)
  residual <- y - as.numeric(X %*% beta)
  community_covariance <- .iw_cluster_sandwich(
    X, residual, w, community_value
  )
  participant_covariance <- .iw_cluster_sandwich(X, residual, w, id_value)
  community_se <- sqrt(diag(community_covariance))
  participant_se <- sqrt(diag(participant_covariance))
  participants <- length(unique(id_value))
  if (participants <= 1L || any(!is.finite(beta)) ||
      any(!is.finite(community_covariance)) ||
      any(!is.finite(participant_covariance)) ||
      any(!is.finite(community_se) | community_se <= 0) ||
      any(!is.finite(participant_se) | participant_se <= 0)) {
    stop("A community- or participant-clustered GEE covariance is invalid.",
         call. = FALSE)
  }
  make_coefficient <- function(se, df, standard_error_name) {
    statistic <- beta / se
    critical <- stats::qt(1 - (1 - conf_level) / 2, df = df)
    output <- data.frame(
      term = names(beta), estimate = beta, robust_std_error = se,
      df = df, statistic = statistic,
      p_value = 2 * stats::pt(abs(statistic), df = df, lower.tail = FALSE),
      conf_low = beta - critical * se,
      conf_high = beta + critical * se,
      confidence_level = conf_level,
      stringsAsFactors = FALSE
    )
    names(output)[names(output) == "robust_std_error"] <- standard_error_name
    output
  }
  community_df <- communities - 1L
  participant_df <- participants - 1L
  coefficient <- make_coefficient(
    community_se, community_df, "community_cluster_robust_std_error"
  )
  participant_coefficient <- make_coefficient(
    participant_se, participant_df,
    "participant_cluster_robust_std_error"
  )
  target_term <- ".iw_time:.iw_exposure_z"
  target <- coefficient[coefficient$term == target_term, , drop = FALSE]
  participant_target <- participant_coefficient[
    participant_coefficient$term == target_term, , drop = FALSE
  ]
  if (nrow(target) != 1L || nrow(participant_target) != 1L ||
      !identical(target$estimate, participant_target$estimate)) {
    stop("The exposure-by-actual-time estimand is not uniquely identified.",
         call. = FALSE)
  }
  target$estimand <- "exposure_by_actual_time"
  target$units <- "cognition points/year per 1-SD higher marker TWA"
  target$inference_role <- "community_primary"
  target$cluster_variable <- community
  target$cluster_unit <- "CHARLS community/PSU"
  target$cluster_method <- "one-way community-cluster sandwich"
  target$clusters_n <- communities
  participant_target$estimand <- "exposure_by_actual_time"
  participant_target$units <-
    "cognition points/year per 1-SD higher marker TWA"
  participant_target$inference_role <- "participant_cluster_sensitivity"
  participant_target$cluster_variable <- id
  participant_target$cluster_unit <- "participant"
  participant_target$cluster_method <-
    "one-way participant-cluster sandwich"
  participant_target$clusters_n <- participants
  participant_mapping <- unique(data.frame(
    participant = id_value, community = community_value,
    stringsAsFactors = FALSE
  ))
  participants_per_community <- table(participant_mapping$community)
  observations_per_community <- table(community_value)
  mapping_sha256 <- .iw_cluster_mapping_sha256(id_value, community_value)
  cluster_qc <- data.frame(
    primary_inference_role = "community_primary",
    primary_cluster_variable = community,
    primary_cluster_unit = "CHARLS community/PSU",
    primary_cluster_method = "one-way community-cluster sandwich",
    primary_clusters_n = communities,
    primary_complete_data_df = community_df,
    primary_df_rule = "G_community - 1",
    participant_sensitivity_role = "participant_cluster_sensitivity",
    participant_sensitivity_cluster_variable = id,
    participant_sensitivity_cluster_unit = "participant",
    participant_sensitivity_cluster_method =
      "one-way participant-cluster sandwich",
    participant_sensitivity_clusters_n = participants,
    participant_sensitivity_complete_data_df = participant_df,
    participant_sensitivity_df_rule = "N_participant - 1",
    participant_mapping_complete = TRUE,
    participant_maps_to_one_community = TRUE,
    participants_per_community_min = min(participants_per_community),
    participants_per_community_median = stats::median(
      as.numeric(participants_per_community)
    ),
    participants_per_community_max = max(participants_per_community),
    observations_per_community_min = min(observations_per_community),
    observations_per_community_median = stats::median(
      as.numeric(observations_per_community)
    ),
    observations_per_community_max = max(observations_per_community),
    singleton_communities_n = sum(participants_per_community == 1L),
    protected_mapping_sha256 = mapping_sha256,
    stringsAsFactors = FALSE
  )
  fit_qc <- data.frame(
    observations_n = nrow(data),
    participants_n = participants,
    communities_n = communities,
    participants_with_followup_observation_n = sum(
      vapply(split(t, id_value), function(x) any(x > 0), logical(1L))
    ),
    fixed_effect_parameters_n = ncol(X),
    residual_df_working = nrow(X) - ncol(X),
    community_cluster_df = community_df,
    participant_cluster_df = participant_df,
    outcome_min = min(y),
    outcome_max = max(y),
    analysis_time_min_years = min(t),
    analysis_time_max_years = max(t),
    weight_mean = mean(w),
    weight_min = min(w),
    weight_max = max(w),
    working_correlation = "independence",
    link = "identity",
    variance = "Gaussian",
    robust_cluster_primary = "CHARLS community/PSU",
    robust_cluster_sensitivity = "participant",
    stringsAsFactors = FALSE
  )
  specification <- data.frame(
    fixed_formula = paste(deparse(formula), collapse = " "),
    covariates_enter_main_and_time_interactions = TRUE,
    actual_month_level_years_used = TRUE,
    exposure_already_standardized_on_B4 = TRUE,
    estimator = "weighted marginal Gaussian GEE, working independence",
    primary_inference = paste(
      "one-way community-cluster sandwich with t(df = G_community - 1)"
    ),
    sensitivity_inference = paste(
      "one-way participant-cluster sandwich with",
      "t(df = N_participant - 1)"
    ),
    stringsAsFactors = FALSE
  )
  marker <- unique(as.character(data$marker))
  if (length(marker) != 1L || !marker %in% names(.iw_marker_twa)) {
    stop("The weighted GEE data do not have one supported marker.",
         call. = FALSE)
  }
  analysis_contract <- list(
    version = "ipcw-gee-contract-v4-community-primary",
    marker = marker,
    covariates = covariates,
    covariate_classes = covariate_classes,
    factor_levels = factor_levels,
    gee_formula = paste(deparse(formula), collapse = " "),
    gee_design_columns = colnames(X),
    weight_contract = weighted$weight_contract,
    estimand = "exposure_by_actual_time",
    target_term = target_term,
    outcome = outcome,
    time = time,
    exposure = exposure,
    weight = weight,
    primary_inference_role = "community_primary",
    primary_cluster_variable = community,
    primary_cluster_unit = "CHARLS community/PSU",
    primary_cluster_method = "one-way community-cluster sandwich",
    primary_clusters_n = communities,
    primary_complete_data_df = community_df,
    primary_df_rule = "G_community - 1",
    sensitivity_inference_role = "participant_cluster_sensitivity",
    sensitivity_cluster_variable = id,
    sensitivity_cluster_unit = "participant",
    sensitivity_cluster_method = "one-way participant-cluster sandwich",
    sensitivity_clusters_n = participants,
    sensitivity_complete_data_df = participant_df,
    sensitivity_df_rule = "N_participant - 1",
    participant_mapping_complete = TRUE,
    participant_maps_to_one_community = TRUE,
    protected_mapping_sha256 = mapping_sha256,
    working_correlation = "independence"
  )
  output <- list(
    coefficients = coefficient,
    primary_estimand = target,
    participant_cluster_sensitivity_coefficients = participant_coefficient,
    participant_cluster_sensitivity_estimand = participant_target,
    fit_diagnostics = fit_qc,
    cluster_diagnostics = cluster_qc,
    formula_specification = specification,
    weight_diagnostics = weighted$weight_diagnostics,
    wave_weight_diagnostics = weighted$wave_weight_diagnostics,
    probability_diagnostics = weighted$probability_diagnostics,
    analysis_contract = analysis_contract
  )
  class(output) <- c("charls_ipcw_gee", "list")
  output
}

#' Rubin-pool both locked cluster inferences for the IPCW-GEE coefficient.
pool_ipcw_gee_estimand <- function(fits, conf_level = 0.95) {
  if (!is.list(fits) || length(fits) < 2L ||
      any(!vapply(fits, inherits, logical(1L), "charls_ipcw_gee"))) {
    stop("`fits` needs at least two IPCW-GEE results.", call. = FALSE)
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("`conf_level` must be strictly between 0 and 1.", call. = FALSE)
  }
  if (any(!vapply(
    fits, function(x) is.list(x$analysis_contract), logical(1L)
  ))) {
    stop("Every IPCW-GEE fit must carry an analysis contract.",
         call. = FALSE)
  }
  reference_contract <- fits[[1L]]$analysis_contract
  contract_match <- vapply(
    fits, function(x) identical(x$analysis_contract, reference_contract),
    logical(1L)
  )
  if (!all(contract_match)) {
    stop(
      "IPCW-GEE fits have incompatible marker, factor, design, weight, or estimand contracts.",
      call. = FALSE
    )
  }
  target_names <- c(
    community_primary = "primary_estimand",
    participant_cluster_sensitivity =
      "participant_cluster_sensitivity_estimand"
  )
  estimand_valid <- vapply(fits, function(x) {
    targets <- lapply(target_names, function(name) x[[name]])
    all(vapply(targets, function(target) {
      is.data.frame(target) && nrow(target) == 1L &&
        identical(as.character(target$estimand), reference_contract$estimand) &&
        identical(as.character(target$term), reference_contract$target_term)
    }, logical(1L))) &&
      identical(targets[[1L]]$estimate, targets[[2L]]$estimate)
  }, logical(1L))
  if (!all(estimand_valid)) {
    stop("IPCW-GEE fits do not contain the locked estimand term.",
         call. = FALSE)
  }
  pool_one <- function(inference_role, target_name) {
    targets <- lapply(fits, `[[`, target_name)
    se_name <- if (inference_role == "community_primary") {
      "community_cluster_robust_std_error"
    } else {
      "participant_cluster_robust_std_error"
    }
    estimates <- vapply(targets, `[[`, numeric(1L), "estimate")
    variances <- vapply(
      targets, function(target) target[[se_name]]^2, numeric(1L)
    )
    complete_df <- min(vapply(targets, `[[`, numeric(1L), "df"))
    clusters_n <- unique(vapply(targets, `[[`, numeric(1L), "clusters_n"))
    cluster_unit <- unique(vapply(
      targets, function(target) as.character(target$cluster_unit),
      character(1L)
    ))
    cluster_variable <- unique(vapply(
      targets, function(target) as.character(target$cluster_variable),
      character(1L)
    ))
    cluster_method <- unique(vapply(
      targets, function(target) as.character(target$cluster_method),
      character(1L)
    ))
    if (length(clusters_n) != 1L || length(cluster_unit) != 1L ||
        length(cluster_variable) != 1L || length(cluster_method) != 1L ||
        any(!is.finite(estimates)) || any(!is.finite(variances)) ||
        any(variances <= 0) || !is.finite(complete_df) ||
        complete_df <= 0 || clusters_n < 2L) {
      stop("IPCW-GEE estimates/variances/cluster df are invalid for pooling.",
           call. = FALSE)
    }
    m <- length(estimates)
    estimate <- mean(estimates)
    within <- mean(variances)
    between <- stats::var(estimates)
    inflation <- (1 + 1 / m) * between
    total <- within + inflation
    if (!is.finite(total) || total <= 0) {
      stop("Rubin total variance is not finite and positive.", call. = FALSE)
    }
    old_df <- if (inflation > 0) {
      (m - 1) * (1 + within / inflation)^2
    } else {
      Inf
    }
    r <- inflation / within
    lambda_old <- if (is.finite(old_df)) {
      (r + 2 / (old_df + 3)) / (r + 1)
    } else {
      r / (r + 1)
    }
    observed_df <- ((complete_df + 1) / (complete_df + 3)) *
      complete_df * (1 - lambda_old)
    df <- if (is.finite(old_df)) {
      1 / (1 / old_df + 1 / observed_df)
    } else {
      observed_df
    }
    if (!is.finite(df) || df <= 0) {
      stop("Barnard-Rubin cluster degrees of freedom are invalid.",
           call. = FALSE)
    }
    se <- sqrt(total)
    statistic <- estimate / se
    critical <- stats::qt(1 - (1 - conf_level) / 2, df)
    df_rule <- if (inference_role == "community_primary") {
      "G_community - 1"
    } else {
      "N_participant - 1"
    }
    data.frame(
      marker = reference_contract$marker,
      inference_role = inference_role,
      estimand = "exposure_by_actual_time",
      units = "cognition points/year per 1-SD higher marker TWA",
      cluster_variable = cluster_variable,
      cluster_unit = cluster_unit,
      cluster_method = cluster_method,
      complete_data_clusters_n = clusters_n,
      complete_data_df_rule = df_rule,
      imputations_m = m,
      estimate = estimate,
      within_variance = within,
      between_variance = between,
      total_variance = total,
      cluster_robust_std_error = se,
      df = df,
      rubin_old_df = old_df,
      complete_data_df = complete_df,
      observed_data_df = observed_df,
      statistic = statistic,
      p_value = 2 * stats::pt(abs(statistic), df, lower.tail = FALSE),
      conf_low = estimate - critical * se,
      conf_high = estimate + critical * se,
      fraction_missing_information = inflation / total +
        (2 / (df + 3)) * (1 - inflation / total),
      monte_carlo_error = sqrt(between / m),
      df_method = paste0(
        "Barnard-Rubin with complete-data df = ", df_rule
      ),
      stringsAsFactors = FALSE
    )
  }
  pooled <- do.call(rbind, Map(pool_one, names(target_names), target_names))
  rownames(pooled) <- NULL
  pooled
}

# Aggregate-only synthetic tests; no participant row or identifier is printed.
run_ipcw_models_self_tests <- function() {
  set.seed(20260818)
  n <- 360L
  ids <- sprintf("S%04d", seq_len(n))
  marker_value <- stats::rnorm(n, 500, 90)
  z <- as.numeric(scale(marker_value))
  covariate <- data.frame(
    ID = ids,
    communityID = sprintf("C%03d", (seq_len(n) - 1L) %% 60L + 1L),
    age_2011 = stats::runif(n, 48, 82),
    sex = factor(sample(c("male", "female"), n, replace = TRUE)),
    education_group = factor(sample(
      c("no_formal", "primary", "middle_or_above"), n, replace = TRUE
    )),
    urban_residence = factor(sample(c("rural", "urban"), n, replace = TRUE)),
    partnered = sample(c(TRUE, FALSE), n, replace = TRUE),
    smoking = factor(sample(c("never", "former", "current"), n,
                            replace = TRUE)),
    alcohol = factor(sample(
      c("never", "former", "less_than_monthly", "more_than_monthly"),
      n, replace = TRUE
    )),
    cesd10 = stats::runif(n, 0, 24),
    adl_any_limitation = stats::runif(n) < 0.25,
    hypertension = stats::runif(n) < 0.35,
    diabetes = stats::runif(n) < 0.14,
    heart_problems = stats::runif(n) < 0.18,
    stroke = stats::runif(n) < 0.08,
    stringsAsFactors = FALSE
  )
  membership <- data.frame(
    ID = ids, marker = "CHG-WC",
    b_continuous_ipcw_source_eligible = TRUE,
    b_continuous_eligible = FALSE,
    stringsAsFactors = FALSE
  )
  exposure <- data.frame(ID = ids, chg_wc_twa = marker_value,
                         stringsAsFactors = FALSE)
  waves <- c(2015L, 2018L, 2020L)
  cognition <- expand.grid(
    ID = ids, wave = waves, KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  id_index <- match(cognition$ID, ids)
  base <- pmin(20, pmax(3, 14 - 0.05 * (covariate$age_2011 - 60) +
                         stats::rnorm(n, 0, 1.3)))
  time <- c(`2015` = 0, `2018` = 3.1, `2020` = 5.2)[
    as.character(cognition$wave)
  ]
  score <- base[id_index] - 0.25 * time + 0.04 * z[id_index] * time +
    stats::rnorm(nrow(cognition), 0, 0.8)
  death18 <- stats::runif(n) < 0.025
  death20 <- death18 | stats::runif(n) < 0.04
  p18 <- stats::plogis(0.9 - 0.35 * z + 0.04 * (base - 13))
  observed18 <- stats::runif(n) < p18 & !death18
  p20 <- stats::plogis(
    0.7 - 0.25 * z + 0.55 * observed18 + 0.03 * (base - 13) +
      0.65 * (!observed18 & seq_len(n) %% 5L == 0L)
  )
  observed20 <- stats::runif(n) < p20 & !death20
  return_index <- seq_len(8L)
  death_index <- 9:16
  unknown_state_index <- 17:24
  death18[return_index] <- FALSE
  death20[return_index] <- FALSE
  observed18[return_index] <- FALSE
  observed20[return_index] <- TRUE
  death18[death_index] <- TRUE
  death20[death_index] <- TRUE
  observed18[death_index] <- FALSE
  observed20[death_index] <- FALSE
  death18[unknown_state_index] <- NA
  death20[unknown_state_index] <- FALSE
  observed18[unknown_state_index] <- FALSE
  observed20[unknown_state_index] <- rep(c(TRUE, FALSE), 4L)
  observed <- rep(TRUE, nrow(cognition))
  observed[cognition$wave == 2018L] <- observed18
  observed[cognition$wave == 2020L] <- observed20
  cognition$protocol_harmonized_cognition <- score
  cognition$protocol_harmonized_cognition[!observed] <- NA_real_
  cognition$protocol_score_available <- observed
  cognition$date_valid <- observed
  cognition$interview_month_index <- c(
    `2015` = 2015 * 12 + 6, `2018` = 2018 * 12 + 7,
    `2020` = 2020 * 12 + 8
  )[as.character(cognition$wave)]
  cognition$interview_month_index[!observed] <- NA_real_
  cognition$cognition_source_any_response <- observed |
    (!observed & id_index %% 3L == 0L)
  cognition$proxy_excluded <- !observed & id_index %% 7L == 0L
  cognition$cognition_source_any_response[
    cognition$wave == 2018L & !observed & id_index %% 11L == 0L
  ] <- NA
  cognition$proxy_excluded[
    cognition$wave == 2018L & !observed & id_index %% 13L == 0L
  ] <- NA
  cognition$process_issue <- !observed
  cognition$process_issue[is.na(cognition$cognition_source_any_response)] <- NA
  tracking <- expand.grid(
    ID = ids, wave = waves, KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  tracking$died <- FALSE
  tracking$died[tracking$wave == 2018L] <- death18
  tracking$died[tracking$wave == 2020L] <- death20
  tracking$interview_year <- tracking$wave
  tracking$interview_month <- 8L
  membership$b_continuous_eligible <- observed18 | observed20
  standardization <- list(
    marker = "CHG-WC", source_column = "chg_wc_twa",
    center = mean(marker_value),
    scale = stats::sd(marker_value), reference_n = n,
    source = "synthetic B4"
  )
  class(standardization) <- c("charls_exposure_standardization", "list")
  prepared <- prepare_b_continuous_ipcw_spine(
    membership, exposure, cognition, tracking, covariate, standardization
  )
  imputation_frame <- prepare_b4_ipcw_imputation_frame(prepared)
  weighted <- estimate_b_continuous_ipcw(prepared)
  split_predictors <- function(x) {
    if (!length(x) || is.na(x) || !nzchar(x)) character() else
      strsplit(x, ";", fixed = TRUE)[[1L]]
  }
  denominator_baseline_expected <- c(
    "exposure_z", "cognition_2015", .iw_locked_covariates
  )
  denominator_2018 <- weighted$model_specification[
    weighted$model_specification$wave == 2018L &
      weighted$model_specification$model == "denominator", , drop = FALSE
  ]
  denominator_2020 <- weighted$model_specification[
    weighted$model_specification$wave == 2020L &
      weighted$model_specification$model == "denominator", , drop = FALSE
  ]
  numerator_models <- weighted$model_specification[
    weighted$model_specification$model == "numerator", , drop = FALSE
  ]
  numerator_qc <- weighted$probability_diagnostics[
    weighted$probability_diagnostics$probability_model == "numerator",
    , drop = FALSE
  ]
  requested_2018 <- split_predictors(
    denominator_2018$requested_predictors
  )
  requested_2020 <- split_predictors(
    denominator_2020$requested_predictors
  )
  used_2020 <- split_predictors(denominator_2020$used_predictors)
  dropped_2020 <- split_predictors(
    denominator_2020$dropped_constant_predictors
  )
  candidate_2020 <- split_predictors(
    denominator_2020$candidate_predictors
  )
  structurally_excluded_2020 <- split_predictors(
    denominator_2020$structurally_excluded_predictors
  )

  intermittent_id <- ids[return_index[5L]]
  intermittent_row <- weighted$analysis_data$ID == intermittent_id &
    weighted$analysis_data$wave == 2020L
  stopifnot(sum(intermittent_row) == 1L)
  visit_specific_return_weight <-
    weighted$analysis_data$ipcw_raw_stabilized[intermittent_row]
  expected_visit_specific_weight <-
    weighted$analysis_data$.iw_numerator_p[intermittent_row] /
    weighted$analysis_data$.iw_denominator_p[intermittent_row]
  forbidden_prior_2018_factor <- 1.994
  forbidden_path_product <- expected_visit_specific_weight *
    forbidden_prior_2018_factor

  changed_history <- prepared
  changed_history_row <- changed_history$spine$ID == intermittent_id &
    changed_history$spine$wave == 2020L
  stopifnot(
    sum(changed_history_row) == 1L,
    is.finite(changed_history$spine$prior_cognition_filled[changed_history_row])
  )
  changed_history$spine$prior_cognition_filled[changed_history_row] <-
    changed_history$spine$prior_cognition_filled[changed_history_row] + 3
  changed_history_weighted <- estimate_b_continuous_ipcw(changed_history)
  changed_history_return_weight <-
    changed_history_weighted$analysis_data$ipcw_raw_stabilized[
      changed_history_weighted$analysis_data$ID == intermittent_id &
        changed_history_weighted$analysis_data$wave == 2020L
    ]

  fit <- fit_ipcw_marginal_gee(weighted)
  pooled <- pool_ipcw_gee_estimand(list(fit, fit))
  aggregate_outputs <- c(
    prepared[c(
      "aggregate_flow", "aggregate_covariate_missingness",
      "aggregate_source_qc", "interface_contract"
    )],
    weighted[c(
      "probability_diagnostics", "weight_diagnostics",
      "wave_weight_diagnostics", "model_specification", "aggregate_flow",
      "structural_history_diagnostics", "estimand_note"
    )],
    fit[c(
      "coefficients", "primary_estimand",
      "participant_cluster_sensitivity_coefficients",
      "participant_cluster_sensitivity_estimand", "fit_diagnostics",
      "cluster_diagnostics",
      "formula_specification", "weight_diagnostics",
      "wave_weight_diagnostics", "probability_diagnostics"
    )]
  )
  aggregate_names <- unlist(lapply(aggregate_outputs, names))
  stopifnot(
    prepared$aggregate_source_qc$B4_source_n == n,
    imputation_frame$aggregate_qc$B4_participants_n == n,
    !imputation_frame$aggregate_qc$future_score_selection_used,
    identical(imputation_frame$impute_columns, .iw_locked_covariates),
    !prepared$aggregate_source_qc$future_score_selection_used_to_define_source,
    all(prepared$aggregate_covariate_missingness$missing_n == 0L),
    sum(prepared$aggregate_flow$known_death_n) > 0L,
    sum(
      prepared$spine$wave == 2020L &
        prepared$spine$cognition_observed &
        prepared$spine$prior_visit_state %in%
          c("known_alive_cognition_unobserved", "unknown_or_lost")
    ) >= length(return_index),
    !any(
      prepared$spine$known_dead_by_visit &
        prepared$spine$cognition_observed
    ),
    all(abs(weighted$wave_weight_diagnostics$final_weight_mean - 1) <
          1e-12),
    nrow(weighted$wave_weight_diagnostics) == 3L,
    all(
      weighted$analysis_data$ipcw_truncated[
        weighted$analysis_data$wave == 2015L
      ] == 1
    ),
    identical(
      weighted$weight_diagnostics$baseline_truncation_policy,
      "baseline fixed at 1; never normalized or truncated"
    ),
    weighted$weight_diagnostics$final_effective_sample_size > 0,
    nrow(weighted$probability_diagnostics) == 4L,
    identical(requested_2018, denominator_baseline_expected),
    identical(
      requested_2020,
      c(
        denominator_baseline_expected,
        .iw_locked_denominator_history_by_wave[["2020"]]
      )
    ),
    identical(
      candidate_2020,
      c(denominator_baseline_expected, .iw_locked_prior_auxiliaries)
    ),
    setequal(c(used_2020, dropped_2020), requested_2020),
    !length(intersect(used_2020, dropped_2020)),
    all(.iw_locked_denominator_history_by_wave[["2020"]] %in%
          requested_2020),
    identical(structurally_excluded_2020, "prior_process_issue"),
    "prior_process_issue" %in% candidate_2020,
    !"prior_process_issue" %in% requested_2020,
    !any(.iw_locked_prior_auxiliaries %in% requested_2018),
    "prior_visit_month_years" %in% dropped_2020,
    all(
      setdiff(
        .iw_locked_denominator_history_by_wave[["2020"]],
        "prior_visit_month_years"
      ) %in% used_2020
    ),
    nrow(weighted$structural_history_diagnostics) == 1L,
    weighted$structural_history_diagnostics$mismatch_n == 0L,
    weighted$structural_history_diagnostics$redundancy_verified,
    identical(
      weighted$structural_history_diagnostics$candidate_predictor,
      "prior_process_issue"
    ),
    denominator_2020$structural_redundancy_verified,
    identical(
      .iw_locked_history_hierarchy$predictor[
        .iw_locked_history_hierarchy$denominator_action ==
          "exclude_exact_structural_redundancy"
      ],
      "prior_process_issue"
    ),
    nrow(numerator_models) == 2L,
    all(numerator_models$formula == ".iw_response ~ 1"),
    all(!nzchar(numerator_models$requested_predictors)),
    all(!nzchar(numerator_models$used_predictors)),
    all(numerator_models$numerator_intercept_only),
    all(abs(numerator_qc$probability_min - numerator_qc$observed_rate) <
          1e-12),
    all(abs(numerator_qc$probability_max - numerator_qc$observed_rate) <
          1e-12),
    all(weighted$model_specification$
          visit_specific_conditional_observation_weight),
    !any(weighted$model_specification$prior_visit_ratio_multiplied),
    identical(
      weighted$weight_contract$weight_time_structure,
      "visit-specific conditional observation weight"
    ),
    !weighted$weight_contract$prior_visit_ratio_multiplied,
    weighted$weight_contract$numerator_intercept_only,
    isTRUE(all.equal(
      visit_specific_return_weight, expected_visit_specific_weight,
      tolerance = 1e-12, check.attributes = FALSE
    )),
    !isTRUE(all.equal(
      visit_specific_return_weight, forbidden_path_product,
      tolerance = 1e-12, check.attributes = FALSE
    )),
    length(changed_history_return_weight) == 1L,
    is.finite(changed_history_return_weight),
    abs(changed_history_return_weight - visit_specific_return_weight) > 1e-10,
    identical(
      as.character(.iw_safe_history_state(
        c(FALSE, TRUE, NA), "synthetic_history_state"
      )),
      c("no", "yes", "unknown")
    ),
    identical(
      as.character(.iw_safe_prior_visit_state_component(c(
        "observed_direct_cognition", "known_alive_cognition_unobserved",
        "unknown_or_lost", NA
      ))),
      c(
        "not_unknown_or_lost", "not_unknown_or_lost",
        "unknown_or_lost", "unknown_state"
      )
    ),
    all(weighted$probability_diagnostics$converged),
    all(weighted$probability_diagnostics$finite_coefficients),
    !any(weighted$probability_diagnostics$separation_detected),
    all(weighted$probability_diagnostics$warnings_n == 0L),
    all(
      weighted$probability_diagnostics$design_rank ==
        weighted$probability_diagnostics$fitted_coefficients_n
    ),
    nrow(fit$primary_estimand) == 1L,
    nrow(fit$participant_cluster_sensitivity_estimand) == 1L,
    fit$primary_estimand$estimand == "exposure_by_actual_time",
    is.finite(fit$primary_estimand$estimate),
    identical(
      fit$primary_estimand$estimate,
      fit$participant_cluster_sensitivity_estimand$estimate
    ),
    fit$primary_estimand$inference_role == "community_primary",
    fit$primary_estimand$cluster_variable == "communityID",
    fit$primary_estimand$cluster_unit == "CHARLS community/PSU",
    fit$primary_estimand$cluster_method ==
      "one-way community-cluster sandwich",
    fit$primary_estimand$clusters_n == 60L,
    fit$primary_estimand$df == 59L,
    fit$participant_cluster_sensitivity_estimand$inference_role ==
      "participant_cluster_sensitivity",
    fit$participant_cluster_sensitivity_estimand$cluster_variable == "ID",
    fit$participant_cluster_sensitivity_estimand$cluster_unit ==
      "participant",
    fit$participant_cluster_sensitivity_estimand$cluster_method ==
      "one-way participant-cluster sandwich",
    fit$participant_cluster_sensitivity_estimand$clusters_n == n,
    fit$participant_cluster_sensitivity_estimand$df == n - 1L,
    nrow(fit$cluster_diagnostics) == 1L,
    fit$cluster_diagnostics$participant_mapping_complete,
    fit$cluster_diagnostics$participant_maps_to_one_community,
    grepl(
      "^[0-9a-f]{64}$",
      fit$cluster_diagnostics$protected_mapping_sha256
    ),
    identical(
      fit$cluster_diagnostics$protected_mapping_sha256,
      fit$analysis_contract$protected_mapping_sha256
    ),
    fit$analysis_contract$version ==
      "ipcw-gee-contract-v4-community-primary",
    fit$analysis_contract$primary_inference_role == "community_primary",
    fit$analysis_contract$primary_cluster_variable == "communityID",
    fit$analysis_contract$primary_cluster_unit == "CHARLS community/PSU",
    fit$analysis_contract$primary_cluster_method ==
      "one-way community-cluster sandwich",
    fit$analysis_contract$primary_df_rule == "G_community - 1",
    fit$analysis_contract$primary_complete_data_df == 59L,
    fit$analysis_contract$sensitivity_inference_role ==
      "participant_cluster_sensitivity",
    fit$analysis_contract$sensitivity_cluster_variable == "ID",
    fit$analysis_contract$sensitivity_cluster_unit == "participant",
    fit$analysis_contract$sensitivity_cluster_method ==
      "one-way participant-cluster sandwich",
    fit$analysis_contract$sensitivity_df_rule == "N_participant - 1",
    fit$analysis_contract$sensitivity_complete_data_df == n - 1L,
    nrow(pooled) == 2L,
    setequal(
      pooled$inference_role,
      c("community_primary", "participant_cluster_sensitivity")
    ),
    all(pooled$imputations_m == 2L),
    pooled$complete_data_clusters_n[
      pooled$inference_role == "community_primary"
    ] == 60L,
    pooled$complete_data_df[
      pooled$inference_role == "community_primary"
    ] == 59L,
    pooled$complete_data_df_rule[
      pooled$inference_role == "community_primary"
    ] == "G_community - 1",
    pooled$df_method[
      pooled$inference_role == "community_primary"
    ] == "Barnard-Rubin with complete-data df = G_community - 1",
    pooled$complete_data_clusters_n[
      pooled$inference_role == "participant_cluster_sensitivity"
    ] == n,
    pooled$complete_data_df[
      pooled$inference_role == "participant_cluster_sensitivity"
    ] == n - 1L,
    pooled$complete_data_df_rule[
      pooled$inference_role == "participant_cluster_sensitivity"
    ] == "N_participant - 1",
    pooled$df_method[
      pooled$inference_role == "participant_cluster_sensitivity"
    ] == "Barnard-Rubin with complete-data df = N_participant - 1",
    length(unique(pooled$estimate)) == 1L,
    !any(grepl("(^|_)ID$|participant_id|household", aggregate_names,
               ignore.case = TRUE))
  )
  leakage_error <- try(
    estimate_b_continuous_ipcw(
      prepared,
      prior_auxiliaries = c(
        .iw_locked_prior_auxiliaries, "prior_future_score"
      )
    ),
    silent = TRUE
  )
  history_numerator_error <- try(
    estimate_b_continuous_ipcw(
      prepared, numerator_predictors = "prior_visit_state"
    ),
    silent = TRUE
  )
  broken_redundancy <- prepared
  stopifnot(isTRUE(
    broken_redundancy$spine$prior_process_issue[changed_history_row]
  ))
  broken_redundancy$spine$prior_process_issue[changed_history_row] <- FALSE
  broken_redundancy_error <- try(
    estimate_b_continuous_ipcw(broken_redundancy), silent = TRUE
  )
  candidate_risk <- prepared$spine[
    prepared$spine$wave == 2020L &
      prepared$spine$cognitive_observation_risk %in% TRUE, , drop = FALSE
  ]
  for (column in c(
    "prior_cognition_missing", "prior_source_any_response",
    "prior_process_issue"
  )) {
    candidate_risk[[column]] <- .iw_safe_history_state(
      candidate_risk[[column]], column
    )
  }
  candidate_risk$.iw_response <- .iw_logical(
    candidate_risk$cognition_observed, "candidate_response"
  )
  structural_alias_error <- try(
    .iw_fit_logit(
      candidate_risk, ".iw_response",
      c(
        "prior_cognition_missing", "prior_source_any_response",
        "prior_process_issue"
      ),
      "synthetic structurally redundant history model"
    ),
    silent = TRUE
  )
  alias_data <- data.frame(
    response = rep(c(FALSE, TRUE), 50L),
    predictor = rep(c(0, 1), 50L),
    duplicate_predictor = rep(c(0, 1), 50L)
  )
  alias_error <- try(
    .iw_fit_logit(
      alias_data, "response", c("predictor", "duplicate_predictor"),
      "synthetic alias model"
    ),
    silent = TRUE
  )
  separation_error <- try(
    .iw_fit_logit(
      alias_data, "response", "predictor", "synthetic separation model"
    ),
    silent = TRUE
  )
  wrong_class <- unclass(standardization)
  wrong_class_error <- try(
    prepare_b_continuous_ipcw_spine(
      membership, exposure, cognition, tracking, covariate, wrong_class
    ),
    silent = TRUE
  )
  wrong_reference <- standardization
  wrong_reference$reference_n <- n - 1L
  wrong_reference_error <- try(
    prepare_b_continuous_ipcw_spine(
      membership, exposure, cognition, tracking, covariate, wrong_reference
    ),
    silent = TRUE
  )
  wrong_source_column <- standardization
  wrong_source_column$source_column <- "chg_cvai_twa"
  wrong_source_column_error <- try(
    prepare_b_continuous_ipcw_spine(
      membership, exposure, cognition, tracking, covariate,
      wrong_source_column
    ),
    silent = TRUE
  )
  wrong_center <- standardization
  wrong_center$center <- wrong_center$center + 1
  wrong_center_error <- try(
    prepare_b_continuous_ipcw_spine(
      membership, exposure, cognition, tracking, covariate, wrong_center
    ),
    silent = TRUE
  )
  future_selected_source_error <- try(
    prepare_b_continuous_ipcw_spine(
      membership, exposure, cognition, tracking, covariate, standardization,
      source_flag = "b_continuous_eligible"
    ),
    silent = TRUE
  )
  bad_date_cognition <- cognition
  observed_2018_id <- ids[which(observed18)[1L]]
  bad_date_row <- bad_date_cognition$ID == observed_2018_id &
    bad_date_cognition$wave == 2018L
  bad_date_cognition$interview_month_index[bad_date_row] <-
    2015 * 12 + 5
  bad_date_error <- try(
    prepare_b_continuous_ipcw_spine(
      membership, exposure, bad_date_cognition, tracking, covariate,
      standardization
    ),
    silent = TRUE
  )
  bad_tracking <- tracking
  bad_tracking_row <- bad_tracking$ID == ids[return_index[1L]] &
    bad_tracking$wave == 2018L
  bad_tracking$interview_year[bad_tracking_row] <- 2014L
  bad_tracking$interview_month[bad_tracking_row] <- 12L
  bad_tracking_error <- try(
    prepare_b_continuous_ipcw_spine(
      membership, exposure, cognition, bad_tracking, covariate,
      standardization
    ),
    silent = TRUE
  )
  postdeath_cognition <- cognition
  death_id <- ids[death_index[1L]]
  postdeath_row <- postdeath_cognition$ID == death_id &
    postdeath_cognition$wave == 2020L
  postdeath_cognition$protocol_harmonized_cognition[postdeath_row] <- 12
  postdeath_cognition$protocol_score_available[postdeath_row] <- TRUE
  postdeath_cognition$date_valid[postdeath_row] <- TRUE
  postdeath_cognition$interview_month_index[postdeath_row] <- 2020 * 12 + 8
  postdeath_error <- try(
    prepare_b_continuous_ipcw_spine(
      membership, exposure, postdeath_cognition, tracking, covariate,
      standardization
    ),
    silent = TRUE
  )
  incompatible_fit <- fit
  incompatible_fit$analysis_contract$marker <- "CHG-CVAI"
  contract_error <- try(
    pool_ipcw_gee_estimand(list(fit, incompatible_fit)), silent = TRUE
  )
  incompatible_design_fit <- fit
  incompatible_design_fit$analysis_contract$gee_design_columns <- c(
    incompatible_design_fit$analysis_contract$gee_design_columns,
    ".synthetic_incompatible_column"
  )
  design_contract_error <- try(
    pool_ipcw_gee_estimand(list(fit, incompatible_design_fit)),
    silent = TRUE
  )
  incompatible_factor_fit <- fit
  incompatible_factor_fit$analysis_contract$factor_levels$sex <- c(
    incompatible_factor_fit$analysis_contract$factor_levels$sex,
    "synthetic_extra_level"
  )
  factor_contract_error <- try(
    pool_ipcw_gee_estimand(list(fit, incompatible_factor_fit)),
    silent = TRUE
  )
  incompatible_weight_fit <- fit
  incompatible_weight_fit$analysis_contract$weight_contract$
    model_specification$formula[1L] <- ".iw_response ~ 1"
  weight_contract_error <- try(
    pool_ipcw_gee_estimand(list(fit, incompatible_weight_fit)),
    silent = TRUE
  )
  incomplete_community <- weighted
  incomplete_community$analysis_data$communityID[1L] <- NA_character_
  incomplete_community_error <- try(
    fit_ipcw_marginal_gee(incomplete_community), silent = TRUE
  )
  inconsistent_community <- weighted
  repeated_participant <- names(which(
    table(as.character(inconsistent_community$analysis_data$ID)) >= 2L
  ))[1L]
  repeated_rows <- which(
    as.character(inconsistent_community$analysis_data$ID) ==
      repeated_participant
  )
  original_community <- as.character(
    inconsistent_community$analysis_data$communityID[repeated_rows[1L]]
  )
  replacement_community <- setdiff(
    unique(as.character(inconsistent_community$analysis_data$communityID)),
    original_community
  )[1L]
  inconsistent_community$analysis_data$communityID[repeated_rows[2L]] <-
    replacement_community
  inconsistent_community_error <- try(
    fit_ipcw_marginal_gee(inconsistent_community), silent = TRUE
  )
  one_community <- weighted
  one_community$analysis_data$communityID <- "single_synthetic_psu"
  one_community_error <- try(
    fit_ipcw_marginal_gee(one_community), silent = TRUE
  )
  incompatible_mapping_fit <- fit
  incompatible_mapping_fit$analysis_contract$protected_mapping_sha256 <-
    paste(rep("0", 64L), collapse = "")
  mapping_contract_error <- try(
    pool_ipcw_gee_estimand(list(fit, incompatible_mapping_fit)),
    silent = TRUE
  )
  alternate_cluster <- weighted
  alternate_cluster$analysis_data$synthetic_cluster <-
    alternate_cluster$analysis_data$communityID
  alternate_cluster_error <- try(
    fit_ipcw_marginal_gee(
      alternate_cluster, community = "synthetic_cluster"
    ),
    silent = TRUE
  )
  incomplete <- covariate
  incomplete$cesd10[1L] <- NA_real_
  incomplete_prepared <- prepare_b_continuous_ipcw_spine(
    membership, exposure, cognition, tracking, incomplete, standardization
  )
  incomplete_error <- try(
    estimate_b_continuous_ipcw(incomplete_prepared), silent = TRUE
  )
  stopifnot(
    inherits(leakage_error, "try-error"),
    inherits(history_numerator_error, "try-error"),
    inherits(broken_redundancy_error, "try-error"),
    inherits(structural_alias_error, "try-error"),
    grepl(
      "redundancy contract changed",
      as.character(broken_redundancy_error), fixed = TRUE
    ),
    grepl(
      "rank-deficient", as.character(structural_alias_error), fixed = TRUE
    ),
    inherits(alias_error, "try-error"),
    inherits(separation_error, "try-error"),
    inherits(wrong_class_error, "try-error"),
    inherits(wrong_reference_error, "try-error"),
    inherits(wrong_source_column_error, "try-error"),
    inherits(wrong_center_error, "try-error"),
    inherits(future_selected_source_error, "try-error"),
    inherits(bad_date_error, "try-error"),
    inherits(bad_tracking_error, "try-error"),
    inherits(postdeath_error, "try-error"),
    inherits(contract_error, "try-error"),
    inherits(design_contract_error, "try-error"),
    inherits(factor_contract_error, "try-error"),
    inherits(weight_contract_error, "try-error"),
    inherits(incomplete_community_error, "try-error"),
    inherits(inconsistent_community_error, "try-error"),
    inherits(one_community_error, "try-error"),
    inherits(mapping_contract_error, "try-error"),
    inherits(alternate_cluster_error, "try-error"),
    grepl(
      "exactly one CHARLS community/PSU",
      as.character(inconsistent_community_error), fixed = TRUE
    ),
    grepl(
      "at least two communities/PSUs",
      as.character(one_community_error), fixed = TRUE
    ),
    grepl(
      "incompatible marker, factor, design, weight, or estimand contracts",
      as.character(mapping_contract_error), fixed = TRUE
    ),
    inherits(incomplete_error, "try-error")
  )
  invisible(TRUE)
}
