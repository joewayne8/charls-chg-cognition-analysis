# Pure follow-up state and competing-event helpers for the 2015 landmark.
#
# This file performs no data I/O and contains no identifier logic. Inputs are
# already harmonized logical impairment and wave-specific alive/death states.
# Death remains a competing event; alive cognitive nonresponse and unknown loss
# remain distinct process states.

.fs_logical <- function(x, name, n = NULL) {
  if (is.factor(x)) {
    stop("`", name, "` must be logical or coded 0/1.", call. = FALSE)
  }
  if (is.logical(x)) {
    output <- x
  } else if (is.numeric(x) || is.integer(x)) {
    invalid <- !is.na(x) & !(x %in% c(0, 1))
    if (any(invalid)) {
      stop("`", name, "` must contain only 0, 1, or NA.", call. = FALSE)
    }
    output <- as.logical(x)
  } else {
    stop("`", name, "` must be logical or coded 0/1.", call. = FALSE)
  }
  if (!is.null(n) && length(output) != n) {
    stop("`", name, "` must have length ", n, ".", call. = FALSE)
  }
  output
}

.fs_logical_matrix <- function(x, n, name) {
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
  values <- .fs_logical(as.vector(x), name)
  output <- matrix(values, nrow = dimensions[1L], ncol = dimensions[2L])
  dimnames(output) <- dimension_names
  output
}

.fs_time_matrix <- function(x, n, visits) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (is.matrix(x)) {
    if (!all(dim(x) == c(n, visits))) {
      stop("`followup_time_years` has incompatible dimensions.", call. = FALSE)
    }
    output <- matrix(
      as.numeric(x), nrow = n, ncol = visits, dimnames = dimnames(x)
    )
  } else {
    values <- as.numeric(x)
    if (length(values) == visits) {
      output <- matrix(rep(values, each = n), nrow = n, ncol = visits)
    } else if (visits == 1L && length(values) == n) {
      output <- matrix(values, nrow = n, ncol = 1L)
    } else {
      stop(
        "`followup_time_years` must be an n-by-visit matrix or a ",
        "visit-length schedule.", call. = FALSE
      )
    }
  }
  if (any(is.infinite(output))) {
    stop("`followup_time_years` cannot contain infinite values.", call. = FALSE)
  }
  output[is.nan(output)] <- NA_real_
  output
}

#' Classify one or more postlandmark wave states.
#'
#' Priority is observed impairment, observed nonimpairment, a valid direct
#' score with an unavailable impairment classification, competing death, alive
#' cognitive nonresponse, then unknown/lost. A direct score/classification and
#' `died = TRUE` at the same wave is an integrity failure.
classify_landmark_followup_state <- function(
    impairment, died, cognition_observed = NULL) {
  impairment <- .fs_logical(impairment, "impairment")
  died <- .fs_logical(died, "died", n = length(impairment))
  if (is.null(cognition_observed)) {
    cognition_observed <- !is.na(impairment)
  } else {
    cognition_observed <- .fs_logical(
      cognition_observed, "cognition_observed", n = length(impairment)
    )
    cognition_observed[is.na(cognition_observed)] <- FALSE
  }
  if (any(!is.na(impairment) & !cognition_observed)) {
    stop(
      "An impairment classification requires an observed direct score.",
      call. = FALSE
    )
  }
  conflict <- cognition_observed & !is.na(died) & died
  if (any(conflict)) {
    stop(
      "A wave cannot contain both an observed direct cognitive score and death.",
      call. = FALSE
    )
  }
  state <- rep("unknown_or_lost", length(impairment))
  state[!cognition_observed & is.na(impairment) &
          !is.na(died) & !died] <-
    "alive_cognition_unobserved"
  state[!cognition_observed & is.na(impairment) &
          !is.na(died) & died] <- "competing_death"
  state[cognition_observed & is.na(impairment)] <-
    "alive_score_observed_outcome_unclassifiable"
  state[!is.na(impairment) & !impairment] <- "observed_nonimpaired"
  state[!is.na(impairment) & impairment] <- "incident_impairment"
  state
}

#' Split the common 2015 landmark spine into continuous and event populations.
#'
#' Baseline impairment is deliberately irrelevant to B-continuous membership.
#' Future cognition is deliberately irrelevant to B-event entry. Keeping this
#' fork in one tested function prevents either selection rule from leaking into
#' the other estimand.
fork_b_landmark_populations <- function(
    common_landmark_eligible,
    has_later_cognition,
    baseline_impairment) {
  common <- .fs_logical(
    common_landmark_eligible, "common_landmark_eligible"
  )
  n <- length(common)
  later <- .fs_logical(has_later_cognition, "has_later_cognition", n = n)
  impairment <- .fs_logical(
    baseline_impairment, "baseline_impairment", n = n
  )
  common_true <- !is.na(common) & common
  continuous <- common_true & !is.na(later) & later
  event_classification_available <- common_true & !is.na(impairment)
  event <- event_classification_available & !impairment
  data.frame(
    common_landmark_eligible = common_true,
    has_later_cognition = later,
    b_continuous_eligible = continuous,
    baseline_impairment = impairment,
    b_event_classification_available = event_classification_available,
    b_event_eligible = event,
    stringsAsFactors = FALSE
  )
}

.fs_empty_process <- function() {
  data.frame(
    participant_row = integer(),
    visit_order = integer(),
    visit_label = character(),
    followup_time_years = numeric(),
    state = character(),
    stringsAsFactors = FALSE
  )
}

.fs_empty_intervals <- function() {
  data.frame(
    participant_row = integer(),
    visit_order = integer(),
    visit_label = character(),
    interval_start_years = numeric(),
    interval_end_years = numeric(),
    state = character(),
    impairment_event = logical(),
    competing_death = logical(),
    stringsAsFactors = FALSE
  )
}

#' Construct the 2015 landmark incident-impairment/competing-death process.
#'
#' The risk set is formed from baseline nonimpaired participants before future
#' cognition is considered. A missing cognitive classification while known
#' alive updates last known alive time but not last confirmed nonimpaired time.
#' Thus, an impairment first observed in 2020 after alive cognitive nonresponse
#' in 2018 has interval (2015, 2020], while a 2020 death after known-alive 2018
#' nonresponse has death interval (2018, 2020].
construct_landmark_competing_followup <- function(
    baseline_impairment,
    followup_impairment,
    died,
    followup_time_years,
    visit_labels = NULL,
    followup_cognition_observed = NULL) {
  baseline <- .fs_logical(baseline_impairment, "baseline_impairment")
  n <- length(baseline)
  if (n < 1L) stop("At least one baseline row is required.", call. = FALSE)
  impairment <- .fs_logical_matrix(
    followup_impairment, n, "followup_impairment"
  )
  death <- .fs_logical_matrix(died, n, "died")
  if (!all(dim(impairment) == dim(death))) {
    stop("`followup_impairment` and `died` must have equal dimensions.",
         call. = FALSE)
  }
  cognition_observed <- if (is.null(followup_cognition_observed)) {
    !is.na(impairment)
  } else {
    .fs_logical_matrix(
      followup_cognition_observed, n, "followup_cognition_observed"
    )
  }
  if (!all(dim(cognition_observed) == dim(impairment))) {
    stop(
      "`followup_cognition_observed` has incompatible dimensions.",
      call. = FALSE
    )
  }
  visits <- ncol(impairment)
  times <- .fs_time_matrix(followup_time_years, n, visits)
  if (is.null(visit_labels)) {
    visit_labels <- colnames(impairment)
    if (is.null(visit_labels)) visit_labels <- paste0("visit_", seq_len(visits))
  }
  visit_labels <- as.character(visit_labels)
  if (length(visit_labels) != visits || anyNA(visit_labels) ||
      any(trimws(visit_labels) == "") || anyDuplicated(visit_labels)) {
    stop("`visit_labels` must uniquely label every follow-up visit.",
         call. = FALSE)
  }

  state <- matrix(
    classify_landmark_followup_state(
      as.vector(impairment), as.vector(death),
      as.vector(cognition_observed)
    ),
    nrow = n,
    ncol = visits,
    dimnames = dimnames(impairment)
  )
  known_state <- state != "unknown_or_lost"
  if (any(known_state & is.na(times))) {
    stop("Every known follow-up state requires a follow-up time.",
         call. = FALSE)
  }
  if (any(!is.na(times) & times <= 0)) {
    stop("Follow-up times must be positive years from the landmark.",
         call. = FALSE)
  }
  for (i in seq_len(n)) {
    observed_time <- times[i, !is.na(times[i, ])]
    if (length(observed_time) > 1L && any(diff(observed_time) <= 0)) {
      stop("Follow-up times must increase in visit order within each row.",
           call. = FALSE)
    }
    death_visit <- which(state[i, ] == "competing_death")
    if (length(death_visit)) {
      first_death <- death_visit[1L]
      if (first_death < visits) {
        later_known_alive_or_score <- state[i, (first_death + 1L):visits] %in%
          c(
            "alive_cognition_unobserved", "observed_nonimpaired",
            "alive_score_observed_outcome_unclassifiable",
            "incident_impairment"
          )
        if (any(later_known_alive_or_score)) {
          stop("A known-alive or cognitive state cannot occur after death.",
               call. = FALSE)
        }
      }
    }
  }

  risk_set <- rep(NA, n)
  risk_set[!is.na(baseline)] <- !baseline[!is.na(baseline)]
  participant <- data.frame(
    participant_row = seq_len(n),
    baseline_research_defined_cognitive_impairment = baseline,
    incident_impairment_risk_set = risk_set,
    terminal_state = rep(NA_character_, n),
    terminal_visit = rep(NA_character_, n),
    terminal_interval_start_years = rep(NA_real_, n),
    terminal_interval_end_years = rep(NA_real_, n),
    last_confirmed_nonimpaired_time_years = rep(NA_real_, n),
    last_known_alive_time_years = rep(NA_real_, n),
    final_followup_status = rep(NA_character_, n),
    stringsAsFactors = FALSE
  )
  process_rows <- list()
  interval_rows <- list()
  process_n <- 0L
  interval_n <- 0L

  for (i in seq_len(n)) {
    if (is.na(baseline[i])) {
      participant$final_followup_status[i] <- "unknown_landmark_status"
      next
    }
    if (baseline[i]) {
      participant$final_followup_status[i] <- "prevalent_at_landmark"
      next
    }
    last_nonimpaired <- 0
    last_alive <- 0
    participant$last_confirmed_nonimpaired_time_years[i] <- 0
    participant$last_known_alive_time_years[i] <- 0
    any_known_followup <- FALSE
    terminal <- FALSE

    for (j in seq_len(visits)) {
      current_state <- state[i, j]
      if (current_state == "unknown_or_lost") next
      current_time <- times[i, j]
      any_known_followup <- TRUE
      process_n <- process_n + 1L
      process_rows[[process_n]] <- data.frame(
        participant_row = i,
        visit_order = j,
        visit_label = visit_labels[j],
        followup_time_years = current_time,
        state = current_state,
        stringsAsFactors = FALSE
      )

      if (current_state == "alive_cognition_unobserved") {
        last_alive <- current_time
        participant$last_known_alive_time_years[i] <- current_time
        participant$final_followup_status[i] <-
          "alive_cognition_unobserved_at_last_known_visit"
        next
      }

      if (current_state ==
          "alive_score_observed_outcome_unclassifiable") {
        last_alive <- current_time
        participant$last_known_alive_time_years[i] <- current_time
        participant$final_followup_status[i] <- paste0(
          "alive_score_observed_outcome_unclassifiable_",
          "at_last_known_visit"
        )
        next
      }

      if (current_state == "observed_nonimpaired") {
        interval_n <- interval_n + 1L
        interval_rows[[interval_n]] <- data.frame(
          participant_row = i,
          visit_order = j,
          visit_label = visit_labels[j],
          interval_start_years = last_nonimpaired,
          interval_end_years = current_time,
          state = current_state,
          impairment_event = FALSE,
          competing_death = FALSE,
          stringsAsFactors = FALSE
        )
        last_nonimpaired <- current_time
        last_alive <- current_time
        participant$last_confirmed_nonimpaired_time_years[i] <- current_time
        participant$last_known_alive_time_years[i] <- current_time
        participant$final_followup_status[i] <-
          "event_free_at_last_observed_cognition"
        next
      }

      if (current_state == "incident_impairment") {
        interval_n <- interval_n + 1L
        interval_rows[[interval_n]] <- data.frame(
          participant_row = i,
          visit_order = j,
          visit_label = visit_labels[j],
          interval_start_years = last_nonimpaired,
          interval_end_years = current_time,
          state = current_state,
          impairment_event = TRUE,
          competing_death = FALSE,
          stringsAsFactors = FALSE
        )
        participant$terminal_state[i] <- current_state
        participant$terminal_visit[i] <- visit_labels[j]
        participant$terminal_interval_start_years[i] <- last_nonimpaired
        participant$terminal_interval_end_years[i] <- current_time
        participant$last_known_alive_time_years[i] <- current_time
        participant$final_followup_status[i] <- "incident_impairment"
        terminal <- TRUE
        break
      }

      if (current_state == "competing_death") {
        interval_n <- interval_n + 1L
        interval_rows[[interval_n]] <- data.frame(
          participant_row = i,
          visit_order = j,
          visit_label = visit_labels[j],
          interval_start_years = last_alive,
          interval_end_years = current_time,
          state = current_state,
          impairment_event = FALSE,
          competing_death = TRUE,
          stringsAsFactors = FALSE
        )
        participant$terminal_state[i] <- current_state
        participant$terminal_visit[i] <- visit_labels[j]
        participant$terminal_interval_start_years[i] <- last_alive
        participant$terminal_interval_end_years[i] <- current_time
        participant$final_followup_status[i] <- "competing_death"
        terminal <- TRUE
        break
      }
    }
    if (!terminal && !any_known_followup) {
      participant$final_followup_status[i] <- "unknown_or_lost_after_landmark"
    }
  }

  process_wave <- if (length(process_rows)) {
    output <- do.call(rbind, process_rows)
    rownames(output) <- NULL
    output
  } else {
    .fs_empty_process()
  }
  analysis_intervals <- if (length(interval_rows)) {
    output <- do.call(rbind, interval_rows)
    rownames(output) <- NULL
    output
  } else {
    .fs_empty_intervals()
  }
  output <- list(
    participant = participant,
    process_wave = process_wave,
    analysis_intervals = analysis_intervals
  )
  class(output) <- c("charls_landmark_competing_followup", "list")
  output
}

run_followup_states_self_tests <- function() {
  state <- classify_landmark_followup_state(
    c(TRUE, FALSE, NA, NA, NA),
    c(FALSE, FALSE, TRUE, FALSE, NA)
  )
  stopifnot(identical(
    state,
    c(
      "incident_impairment", "observed_nonimpaired", "competing_death",
      "alive_cognition_unobserved", "unknown_or_lost"
    )
  ))
  unclassifiable <- classify_landmark_followup_state(
    NA, FALSE, cognition_observed = TRUE
  )
  impossible_classification <- try(
    classify_landmark_followup_state(
      TRUE, FALSE, cognition_observed = FALSE
    ),
    silent = TRUE
  )
  stopifnot(
    identical(
      unclassifiable,
      "alive_score_observed_outcome_unclassifiable"
    ),
    inherits(impossible_classification, "try-error")
  )

  fork <- fork_b_landmark_populations(
    common_landmark_eligible = c(TRUE, TRUE, TRUE, TRUE, FALSE),
    has_later_cognition = c(TRUE, TRUE, FALSE, FALSE, TRUE),
    baseline_impairment = c(TRUE, FALSE, FALSE, NA, FALSE)
  )
  stopifnot(
    identical(fork$b_continuous_eligible, c(TRUE, TRUE, FALSE, FALSE, FALSE)),
    identical(fork$b_event_eligible, c(FALSE, TRUE, TRUE, FALSE, FALSE)),
    fork$b_continuous_eligible[1L] && fork$baseline_impairment[1L],
    fork$b_event_eligible[3L] && !fork$has_later_cognition[3L]
  )

  baseline <- c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, NA)
  impairment <- matrix(c(
    FALSE, FALSE,
    FALSE, FALSE,
    TRUE, NA,
    NA, TRUE,
    NA, NA,
    NA, NA,
    NA, NA,
    FALSE, FALSE
  ), nrow = 8L, byrow = TRUE)
  died <- matrix(c(
    FALSE, FALSE,
    FALSE, FALSE,
    FALSE, NA,
    FALSE, FALSE,
    FALSE, TRUE,
    NA, TRUE,
    NA, NA,
    FALSE, FALSE
  ), nrow = 8L, byrow = TRUE)
  built <- construct_landmark_competing_followup(
    baseline,
    impairment,
    died,
    c(3, 5),
    c("2018", "2020")
  )
  participant <- built$participant
  stopifnot(
    identical(
      participant$incident_impairment_risk_set,
      c(FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, NA)
    ),
    participant$final_followup_status[1L] == "prevalent_at_landmark",
    participant$final_followup_status[2L] ==
      "event_free_at_last_observed_cognition",
    participant$terminal_state[3L] == "incident_impairment",
    participant$terminal_interval_start_years[3L] == 0,
    participant$terminal_interval_end_years[3L] == 3,
    participant$terminal_state[4L] == "incident_impairment",
    participant$terminal_interval_start_years[4L] == 0,
    participant$terminal_interval_end_years[4L] == 5,
    participant$terminal_state[5L] == "competing_death",
    participant$terminal_interval_start_years[5L] == 3,
    participant$terminal_interval_end_years[5L] == 5,
    participant$terminal_state[6L] == "competing_death",
    participant$terminal_interval_start_years[6L] == 0,
    participant$terminal_interval_end_years[6L] == 5,
    participant$final_followup_status[7L] == "unknown_or_lost_after_landmark",
    participant$final_followup_status[8L] == "unknown_landmark_status"
  )
  row4 <- built$analysis_intervals[
    built$analysis_intervals$participant_row == 4L, , drop = FALSE
  ]
  stopifnot(
    nrow(row4) == 1L,
    row4$visit_label == "2020",
    row4$interval_start_years == 0,
    row4$impairment_event
  )

  conflict <- try(
    classify_landmark_followup_state(TRUE, TRUE), silent = TRUE
  )
  after_death <- try(
    construct_landmark_competing_followup(
      FALSE,
      matrix(c(NA, FALSE), nrow = 1L),
      matrix(c(TRUE, FALSE), nrow = 1L),
      c(3, 5)
    ),
    silent = TRUE
  )
  missing_time <- try(
    construct_landmark_competing_followup(
      FALSE, matrix(TRUE, nrow = 1L), matrix(FALSE, nrow = 1L), NA_real_
    ),
    silent = TRUE
  )
  stopifnot(
    inherits(conflict, "try-error"),
    inherits(after_death, "try-error"),
    inherits(missing_time, "try-error")
  )
  invisible(TRUE)
}
