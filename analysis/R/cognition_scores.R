# Pure CHARLS cognition-scoring functions. This file performs no data I/O.
#
# Protocol-harmonized primary score (0-21):
#   first immediate recall + mental intactness
#   mental intactness = orientation + serial 7s + figure drawing      [0-11]
#
# Conventional/sensitivity score (0-21):
#   episodic memory = (first immediate recall + delayed recall) / 2   [0-10]
#   global cognition = episodic memory + mental intactness             [0-21]
# Delayed recall followed one learning exposure in 2011/2015, selectively
# repeated exposure in 2013, and three planned learning trials in 2018/2020.
# It is therefore not used in the protocol-harmonized primary score.
#
# Missing, refused, don't-know, incapable, and not-assessed responses are
# propagated as NA rather than scored as incorrect. Scores therefore require
# complete component information unless explicitly stated otherwise.

.require_columns <- function(data, columns) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data.frame or data.frame subclass.", call. = FALSE)
  }
  if (anyDuplicated(names(data))) {
    stop("`data` must have unique column names.", call. = FALSE)
  }
  missing_columns <- setdiff(columns, names(data))
  if (length(missing_columns)) {
    stop(
      "Missing required columns: ", paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.as_code_vector <- function(x, variable) {
  if (is.logical(x)) {
    return(as.numeric(x))
  }
  if (is.numeric(x) || is.integer(x)) {
    return(as.numeric(x))
  }

  text <- trimws(as.character(x))
  text_missing <- is.na(text) | text == "" |
    grepl("^\\.[a-z]?$", tolower(text)) |
    tolower(text) %in% c("na", "nan", "missing")
  value <- suppressWarnings(as.numeric(text))

  # Also accept labelled-factor text such as "1 Correct" or "12 Refused".
  labelled <- is.na(value) & !text_missing &
    grepl("^[+-]?[0-9]+(?:\\.[0-9]+)?(?:\\s|$)", text, perl = TRUE)
  if (any(labelled)) {
    leading_number <- sub(
      "^([+-]?[0-9]+(?:\\.[0-9]+)?).*$", "\\1", text[labelled],
      perl = TRUE
    )
    value[labelled] <- suppressWarnings(as.numeric(leading_number))
  }

  if (any(!text_missing & is.na(value))) {
    stop(
      "Column `", variable,
      "` contains non-numeric values that cannot be interpreted as CHARLS codes.",
      call. = FALSE
    )
  }
  value[text_missing] <- NA_real_
  value
}

.code_matrix <- function(data, columns) {
  .require_columns(data, columns)
  if (!length(columns)) {
    return(matrix(numeric(), nrow = nrow(data), ncol = 0L))
  }
  output <- vapply(
    columns,
    function(column) .as_code_vector(data[[column]], column),
    numeric(nrow(data))
  )
  if (!is.matrix(output)) {
    output <- matrix(output, ncol = length(columns))
  }
  dimnames(output) <- list(NULL, columns)
  output
}

.matrix_in <- function(x, table) {
  answer <- x %in% table
  dim(answer) <- dim(x)
  dimnames(answer) <- dimnames(x)
  answer
}

.row_any <- function(x) {
  if (!ncol(x)) {
    return(rep(FALSE, nrow(x)))
  }
  rowSums(x, na.rm = TRUE) > 0L
}

.strict_row_sum <- function(x) {
  if (!is.matrix(x)) {
    x <- as.matrix(x)
  }
  answer <- rowSums(x)
  answer[rowSums(is.na(x)) > 0L] <- NA_real_
  answer
}

.strict_row_mean <- function(x) {
  if (!is.matrix(x)) {
    x <- as.matrix(x)
  }
  answer <- rowMeans(x)
  answer[rowSums(is.na(x)) > 0L] <- NA_real_
  answer
}

# Score a ten-word CAPI multi-select item.
#
# `option_code` is the CHARLS export convention: word column j is 0/NA when
# unselected and j when selected. `response_slots` is provided for data that
# were reshaped into slots containing arbitrary word codes 1-10; duplicated
# codes are counted once. Sentinel options are 11=None, 12=Refused, and, where
# present, 13=Could not understand/incapable.
.score_word_recall <- function(
    data,
    word_columns,
    none_column,
    refusal_column = character(),
    incapable_column = character(),
    disqualifying_columns = character(),
    required_yes_columns = character(),
    required_yes_or_blank_columns = character(),
    encoding = c("option_code", "response_slots")) {
  encoding <- match.arg(encoding)
  if (length(word_columns) != 10L) {
    stop("Exactly ten word columns are required.", call. = FALSE)
  }
  if (length(none_column) != 1L || length(refusal_column) > 1L) {
    stop(
      "Exactly one None column and at most one Refused column are required.",
      call. = FALSE
    )
  }
  if (length(incapable_column) > 1L) {
    stop("At most one incapable column may be supplied.", call. = FALSE)
  }

  word <- .code_matrix(data, word_columns)
  none <- .code_matrix(data, none_column)
  refused <- .code_matrix(data, refusal_column)
  incapable <- .code_matrix(data, incapable_column)
  disqualifying <- .code_matrix(data, disqualifying_columns)
  required_yes <- .code_matrix(data, required_yes_columns)
  required_yes_or_blank <- .code_matrix(data, required_yes_or_blank_columns)
  n <- nrow(data)

  if (encoding == "option_code") {
    expected <- matrix(rep(seq_len(10L), each = n), nrow = n, ncol = 10L)
    selected <- !is.na(word) & word == expected
    valid_word <- is.na(word) | word == 0 | word == expected
    recalled <- rowSums(selected)
  } else {
    valid_word <- is.na(word) | word == 0 | .matrix_in(word, seq_len(10L))
    recalled <- vapply(
      seq_len(n),
      function(i) {
        values <- word[i, !is.na(word[i, ]) & word[i, ] %in% seq_len(10L)]
        length(unique(values))
      },
      numeric(1L)
    )
  }

  valid_none <- is.na(none) | none == 0 | none == 11
  valid_refused <- is.na(refused) | refused == 0 | refused == 12
  valid_incapable <- !ncol(incapable) |
    (is.na(incapable) | incapable == 0 | incapable == 13)

  invalid <- .row_any(!valid_word) |
    .row_any(!valid_none) |
    .row_any(!valid_refused) |
    .row_any(!valid_incapable)
  none_selected <- .row_any(none == 11)
  refusal_selected <- .row_any(refused == 12)
  incapable_selected <- .row_any(incapable == 13)
  reason_selected <- .row_any(!is.na(disqualifying) & disqualifying != 0)
  required_yes_failed <- .row_any(is.na(required_yes) | required_yes != 1)
  required_yes_or_blank_failed <- .row_any(
    !is.na(required_yes_or_blank) & required_yes_or_blank != 1
  )

  response_fields <- cbind(word, none, refused, incapable)
  no_response_metadata <- rowSums(!is.na(response_fields)) == 0L
  contradiction <- none_selected & recalled > 0

  recalled[
    invalid | refusal_selected | incapable_selected | reason_selected |
      required_yes_failed | required_yes_or_blank_failed |
      no_response_metadata | contradiction
  ] <- NA_real_
  recalled
}

.score_coded_items <- function(
    data, columns, correct_code, incorrect_codes, missing_codes) {
  values <- .code_matrix(data, columns)
  missing <- is.na(values) | .matrix_in(values, missing_codes)
  valid <- missing | values == correct_code | .matrix_in(values, incorrect_codes)
  score <- rowSums(values == correct_code, na.rm = TRUE)
  score[.row_any(missing) | .row_any(!valid)] <- NA_real_
  score
}

# Score the 2011/2013/2015 orientation block. The date fields are expanded
# multiple-choice options: dc001s1/s2/s3 are correct when coded 1/2/3,
# respectively. An unselected option (0 or NA) contributes zero; an entirely
# empty date block is treated as zero only when day and season were administered.
.score_legacy_orientation <- function(data) {
  date_columns <- paste0("dc001s", 1:3)
  date <- .code_matrix(data, date_columns)
  expected <- matrix(
    rep(1:3, each = nrow(data)), nrow = nrow(data), ncol = 3L
  )
  nonresponse_codes <- c(97, 98, 997, 999)
  explicit_nonresponse <- .row_any(.matrix_in(date, nonresponse_codes))
  unselected <- is.na(date) | date == 0
  valid <- unselected | date == expected | .matrix_in(date, nonresponse_codes)
  date_score <- rowSums(!is.na(date) & date == expected)

  day_season <- .score_coded_items(
    data, c("dc002", "dc003"),
    correct_code = 1, incorrect_codes = 2,
    missing_codes = nonresponse_codes
  )
  date_entirely_empty <- rowSums(!is.na(date)) == 0L
  date_score[
    .row_any(!valid) | explicit_nonresponse |
      (date_entirely_empty & is.na(day_season))
  ] <- NA_real_
  .strict_row_sum(cbind(date_score, day_season))
}

.add_unavailable_proxy_flag <- function(scores) {
  scores$proxy_excluded <- rep(NA, nrow(scores))
  scores
}

# Explicit proxy codes are required when a wave supplies a module-level flag.
# `missing_means_no` is used only for a documented routing field whose blank
# state denotes a direct interview; unrecognised nonmissing codes remain NA.
.apply_proxy_exclusion <- function(
    scores, data, column, yes_code, no_code, missing_means_no = FALSE) {
  proxy <- .code_matrix(data, column)[, 1L]
  explicit_yes <- !is.na(proxy) & proxy %in% yes_code
  explicit_no <- proxy %in% no_code
  routed_no <- is.na(proxy) & isTRUE(missing_means_no)
  proxy_excluded <- ifelse(
    explicit_yes, TRUE,
    ifelse(explicit_no | routed_no, FALSE, NA)
  )
  mask <- is.na(proxy_excluded) | proxy_excluded
  score_columns <- names(scores)
  scores[mask, score_columns] <- NA_real_
  scores$proxy_excluded <- proxy_excluded
  scores
}

.score_serial_7 <- function(
    data,
    answer_columns,
    status_columns = character(),
    status_ok_codes = 1,
    status_nonresponse_codes = c(97, 98, 997, 999),
    answer_nonresponse_codes = c(997, 999),
    expected = c(93, 86, 79, 72, 65)) {
  if (length(answer_columns) != 5L || length(expected) != 5L) {
    stop("Serial-7 scoring requires five answers and five expected values.", call. = FALSE)
  }
  answer <- .code_matrix(data, answer_columns)
  status <- .code_matrix(data, status_columns)

  answer_missing <- is.na(answer) | .matrix_in(answer, answer_nonresponse_codes)
  invalid_status <- if (!ncol(status)) {
    rep(FALSE, nrow(data))
  } else {
    .row_any(
      !is.na(status) &
        !.matrix_in(status, c(status_ok_codes, status_nonresponse_codes))
    )
  }
  status_nonresponse <- .row_any(.matrix_in(status, status_nonresponse_codes))

  expected_matrix <- matrix(
    rep(expected, each = nrow(data)), nrow = nrow(data), ncol = 5L
  )
  score <- rowSums(answer == expected_matrix, na.rm = TRUE)
  score[.row_any(answer_missing) | invalid_status | status_nonresponse] <- NA_real_
  score
}

.assemble_cognition <- function(
    immediate_recall, delayed_recall, orientation, serial_7, drawing) {
  episodic_memory <- .strict_row_mean(cbind(immediate_recall, delayed_recall))
  mental_intactness <- .strict_row_sum(cbind(orientation, serial_7, drawing))
  protocol_harmonized_cognition <- .strict_row_sum(
    cbind(immediate_recall, mental_intactness)
  )
  global_cognition <- .strict_row_sum(cbind(episodic_memory, mental_intactness))

  data.frame(
    immediate_recall = immediate_recall,
    delayed_recall = delayed_recall,
    episodic_memory = episodic_memory,
    orientation = orientation,
    serial_7 = serial_7,
    drawing = drawing,
    mental_intactness = mental_intactness,
    protocol_harmonized_cognition = protocol_harmonized_cognition,
    global_cognition = global_cognition,
    check.names = FALSE
  )
}

#' Score the harmonized 2011 CHARLS cognition battery.
#'
#' The released recall blocks end at s11=None and have no separate refusal
#' field. Therefore s11=11 is a valid zero, whereas a wholly empty block is NA.
#' Explicit proxy interviews (`proxy=1`) are masked from every score.
score_charls_cognition_2011 <- function(
    data, multiselect_encoding = c("option_code", "response_slots")) {
  multiselect_encoding <- match.arg(multiselect_encoding)
  immediate <- .score_word_recall(
    data,
    paste0("dc006s", 1:10), "dc006s11",
    encoding = multiselect_encoding
  )
  delayed <- .score_word_recall(
    data,
    paste0("dc027s", 1:10), "dc027s11",
    encoding = multiselect_encoding
  )
  orientation <- .score_legacy_orientation(data)
  serial_7 <- .score_serial_7(data, paste0("dc0", 19:23))
  drawing <- .score_coded_items(
    data, "dc025", correct_code = 1, incorrect_codes = c(0, 2),
    missing_codes = c(3, 97, 98, 997, 999)
  )
  scores <- .assemble_cognition(
    immediate, delayed, orientation, serial_7, drawing
  )
  .apply_proxy_exclusion(scores, data, "proxy", yes_code = 1, no_code = 0)
}

#' Score the harmonized 2013 CHARLS cognition battery.
#'
#' The primary score uses the first learning trial (`dc006_1_*`). Recall blocks
#' end at s11=None; no distinct refusal field exists in the released metadata.
score_charls_cognition_2013 <- function(
    data, multiselect_encoding = c("option_code", "response_slots")) {
  multiselect_encoding <- match.arg(multiselect_encoding)
  immediate <- .score_word_recall(
    data,
    paste0("dc006_1_s", 1:10), "dc006_1_s11",
    encoding = multiselect_encoding
  )
  delayed <- .score_word_recall(
    data,
    paste0("dc027s", 1:10), "dc027s11",
    encoding = multiselect_encoding
  )
  orientation <- .score_legacy_orientation(data)
  serial_7 <- .score_serial_7(data, paste0("dc0", 19:23))
  drawing <- .score_coded_items(
    data, "dc025", correct_code = 1, incorrect_codes = 2,
    missing_codes = c(3, 97, 98, 997, 999)
  )
  scores <- .assemble_cognition(
    immediate, delayed, orientation, serial_7, drawing
  )
  .add_unavailable_proxy_flag(scores)
}

#' Score the harmonized 2015 CHARLS cognition battery.
#'
#' The date options use column-specific correct codes 1/2/3. Explicit proxy
#' interviews (`proxy=1`) are masked from every cognition score.
score_charls_cognition_2015 <- function(
    data, multiselect_encoding = c("option_code", "response_slots")) {
  multiselect_encoding <- match.arg(multiselect_encoding)
  immediate <- .score_word_recall(
    data,
    paste0("dc006s", 1:10), "dc006s11", "dc006s12",
    encoding = multiselect_encoding
  )
  delayed <- .score_word_recall(
    data,
    paste0("dc027s", 1:10), "dc027s11", "dc027s12",
    encoding = multiselect_encoding
  )
  orientation <- .score_legacy_orientation(data)
  serial_7 <- .score_serial_7(data, paste0("dc0", 19:23))
  drawing <- .score_coded_items(
    data, "dc025", correct_code = 1, incorrect_codes = c(0, 2, 5),
    missing_codes = c(3, 97, 98, 997, 999)
  )
  scores <- .assemble_cognition(
    immediate, delayed, orientation, serial_7, drawing
  )
  # The released 2015 records use 0=No and 1=Yes, despite an attached value
  # label that also lists 2=No. The aggregate pre-model encoding audit found
  # only 0/1, so the observed release coding controls implementation.
  .apply_proxy_exclusion(scores, data, "proxy", yes_code = 1, no_code = 0)
}

#' Score the harmonized 2018 CHARLS cognition battery.
#'
#' The primary score uses only the first ten-word learning trial (`dc028_w4_*`).
#' `dc015_w4_*` is the separate Ball/Flag/Tree task and is intentionally unused.
score_charls_cognition_2018 <- function(
    data, multiselect_encoding = c("option_code", "response_slots")) {
  multiselect_encoding <- match.arg(multiselect_encoding)
  immediate <- .score_word_recall(
    data,
    paste0("dc028_w4_s", 1:10), "dc028_w4_s11", "dc028_w4_s12",
    disqualifying_columns = "dc028_w4_1",
    encoding = multiselect_encoding
  )
  delayed <- .score_word_recall(
    data,
    paste0("dc047_w4_s", 1:10), "dc047_w4_s11", "dc047_w4_s12",
    disqualifying_columns = "dc028_w4_1",
    encoding = multiselect_encoding
  )
  orientation <- .score_coded_items(
    data,
    c("dc001_w4", "dc002_w4", "dc003_w4", "dc005_w4", "dc006_w4"),
    correct_code = 1, incorrect_codes = 5,
    missing_codes = c(97, 98, 997, 999)
  )
  serial_7 <- .score_serial_7(
    data,
    paste0("dc014_w4_", 1:5, "_1"),
    status_columns = paste0("dc014_w4_", 1:5),
    status_nonresponse_codes = c(97, 98, 997, 999)
  )
  drawing <- .score_coded_items(
    data, "dc024_w4", correct_code = 1, incorrect_codes = 5,
    missing_codes = c(97, 98, 997, 999)
  )
  scores <- .assemble_cognition(
    immediate, delayed, orientation, serial_7, drawing
  )
  # The release has no explicit cognition-module proxy flag; do not infer one.
  .add_unavailable_proxy_flag(scores)
}

#' Score the harmonized 2020 CHARLS cognition battery.
#'
#' The primary score uses only the first ten-word learning trial (`dc012_*`).
score_charls_cognition_2020 <- function(
    data, multiselect_encoding = c("option_code", "response_slots")) {
  multiselect_encoding <- match.arg(multiselect_encoding)
  refusal_reasons <- paste0("dc011_s", 1:5)
  immediate <- .score_word_recall(
    data,
    paste0("dc012_s", 1:10), "dc012_s11", "dc012_s12",
    incapable_column = "dc012_s13",
    disqualifying_columns = refusal_reasons,
    required_yes_columns = "dc010_1",
    encoding = multiselect_encoding
  )
  delayed <- .score_word_recall(
    data,
    paste0("dc028_s", 1:10), "dc028_s11", "dc028_s12",
    disqualifying_columns = refusal_reasons,
    encoding = multiselect_encoding
  )
  orientation <- .score_coded_items(
    data, paste0("dc00", 1:5),
    correct_code = 1, incorrect_codes = 2,
    missing_codes = c(97, 98, 997, 999)
  )
  serial_7 <- .score_serial_7(
    data,
    paste0("dc007_", 1:5, "_1"),
    status_columns = paste0("dc007_", 1:5),
    status_nonresponse_codes = c(97, 98, 997, 999)
  )
  drawing <- .score_coded_items(
    data, "dc009", correct_code = 1, incorrect_codes = 2,
    missing_codes = c(3, 97, 98, 997, 999)
  )
  scores <- .assemble_cognition(
    immediate, delayed, orientation, serial_7, drawing
  )
  # This module-routing field is 1 for a proxy interview, occasionally 2 for
  # an explicit direct interview, and structurally blank for most direct
  # interviews. Cognitive item administration supplies the direct-test check.
  .apply_proxy_exclusion(
    scores, data, "proxy_5", yes_code = 1, no_code = 2,
    missing_means_no = TRUE
  )
}

#' Dispatch cognition scoring by CHARLS wave.
score_charls_cognition <- function(
    data, wave = c("2011", "2013", "2015", "2018", "2020"),
    multiselect_encoding = c("option_code", "response_slots")) {
  wave <- match.arg(
    as.character(wave), c("2011", "2013", "2015", "2018", "2020")
  )
  multiselect_encoding <- match.arg(multiselect_encoding)
  switch(
    wave,
    `2011` = score_charls_cognition_2011(data, multiselect_encoding),
    `2013` = score_charls_cognition_2013(data, multiselect_encoding),
    `2015` = score_charls_cognition_2015(data, multiselect_encoding),
    `2018` = score_charls_cognition_2018(data, multiselect_encoding),
    `2020` = score_charls_cognition_2020(data, multiselect_encoding)
  )
}

.score_learning_trials <- function(data, wave, encoding) {
  understand_or_blank_columns <- rep(list(character()), 3L)
  if (wave == "2013") {
    prefixes <- c("dc006_1_s", "dc006_2_s", "dc006_3_s")
    refusal_columns <- rep(list(character()), 3L)
    reason_columns <- character()
    understand_columns <- rep(list(character()), 3L)
    incapable_columns <- rep(list(character()), 3L)
  } else if (wave == "2018") {
    prefixes <- c("dc028_w4_s", "dc029_w4_s", "dc030_w4_s")
    refusal_columns <- lapply(prefixes, function(prefix) paste0(prefix, 12))
    reason_columns <- "dc028_w4_1"
    understand_columns <- rep(list(character()), 3L)
    incapable_columns <- rep(list(character()), 3L)
  } else {
    prefixes <- c("dc012_s", "dc013_s", "dc014_s")
    refusal_columns <- lapply(prefixes, function(prefix) paste0(prefix, 12))
    reason_columns <- paste0("dc011_s", 1:5)
    understand_columns <- list("dc010_1", character(), character())
    understand_or_blank_columns <- list(character(), "dc010_2", "dc010_3")
    incapable_columns <- list("dc012_s13", character(), character())
  }

  scores <- lapply(seq_len(3L), function(trial) {
    .score_word_recall(
      data,
      paste0(prefixes[trial], 1:10),
      paste0(prefixes[trial], 11),
      refusal_columns[[trial]],
      incapable_column = incapable_columns[[trial]],
      disqualifying_columns = reason_columns,
      required_yes_columns = understand_columns[[trial]],
      required_yes_or_blank_columns = understand_or_blank_columns[[trial]],
      encoding = encoding
    )
  })
  output <- do.call(cbind, scores)
  colnames(output) <- paste0("immediate_trial", 1:3)
  output
}

#' Sensitivity scores using all three 2013/2018/2020 word-learning trials.
#'
#' `min_complete_trials=3` is the prespecified strict analysis. Lower values
#' permit a sensitivity mean based on the available trials; the number observed
#' is always returned. The three-trial global score remains on 0-21 but is not
#' the protocol-harmonized cross-wave primary score.
score_charls_learning_sensitivity <- function(
    data,
    wave = c("2013", "2018", "2020"),
    multiselect_encoding = c("option_code", "response_slots"),
    min_complete_trials = 3L) {
  wave <- match.arg(as.character(wave), c("2013", "2018", "2020"))
  multiselect_encoding <- match.arg(multiselect_encoding)
  if (length(min_complete_trials) != 1L || is.na(min_complete_trials) ||
      min_complete_trials != as.integer(min_complete_trials) ||
      min_complete_trials < 1L || min_complete_trials > 3L) {
    stop("`min_complete_trials` must be one of 1, 2, or 3.", call. = FALSE)
  }
  min_complete_trials <- as.integer(min_complete_trials)

  trials <- .score_learning_trials(data, wave, multiselect_encoding)
  observed <- rowSums(!is.na(trials))
  learning_mean <- rowMeans(trials, na.rm = TRUE)
  learning_mean[observed < min_complete_trials] <- NA_real_
  learning_sum_complete <- .strict_row_sum(trials)
  learning_gain <- trials[, 3L] - trials[, 1L]

  primary <- score_charls_cognition(data, wave, multiselect_encoding)
  episodic_three_trial <- .strict_row_mean(
    cbind(learning_mean, primary$delayed_recall)
  )
  global_three_trial <- .strict_row_sum(
    cbind(episodic_three_trial, primary$mental_intactness)
  )

  output <- data.frame(
    immediate_trial1 = trials[, 1L],
    immediate_trial2 = trials[, 2L],
    immediate_trial3 = trials[, 3L],
    immediate_trials_observed = observed,
    immediate_learning_mean = learning_mean,
    immediate_learning_sum_complete = learning_sum_complete,
    immediate_learning_gain = learning_gain,
    delayed_recall = primary$delayed_recall,
    episodic_memory_three_trial = episodic_three_trial,
    mental_intactness = primary$mental_intactness,
    protocol_harmonized_cognition = primary$protocol_harmonized_cognition,
    global_cognition_first_trial = primary$global_cognition,
    global_cognition_three_trial = global_three_trial,
    proxy_excluded = primary$proxy_excluded,
    check.names = FALSE
  )
  if (wave == "2020") {
    mask <- is.na(primary$proxy_excluded) | primary$proxy_excluded
    cognitive_columns <- setdiff(names(output), "proxy_excluded")
    output[mask, cognitive_columns] <- NA_real_
  }
  output
}

#' Run dependency-free unit self-checks on synthetic, nonparticipant data.
#'
#' Returns TRUE invisibly; an assertion error identifies a scoring regression.
self_check_cognition_scores <- function() {
  add_recall <- function(
      data, word_columns, none_column, scores,
      refusal_column = character(),
      refusal_rows = integer(), incapable_column = character(),
      incapable_rows = integer()) {
    for (j in seq_along(word_columns)) {
      data[[word_columns[j]]] <- ifelse(scores >= j, j, 0)
    }
    data[[none_column]] <- ifelse(scores == 0, 11, 0)
    if (length(refusal_column)) data[[refusal_column]] <- 0
    if (length(refusal_rows)) {
      if (!length(refusal_column)) {
        stop("Synthetic refusal rows require a refusal column.", call. = FALSE)
      }
      data[refusal_rows, word_columns] <- 0
      data[[none_column]][refusal_rows] <- 0
      data[[refusal_column]][refusal_rows] <- 12
    }
    if (length(incapable_column)) {
      data[[incapable_column]] <- 0
      if (length(incapable_rows)) {
        data[incapable_rows, word_columns] <- 0
        data[[none_column]][incapable_rows] <- 0
        data[[incapable_column]][incapable_rows] <- 13
      }
    }
    data
  }

  expected_serial <- c(93, 86, 79, 72, 65)

  # 2011: s11=None is zero, an empty date option block is zero when the
  # surrounding orientation items were administered, and proxies are masked.
  d11 <- data.frame(.synthetic_row = 1:3, proxy = c(0, 0, 1))
  d11 <- add_recall(
    d11, paste0("dc006s", 1:10), "dc006s11", c(4, 0, 10)
  )
  d11 <- add_recall(
    d11, paste0("dc027s", 1:10), "dc027s11", c(6, 0, 10)
  )
  d11$dc001s1 <- c(1, NA, 1)
  d11$dc001s2 <- c(2, NA, 2)
  d11$dc001s3 <- c(3, NA, 3)
  d11$dc002 <- 1
  d11$dc003 <- 1
  for (i in seq_along(expected_serial)) {
    d11[[paste0("dc0", 18 + i)]] <- expected_serial[i]
  }
  d11$dc025 <- 1
  s11 <- score_charls_cognition_2011(d11)
  stopifnot(
    isTRUE(all.equal(s11$immediate_recall[1:2], c(4, 0))),
    isTRUE(all.equal(s11$orientation[1:2], c(5, 2))),
    isTRUE(all.equal(s11$global_cognition[1:2], c(16, 8))),
    isTRUE(all.equal(s11$protocol_harmonized_cognition[1:2], c(15, 8))),
    identical(s11$proxy_excluded, c(FALSE, FALSE, TRUE)),
    all(is.na(s11[3, setdiff(names(s11), "proxy_excluded")]))
  )
  d11_empty <- d11[1, , drop = FALSE]
  d11_empty[paste0("dc006s", 1:11)] <- NA_real_
  stopifnot(is.na(score_charls_cognition_2011(d11_empty)$immediate_recall))

  # 2013: first trial is primary; the three learning trials are sensitivity.
  d13 <- data.frame(.synthetic_row = 1L)
  for (trial in 1:3) {
    prefix <- paste0("dc006_", trial, "_s")
    d13 <- add_recall(
      d13, paste0(prefix, 1:10), paste0(prefix, 11),
      c(5, 7, 9)[trial]
    )
  }
  d13 <- add_recall(
    d13, paste0("dc027s", 1:10), "dc027s11", 7
  )
  d13$dc001s1 <- 1
  d13$dc001s2 <- 2
  d13$dc001s3 <- 3
  d13$dc002 <- 1
  d13$dc003 <- 1
  for (i in seq_along(expected_serial)) {
    d13[[paste0("dc0", 18 + i)]] <- expected_serial[i]
  }
  d13$dc025 <- 1
  s13 <- score_charls_cognition_2013(d13)
  l13 <- score_charls_learning_sensitivity(d13, "2013")
  stopifnot(
    isTRUE(all.equal(s13$global_cognition, 17)),
    isTRUE(all.equal(s13$protocol_harmonized_cognition, 16)),
    isTRUE(all.equal(l13$immediate_learning_mean, 7)),
    isTRUE(all.equal(l13$global_cognition_three_trial, 18)),
    is.na(s13$proxy_excluded)
  )

  # 2015: column-specific date codes, recall refusal, and proxy masking.
  d15 <- data.frame(.synthetic_row = 1:3)
  d15 <- add_recall(
    d15, paste0("dc006s", 1:10), "dc006s11", c(4, 10, 4),
    refusal_column = "dc006s12", refusal_rows = 3
  )
  d15 <- add_recall(
    d15, paste0("dc027s", 1:10), "dc027s11", c(6, 8, 6),
    refusal_column = "dc027s12"
  )
  d15$dc001s1 <- 1
  d15$dc001s2 <- 2
  d15$dc001s3 <- c(3, NA, 3)
  d15$dc002 <- 1
  d15$dc003 <- 1
  for (i in seq_along(expected_serial)) {
    d15[[paste0("dc0", 18 + i)]] <- expected_serial[i]
  }
  d15$dc023[2] <- 66
  d15$dc025 <- c(1, 2, 1)
  d15$proxy <- 0
  s15 <- score_charls_cognition_2015(d15)
  stopifnot(
    isTRUE(all.equal(s15$global_cognition[1:2], c(16, 17))),
    isTRUE(all.equal(s15$orientation[1:2], c(5, 4))),
    isTRUE(all.equal(s15$protocol_harmonized_cognition[1:2], c(15, 18))),
    is.na(s15$immediate_recall[3]),
    is.na(s15$global_cognition[3])
  )
  d15_proxy <- d15[1, , drop = FALSE]
  d15_proxy$proxy <- 1
  s15_proxy <- score_charls_cognition_2015(d15_proxy)
  stopifnot(
    isTRUE(s15_proxy$proxy_excluded),
    all(is.na(s15_proxy[setdiff(names(s15_proxy), "proxy_excluded")]))
  )

  # 2018: primary first trial and all-three-trial sensitivity score.
  d18 <- data.frame(.synthetic_row = 1L, dc028_w4_1 = NA_real_)
  for (trial in c("dc028_w4_s", "dc029_w4_s", "dc030_w4_s")) {
    trial_score <- c(5, 7, 9)[match(trial, c("dc028_w4_s", "dc029_w4_s", "dc030_w4_s"))]
    d18 <- add_recall(
      d18, paste0(trial, 1:10), paste0(trial, 11), trial_score,
      refusal_column = paste0(trial, 12)
    )
  }
  d18 <- add_recall(
    d18, paste0("dc047_w4_s", 1:10), "dc047_w4_s11", 7,
    refusal_column = "dc047_w4_s12"
  )
  for (column in c("dc001_w4", "dc002_w4", "dc003_w4", "dc005_w4", "dc006_w4")) {
    d18[[column]] <- 1
  }
  for (i in 1:5) {
    d18[[paste0("dc014_w4_", i)]] <- NA_real_
    d18[[paste0("dc014_w4_", i, "_1")]] <- expected_serial[i]
  }
  d18$dc024_w4 <- 1
  s18 <- score_charls_cognition_2018(d18)
  l18 <- score_charls_learning_sensitivity(d18, "2018")
  stopifnot(
    isTRUE(all.equal(s18$global_cognition, 17)),
    isTRUE(all.equal(s18$protocol_harmonized_cognition, 16)),
    isTRUE(all.equal(l18$immediate_learning_mean, 7)),
    isTRUE(all.equal(l18$immediate_learning_gain, 4)),
    isTRUE(all.equal(l18$global_cognition_three_trial, 18))
  )

  # 2020: trial 1 requires an explicit administration flag. Trial 2/3 flags
  # are structurally blank for most administered records, so blank or 1 is
  # accepted while an explicit non-1 code remains disqualifying.
  d20 <- data.frame(.synthetic_row = 1L, proxy_5 = 2)
  d20$dc010_1 <- 1
  d20$dc010_2 <- NA_real_
  d20$dc010_3 <- NA_real_
  for (i in 1:5) d20[[paste0("dc011_s", i)]] <- 0
  d20 <- add_recall(
    d20, paste0("dc012_s", 1:10), "dc012_s11", 6,
    refusal_column = "dc012_s12",
    incapable_column = "dc012_s13"
  )
  d20 <- add_recall(
    d20, paste0("dc013_s", 1:10), "dc013_s11", 7,
    refusal_column = "dc013_s12"
  )
  d20 <- add_recall(
    d20, paste0("dc014_s", 1:10), "dc014_s11", 8,
    refusal_column = "dc014_s12"
  )
  d20 <- add_recall(
    d20, paste0("dc028_s", 1:10), "dc028_s11", 4,
    refusal_column = "dc028_s12"
  )
  for (column in paste0("dc00", 1:5)) d20[[column]] <- 1
  for (i in 1:5) {
    d20[[paste0("dc007_", i)]] <- 1
    d20[[paste0("dc007_", i, "_1")]] <- expected_serial[i]
  }
  d20$dc009 <- 1
  s20 <- score_charls_cognition_2020(d20)
  l20 <- score_charls_learning_sensitivity(d20, "2020")
  stopifnot(
    isTRUE(all.equal(s20$global_cognition, 16)),
    isTRUE(all.equal(s20$protocol_harmonized_cognition, 17)),
    isTRUE(all.equal(l20$immediate_learning_mean, 7)),
    isTRUE(all.equal(l20$global_cognition_three_trial, 16.5))
  )
  d20_trial2_blocked <- d20
  d20_trial2_blocked$dc010_2 <- 997
  l20_trial2_blocked <- score_charls_learning_sensitivity(
    d20_trial2_blocked, "2020", min_complete_trials = 1L
  )
  stopifnot(
    is.na(l20_trial2_blocked$immediate_trial2),
    isTRUE(all.equal(l20_trial2_blocked$immediate_trial3, 8))
  )
  d20_refused <- d20
  d20_refused$dc012_s12 <- 12
  stopifnot(is.na(score_charls_cognition_2020(d20_refused)$global_cognition))
  d20_proxy <- d20
  d20_proxy$proxy_5 <- 1
  s20_proxy <- score_charls_cognition_2020(d20_proxy)
  l20_proxy <- score_charls_learning_sensitivity(d20_proxy, "2020")
  stopifnot(
    isTRUE(s20_proxy$proxy_excluded),
    all(is.na(s20_proxy[setdiff(names(s20_proxy), "proxy_excluded")])),
    all(is.na(l20_proxy[setdiff(names(l20_proxy), "proxy_excluded")]))
  )
  d20_dk <- d20
  d20_dk$dc001 <- 997
  stopifnot(is.na(score_charls_cognition_2020(d20_dk)$orientation))
  d20_refused_math <- d20
  d20_refused_math$dc007_1 <- 999
  stopifnot(is.na(score_charls_cognition_2020(d20_refused_math)$serial_7))

  for (score_set in list(s11, s13, s15, s18, s20)) {
    valid_protocol <- score_set$protocol_harmonized_cognition[
      !is.na(score_set$protocol_harmonized_cognition)
    ]
    valid_conventional <- score_set$global_cognition[
      !is.na(score_set$global_cognition)
    ]
    stopifnot(
      all(valid_protocol >= 0 & valid_protocol <= 21),
      all(valid_conventional >= 0 & valid_conventional <= 21)
    )
  }

  # A reshaped response-slot encoding counts distinct valid words, not codes.
  slots <- data.frame(
    w1 = 1, w2 = 3, w3 = 3, w4 = 0, w5 = 0,
    w6 = 0, w7 = 0, w8 = 0, w9 = 0, w10 = 0,
    none = 0, refused = 0
  )
  slot_score <- .score_word_recall(
    slots, paste0("w", 1:10), "none", "refused",
    encoding = "response_slots"
  )
  stopifnot(identical(slot_score, 2))

  invisible(TRUE)
}
