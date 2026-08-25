# Shared cohort-construction and aggregate-QC helpers. No file I/O occurs here.

assert_columns <- function(data, columns, object_name = deparse(substitute(data))) {
  missing <- setdiff(columns, names(data))
  if (length(missing)) {
    stop(
      object_name, " is missing required columns: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

assert_unique_nonmissing_key <- function(
    data, key = "ID", object_name = deparse(substitute(data))) {
  assert_columns(data, key, object_name)
  value <- as.character(data[[key]])
  if (anyNA(value) || any(!nzchar(value))) {
    stop(object_name, " contains a missing or blank key.", call. = FALSE)
  }
  duplicated_values <- unique(value[duplicated(value)])
  if (length(duplicated_values)) {
    stop(
      object_name, " contains ", length(duplicated_values),
      " duplicated key value(s).",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

one_to_one_merge <- function(
    x, y, by = "ID", all_x = TRUE,
    x_name = deparse(substitute(x)), y_name = deparse(substitute(y))) {
  assert_unique_nonmissing_key(x, by, x_name)
  assert_unique_nonmissing_key(y, by, y_name)
  overlapping <- intersect(setdiff(names(x), by), setdiff(names(y), by))
  if (length(overlapping)) {
    stop(
      "Refusing ambiguous merge; non-key columns overlap: ",
      paste(overlapping, collapse = ", "),
      call. = FALSE
    )
  }
  merge(x, y, by = by, all.x = all_x, all.y = FALSE, sort = FALSE)
}

valid_interview_month <- function(year, month) {
  year <- as.numeric(year)
  month <- as.numeric(month)
  is.finite(year) & is.finite(month) & month %in% 1:12
}

interview_month_index <- function(year, month) {
  year <- as.numeric(year)
  month <- as.numeric(month)
  valid <- valid_interview_month(year, month)
  out <- rep(NA_real_, length(year))
  out[valid] <- year[valid] * 12 + month[valid] - 1
  out
}

years_from_landmark_month <- function(year, month, landmark_year, landmark_month) {
  current <- interview_month_index(year, month)
  landmark <- interview_month_index(landmark_year, landmark_month)
  (current - landmark) / 12
}

strict_binary <- function(x, yes, no) {
  x <- as.numeric(x)
  out <- rep(NA_integer_, length(x))
  out[x %in% yes] <- 1L
  out[x %in% no] <- 0L
  out
}

row_mean_available <- function(data, columns, minimum = 1L) {
  assert_columns(data, columns)
  matrix <- as.matrix(data[, columns, drop = FALSE])
  storage.mode(matrix) <- "numeric"
  observed <- rowSums(!is.na(matrix))
  value <- rowMeans(matrix, na.rm = TRUE)
  value[observed < minimum] <- NA_real_
  data.frame(value = value, n_observed = observed)
}

add_age_education_strata <- function(age, education_group) {
  age_group <- cut(
    as.numeric(age),
    breaks = c(45, 60, 70, Inf),
    right = FALSE,
    labels = c("45-59", "60-69", "70+")
  )
  education_group <- factor(
    education_group,
    levels = c("no formal education", "primary school", "middle school or above")
  )
  interaction(age_group, education_group, sep = " | ", drop = TRUE)
}

# Retired after the locked hierarchical fallback was implemented in
# cognitive_outcomes.R. Keeping a hard stop under the old public name prevents
# an analyst from silently using the earlier row-reassignment algorithm, which
# did not pool the complete binary-education or age reference population.
derive_impairment_cutoffs <- function(...) {
  stop(
    "`derive_impairment_cutoffs()` is retired. Use ",
    "`derive_2015_cognitive_cutoffs()` from cognitive_outcomes.R.",
    call. = FALSE
  )
}

aggregate_completeness <- function(data, variables, stage) {
  assert_columns(data, variables)
  data.frame(
    stage = stage,
    variable = variables,
    n_total = nrow(data),
    n_observed = vapply(
      variables, function(variable) sum(!is.na(data[[variable]])), integer(1)
    ),
    proportion_observed = vapply(
      variables, function(variable) mean(!is.na(data[[variable]])), numeric(1)
    ),
    stringsAsFactors = FALSE
  )
}

cohort_flow_row <- function(stage, eligible) {
  eligible <- as.logical(eligible)
  data.frame(
    stage = as.character(stage),
    n_eligible = sum(eligible, na.rm = TRUE),
    n_excluded = sum(!eligible, na.rm = TRUE),
    n_undetermined = sum(is.na(eligible)),
    stringsAsFactors = FALSE
  )
}

run_cohort_helper_self_tests <- function() {
  left <- data.frame(ID = c("a", "b"), x = 1:2)
  right <- data.frame(ID = c("b", "a"), y = 3:4)
  joined <- one_to_one_merge(left, right)
  stopifnot(
    nrow(joined) == 2L,
    joined$y[joined$ID == "a"] == 4L,
    years_from_landmark_month(2018, 7, 2015, 7) == 3
  )
  retired <- try(derive_impairment_cutoffs(), silent = TRUE)
  stopifnot(inherits(retired, "try-error"))
  invisible(TRUE)
}
