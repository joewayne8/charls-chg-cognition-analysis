# Multiple-imputation helpers for baseline adjustment covariates.
#
# Exposure values, eligibility variables, observed cognitive outcomes, death,
# and participant identifiers are never imputed.  This module performs no I/O.

.ih_locked_covariates <- c(
  "age_2011", "sex", "education_group", "urban_residence",
  "partnered", "smoking", "alcohol", "cesd10",
  "adl_any_limitation", "hypertension", "diabetes", "heart_problems",
  "stroke"
)

.ih_default_id_columns <- c("ID", "householdID", "communityID")

.ih_locked_factor_levels <- list(
  sex = c("male", "female"),
  education_group = c("no_formal", "primary", "middle_or_above"),
  urban_residence = c("rural", "urban"),
  smoking = c("never", "former", "current"),
  alcohol = c(
    "never", "former", "less_than_monthly", "more_than_monthly"
  )
)

.ih_require_columns <- function(data, columns, label) {
  if (!is.data.frame(data)) {
    stop("`", label, "` must be a data.frame.", call. = FALSE)
  }
  missing <- setdiff(columns, names(data))
  if (length(missing)) {
    stop(
      "`", label, "` is missing required columns: ",
      paste(missing, collapse = ", "), ".", call. = FALSE
    )
  }
  invisible(TRUE)
}

.ih_method_for <- function(x) {
  observed <- x[!is.na(x)]
  if (!length(observed) || !anyNA(x)) return("")
  if (is.logical(x)) return("logreg")
  if (is.ordered(x)) {
    if (nlevels(droplevels(x)) < 2L) return("")
    return("polr")
  }
  if (is.factor(x)) {
    levels_n <- nlevels(droplevels(x))
    if (levels_n < 2L) return("")
    if (levels_n == 2L) return("logreg")
    return("polyreg")
  }
  if (is.numeric(x) || is.integer(x)) {
    unique_observed <- unique(observed)
    if (length(unique_observed) < 2L) return("")
    if (all(unique_observed %in% c(0, 1))) return("logreg")
    return("pmm")
  }
  stop(
    "Unsupported imputation variable class: ",
    paste(class(x), collapse = "/"), ".", call. = FALSE
  )
}

.ih_prepare_column <- function(x, imputed, column = NULL) {
  if (imputed && !is.null(column) &&
      column %in% names(.ih_locked_factor_levels)) {
    output <- factor(
      as.character(x), levels = .ih_locked_factor_levels[[column]]
    )
    invalid <- !is.na(x) & is.na(output)
    if (any(invalid)) {
      stop("Covariate `", column, "` is outside its locked levels.",
           call. = FALSE)
    }
    return(output)
  }
  if (is.character(x)) {
    if (imputed) return(factor(x))
    return(factor(x, exclude = NULL))
  }
  if (imputed && is.factor(x)) return(droplevels(x))
  x
}

.ih_restore_target_class <- function(x, template, column) {
  if (column %in% names(.ih_locked_factor_levels)) {
    output <- factor(
      as.character(x), levels = .ih_locked_factor_levels[[column]]
    )
    if (anyNA(output)) {
      stop("Imputed covariate `", column,
           "` is outside its locked levels.", call. = FALSE)
    }
    return(output)
  }
  if (is.logical(template)) {
    text <- tolower(as.character(x))
    output <- ifelse(
      text %in% c("true", "1"), TRUE,
      ifelse(text %in% c("false", "0"), FALSE, NA)
    )
    if (anyNA(output)) {
      stop("Imputed logical covariate `", column,
           "` contains an unrecognized value.", call. = FALSE)
    }
    return(as.logical(output))
  }
  if (is.ordered(template)) {
    output <- factor(
      as.character(x), levels = levels(template), ordered = TRUE
    )
    if (anyNA(output)) {
      stop("Imputed ordered covariate `", column,
           "` is outside its locked levels.", call. = FALSE)
    }
    return(output)
  }
  if (is.factor(template)) {
    output <- factor(as.character(x), levels = levels(template))
    if (anyNA(output)) {
      stop("Imputed factor covariate `", column,
           "` is outside its locked levels.", call. = FALSE)
    }
    return(output)
  }
  if (is.character(template)) return(as.character(x))
  if (is.integer(template)) {
    numeric <- suppressWarnings(as.numeric(as.character(x)))
    if (anyNA(numeric)) {
      stop("Imputed integer covariate `", column,
           "` is not numeric.", call. = FALSE)
    }
    return(as.integer(round(numeric)))
  }
  if (is.numeric(template)) {
    output <- suppressWarnings(as.numeric(as.character(x)))
    if (anyNA(output)) {
      stop("Imputed numeric covariate `", column,
           "` is not numeric.", call. = FALSE)
    }
    return(output)
  }
  stop("Unsupported target template class for `", column, "`.",
       call. = FALSE)
}

.ih_chain_diagnostics <- function(
    fit, variables, missing_counts,
    minimum_missing_for_assessment = 5L) {
  means <- fit$chainMean
  variances <- fit$chainVar
  if (!is.numeric(missing_counts) || is.null(names(missing_counts)) ||
      anyNA(missing_counts) || any(missing_counts < 0) ||
      !all(variables %in% names(missing_counts))) {
    stop("`missing_counts` must be a complete named nonnegative vector.",
         call. = FALSE)
  }
  minimum_missing_for_assessment <- as.integer(
    minimum_missing_for_assessment
  )
  if (length(minimum_missing_for_assessment) != 1L ||
      is.na(minimum_missing_for_assessment) ||
      minimum_missing_for_assessment < 2L) {
    stop("`minimum_missing_for_assessment` must be an integer >= 2.",
         call. = FALSE)
  }
  if (!length(variables)) {
    empty_trace <- data.frame(
      variable = character(), iteration = integer(), chain = integer(),
      chain_mean = numeric(), chain_variance = numeric(),
      stringsAsFactors = FALSE
    )
    empty_summary <- data.frame(
      variable = character(), iterations_n = integer(), chains_n = integer(),
      last_chain_mean_min = numeric(), last_chain_mean_max = numeric(),
      between_chain_sd_last = numeric(), max_abs_standardized_half_slope = numeric(),
      missing_before_n = integer(), chain_assessment_available = logical(),
      chain_assessment_status = character(),
      all_chain_statistics_finite = logical(), stringsAsFactors = FALSE
    )
    return(list(trace = empty_trace, summary = empty_summary))
  }
  variable_index <- match(variables, dimnames(means)[[1L]])
  if (anyNA(variable_index) || !identical(dim(means), dim(variances))) {
    stop("MICE chain diagnostics do not align with active targets.",
         call. = FALSE)
  }
  iterations <- dim(means)[2L]
  chains <- dim(means)[3L]
  trace_rows <- list()
  summary_rows <- list()
  trace_index <- 0L
  for (v in seq_along(variables)) {
    missing_n <- as.integer(missing_counts[[variables[v]]])
    assessment_available <- missing_n >= minimum_missing_for_assessment
    mean_matrix <- means[variable_index[v], , , drop = FALSE]
    dim(mean_matrix) <- c(iterations, chains)
    variance_matrix <- variances[variable_index[v], , , drop = FALSE]
    dim(variance_matrix) <- c(iterations, chains)
    all_statistics_finite <- all(
      is.finite(mean_matrix) & is.finite(variance_matrix)
    )
    reported_mean_matrix <- mean_matrix
    reported_variance_matrix <- variance_matrix
    if (!assessment_available) {
      reported_mean_matrix[] <- NA_real_
      reported_variance_matrix[] <- NA_real_
    }
    for (chain in seq_len(chains)) {
      trace_index <- trace_index + 1L
      trace_rows[[trace_index]] <- data.frame(
        variable = variables[v], iteration = seq_len(iterations),
        chain = chain, chain_mean = reported_mean_matrix[, chain],
        chain_variance = reported_variance_matrix[, chain],
        stringsAsFactors = FALSE
      )
    }
    half <- seq.int(max(1L, floor(iterations / 2L)), iterations)
    standardized_slopes <- vapply(seq_len(chains), function(chain) {
      value <- reported_mean_matrix[half, chain]
      spread <- stats::sd(value, na.rm = TRUE)
      slope <- if (sum(is.finite(value)) >= 2L) {
        stats::coef(stats::lm(value ~ half))[2L]
      } else {
        NA_real_
      }
      if (!is.finite(slope)) return(NA_real_)
      if (!is.finite(spread) || spread == 0) return(abs(slope))
      abs(slope / spread)
    }, numeric(1L))
    last <- reported_mean_matrix[iterations, ]
    finite_last <- last[is.finite(last)]
    finite_slopes <- standardized_slopes[is.finite(standardized_slopes)]
    summary_rows[[v]] <- data.frame(
      variable = variables[v], iterations_n = iterations, chains_n = chains,
      last_chain_mean_min = if (length(finite_last)) {
        min(finite_last)
      } else {
        NA_real_
      },
      last_chain_mean_max = if (length(finite_last)) {
        max(finite_last)
      } else {
        NA_real_
      },
      between_chain_sd_last = if (length(finite_last) > 1L) {
        stats::sd(finite_last)
      } else {
        NA_real_
      },
      max_abs_standardized_half_slope = if (length(finite_slopes)) {
        max(finite_slopes)
      } else {
        NA_real_
      },
      missing_before_n = missing_n,
      chain_assessment_available = assessment_available,
      chain_assessment_status = if (assessment_available) {
        "assessable"
      } else {
        paste0(
          "not_assessable_fewer_than_",
          minimum_missing_for_assessment, "_missing_values"
        )
      },
      all_chain_statistics_finite = all_statistics_finite,
      stringsAsFactors = FALSE
    )
  }
  list(
    trace = do.call(rbind, trace_rows),
    summary = do.call(rbind, summary_rows)
  )
}

.ih_distribution_diagnostics <- function(
    original, completed, impute_columns, disclosure_min_n = 5L) {
  rows <- list()
  index <- 0L
  for (column in impute_columns) {
    template <- original[[column]]
    missing <- is.na(template)
    observed_n <- sum(!missing)
    missing_n <- sum(missing)
    categorical <- is.factor(template) || is.character(template) ||
      is.logical(template)
    if (!categorical) {
      suppress_imputed <- missing_n > 0L && missing_n < disclosure_min_n
      observed <- as.numeric(template[!missing])
      imputed_by_set <- vapply(completed, function(data) {
        value <- as.numeric(data[[column]][missing])
        if (length(value)) mean(value) else NA_real_
      }, numeric(1L))
      imputed_draws <- unlist(lapply(completed, function(data) {
        as.numeric(data[[column]][missing])
      }), use.names = FALSE)
      index <- index + 1L
      rows[[index]] <- data.frame(
        variable = column, summary_type = "numeric_mean_sd",
        level = NA_character_, observed_n = observed_n,
        missing_participants_n = missing_n,
        observed_value = if (length(observed)) mean(observed) else NA_real_,
        observed_sd = if (length(observed) > 1L) stats::sd(observed) else NA_real_,
        imputed_draws_n = if (suppress_imputed) NA_integer_ else
          length(imputed_draws),
        imputed_value = if (!suppress_imputed && length(imputed_draws)) {
          mean(imputed_draws)
        } else {
          NA_real_
        },
        imputed_sd = if (!suppress_imputed && length(imputed_draws) > 1L) {
          stats::sd(imputed_draws)
        } else {
          NA_real_
        },
        imputed_summary_mc_error = if (
          !suppress_imputed && sum(is.finite(imputed_by_set)) > 1L
        ) {
          stats::sd(imputed_by_set, na.rm = TRUE) /
            sqrt(sum(is.finite(imputed_by_set)))
        } else {
          NA_real_
        },
        small_missing_cell_suppressed = suppress_imputed,
        stringsAsFactors = FALSE
      )
    } else {
      level <- if (column %in% names(.ih_locked_factor_levels)) {
        .ih_locked_factor_levels[[column]]
      } else if (is.factor(template)) {
        levels(template)
      } else if (is.logical(template)) {
        c("FALSE", "TRUE")
      } else {
        sort(unique(as.character(template[!missing])))
      }
      observed_text <- as.character(template[!missing])
      suppress_imputed <- missing_n > 0L && missing_n < disclosure_min_n
      for (value in level) {
        imputed_proportion_by_set <- vapply(completed, function(data) {
          draws <- as.character(data[[column]][missing])
          if (length(draws)) mean(draws == value) else NA_real_
        }, numeric(1L))
        imputed_draws <- unlist(lapply(completed, function(data) {
          as.character(data[[column]][missing])
        }), use.names = FALSE)
        index <- index + 1L
        rows[[index]] <- data.frame(
          variable = column, summary_type = "categorical_proportion",
          level = value, observed_n = observed_n,
          missing_participants_n = missing_n,
          observed_value = if (observed_n) {
            mean(observed_text == value)
          } else {
            NA_real_
          },
          observed_sd = NA_real_,
          imputed_draws_n = if (suppress_imputed) NA_integer_ else
            length(imputed_draws),
          imputed_value = if (suppress_imputed || !length(imputed_draws)) {
            NA_real_
          } else {
            mean(imputed_draws == value)
          },
          imputed_sd = NA_real_,
          imputed_summary_mc_error = if (
            !suppress_imputed &&
              sum(is.finite(imputed_proportion_by_set)) > 1L
          ) {
            stats::sd(imputed_proportion_by_set, na.rm = TRUE) /
              sqrt(sum(is.finite(imputed_proportion_by_set)))
          } else {
            NA_real_
          },
          small_missing_cell_suppressed = suppress_imputed,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  output <- do.call(rbind, rows)
  rownames(output) <- NULL
  output
}

#' Run locked covariate-only chained-equation imputation.
#'
#' `predictor_columns` may contain exposure, repeated observed outcomes, and
#' auxiliary variables.  They inform imputation but are never themselves
#' filled.  `id_column` is retained only to restore row alignment in memory and
#' is excluded from every imputation equation. Continuous protected predictors
#' are centered and scaled inside the imputation engine by default to avoid
#' numerical ill-conditioning; their original values are restored in every
#' safely completed dataset.
run_locked_covariate_imputation <- function(
    participant_data,
    impute_columns,
    predictor_columns = character(),
    id_column = "ID",
    id_columns = .ih_default_id_columns,
    m = 30L,
    maxit = 20L,
    seed = 20260817L,
    logged_events = c("error", "report"),
    add_protected_missing_indicators = TRUE,
    standardize_numeric_predictors = TRUE,
    ridge = 1e-5) {
  logged_events <- match.arg(logged_events)
  if (!is.logical(add_protected_missing_indicators) ||
      length(add_protected_missing_indicators) != 1L ||
      is.na(add_protected_missing_indicators)) {
    stop("`add_protected_missing_indicators` must be TRUE or FALSE.",
         call. = FALSE)
  }
  if (!is.logical(standardize_numeric_predictors) ||
      length(standardize_numeric_predictors) != 1L ||
      is.na(standardize_numeric_predictors)) {
    stop("`standardize_numeric_predictors` must be TRUE or FALSE.",
         call. = FALSE)
  }
  if (!is.numeric(ridge) || length(ridge) != 1L || !is.finite(ridge) ||
      ridge <= 0) {
    stop("`ridge` must be one finite positive number.", call. = FALSE)
  }
  if (!requireNamespace("mice", quietly = TRUE)) {
    stop("Package `mice` is required for covariate imputation.", call. = FALSE)
  }
  if (!is.character(impute_columns) || !length(impute_columns) ||
      anyNA(impute_columns) ||
      any(!nzchar(impute_columns)) || anyDuplicated(impute_columns)) {
    stop("`impute_columns` must contain at least one unique nonblank name.",
         call. = FALSE)
  }
  if (!is.character(predictor_columns) || anyNA(predictor_columns) ||
      any(!nzchar(predictor_columns)) || anyDuplicated(predictor_columns)) {
    stop("`predictor_columns` must contain unique nonblank names.",
         call. = FALSE)
  }
  if (!is.character(id_columns) || !length(id_columns) || anyNA(id_columns) ||
      any(!nzchar(id_columns)) || anyDuplicated(tolower(id_columns)) ||
      !tolower(id_column) %in% tolower(id_columns)) {
    stop("`id_columns` must be unique nonblank names and include `id_column`.",
         call. = FALSE)
  }
  forbidden_id <- tolower(c(impute_columns, predictor_columns)) %in%
    tolower(id_columns)
  if (any(forbidden_id)) {
    stop("Identifiers cannot be imputed or used as predictors.",
         call. = FALSE)
  }
  outside_lock <- setdiff(impute_columns, .ih_locked_covariates)
  if (length(outside_lock)) {
    stop(
      "Only locked baseline adjustment covariates may be imputed; rejected: ",
      paste(outside_lock, collapse = ", "), ".", call. = FALSE
    )
  }
  overlap <- intersect(impute_columns, predictor_columns)
  if (length(overlap)) {
    stop(
      "Imputed and protected predictor columns overlap: ",
      paste(overlap, collapse = ", "), ".", call. = FALSE
    )
  }
  .ih_require_columns(
    participant_data,
    c(id_column, impute_columns, predictor_columns),
    "participant_data"
  )
  participant_names_lower <- tolower(names(participant_data))
  if (anyDuplicated(participant_names_lower)) {
    stop("`participant_data` has case-insensitively duplicated names.",
         call. = FALSE)
  }
  present_id_columns <- names(participant_data)[
    participant_names_lower %in% tolower(id_columns)
  ]
  primary_id_name <- names(participant_data)[
    participant_names_lower == tolower(id_column)
  ]
  if (length(primary_id_name) != 1L) {
    stop("The primary identifier column is missing or ambiguous.",
         call. = FALSE)
  }
  id_column <- primary_id_name
  id <- as.character(participant_data[[id_column]])
  if (anyNA(id) || any(!nzchar(id)) || anyDuplicated(id)) {
    stop("The imputation input must have complete unique participant IDs.",
         call. = FALSE)
  }
  m <- as.integer(m)
  maxit <- as.integer(maxit)
  seed <- as.integer(seed)
  if (length(m) != 1L || is.na(m) || m < 1L ||
      length(maxit) != 1L || is.na(maxit) || maxit < 1L ||
      length(seed) != 1L || is.na(seed)) {
    stop("`m`, `maxit`, and `seed` must be valid scalar integers.",
         call. = FALSE)
  }

  columns <- c(impute_columns, predictor_columns)
  target_templates <- participant_data[impute_columns]
  frame <- participant_data[, columns, drop = FALSE]
  for (column in columns) {
    frame[[column]] <- .ih_prepare_column(
      frame[[column]], column %in% impute_columns, column
    )
  }
  requested_columns <- columns
  protected_missing_indicators <- character()
  predictor_transformations <- list()
  predictor_transformation_index <- 0L
  for (column in predictor_columns) {
    missing <- is.na(frame[[column]])
    if (any(missing) && add_protected_missing_indicators) {
      indicator <- paste0(".protected_missing__", column)
      while (indicator %in% names(frame)) indicator <- paste0(indicator, "_")
      frame[[indicator]] <- as.integer(missing)
      protected_missing_indicators <- c(
        protected_missing_indicators, indicator
      )
    }
    value <- frame[[column]]
    if (is.factor(value)) {
      if (any(missing)) {
        text <- as.character(value)
        text[missing] <- "__MISSING__"
        frame[[column]] <- factor(text)
      }
    } else if (is.logical(value)) {
      if (any(missing)) {
        value[missing] <- FALSE
        frame[[column]] <- as.integer(value)
      }
    } else if (is.numeric(value) || is.integer(value)) {
      observed <- as.numeric(value[!missing])
      center <- if (length(observed)) mean(observed) else 0
      scale <- if (length(observed) > 1L) stats::sd(observed) else 1
      unique_observed_n <- length(unique(observed))
      transformed <- standardize_numeric_predictors &&
        unique_observed_n > 2L && is.finite(center) &&
        is.finite(scale) && scale > 0
      if (transformed) {
        value <- (as.numeric(value) - center) / scale
        value[missing] <- 0
      } else {
        fill <- stats::median(observed, na.rm = TRUE)
        if (!is.finite(fill)) fill <- 0
        value[missing] <- fill
      }
      frame[[column]] <- value
      predictor_transformation_index <- predictor_transformation_index + 1L
      predictor_transformations[[predictor_transformation_index]] <- data.frame(
        variable = column,
        transformation = if (transformed) {
          "centered_and_scaled_for_imputation_only"
        } else {
          "original_scale_with_median_missing_fill"
        },
        observed_n = length(observed),
        missing_n = sum(missing),
        center = if (transformed) center else NA_real_,
        scale = if (transformed) scale else NA_real_,
        stringsAsFactors = FALSE
      )
    } else {
      stop(
        "Unsupported protected predictor class for `", column, "`: ",
        paste(class(value), collapse = "/"), ".", call. = FALSE
      )
    }
  }
  columns <- names(frame)
  methods <- vapply(frame, function(x) "", character(1L))
  methods[impute_columns] <- vapply(
    frame[impute_columns], .ih_method_for, character(1L)
  )
  target_has_missing <- vapply(
    frame[impute_columns], anyNA, logical(1L)
  )
  unresolved <- impute_columns[
    target_has_missing & methods[impute_columns] == ""
  ]
  if (length(unresolved)) {
    stop(
      "Missing covariates cannot be imputed because they have fewer than two ",
      "observed values: ", paste(unresolved, collapse = ", "), ".",
      call. = FALSE
    )
  }

  predictor_matrix <- matrix(
    0L, nrow = length(columns), ncol = length(columns),
    dimnames = list(columns, columns)
  )
  active_targets <- impute_columns[methods[impute_columns] != ""]
  if (length(active_targets)) {
    predictor_matrix[active_targets, setdiff(columns, active_targets)] <- 1L
    predictor_matrix[active_targets, active_targets] <- 1L
    diag(predictor_matrix) <- 0L
  }
  where <- matrix(
    FALSE, nrow = nrow(frame), ncol = ncol(frame),
    dimnames = list(NULL, names(frame))
  )
  for (column in active_targets) {
    where[, column] <- is.na(frame[[column]])
  }

  fit <- mice::mice(
    frame,
    m = m,
    maxit = maxit,
    method = methods,
    predictorMatrix = predictor_matrix,
    where = where,
    seed = seed,
    printFlag = FALSE,
    remove.constant = TRUE,
    remove.collinear = TRUE,
    ridge = ridge
  )
  completed <- lapply(seq_len(m), function(i) {
    output <- mice::complete(fit, action = i)
    for (column in impute_columns) {
      output[[column]] <- .ih_restore_target_class(
        output[[column]], target_templates[[column]], column
      )
    }
    for (column in predictor_columns) {
      output[[column]] <- participant_data[[column]]
    }
    for (column in present_id_columns) {
      output[[column]] <- participant_data[[column]]
    }
    output[[id_column]] <- id
    output <- output[, c(present_id_columns, requested_columns), drop = FALSE]
    rownames(output) <- NULL
    output
  })
  if (any(vapply(completed, function(data) {
    any(vapply(data[impute_columns], anyNA, logical(1L)))
  }, logical(1L)))) {
    stop("At least one completed dataset retains a missing target covariate.",
         call. = FALSE)
  }
  unchanged_matrix <- vapply(completed, function(data) {
    vapply(impute_columns, function(column) {
      observed <- !is.na(frame[[column]])
      original <- frame[[column]][observed]
      completed_value <- data[[column]][observed]
      if (is.logical(original)) {
        text <- tolower(as.character(completed_value))
        parsed <- ifelse(
          text %in% c("true", "1"), TRUE,
          ifelse(text %in% c("false", "0"), FALSE, NA)
        )
        return(length(parsed) == length(original) &&
                 !anyNA(parsed) && all(parsed == original))
      }
      if (is.numeric(original) || is.integer(original)) {
        parsed <- suppressWarnings(as.numeric(as.character(completed_value)))
        return(length(parsed) == length(original) &&
                 !anyNA(parsed) &&
                 all(abs(parsed - as.numeric(original)) < 1e-12))
      }
      completed_text <- as.character(completed_value)
      original_text <- as.character(original)
      length(completed_text) == length(original_text) &&
        all(completed_text == original_text)
    }, logical(1L))
  }, setNames(logical(length(impute_columns)), impute_columns))
  if (is.null(dim(unchanged_matrix))) {
    unchanged_matrix <- matrix(
      unchanged_matrix, nrow = length(impute_columns),
      dimnames = list(impute_columns, NULL)
    )
  }
  observed_unchanged <- all(unchanged_matrix)
  if (!observed_unchanged) {
    changed <- rownames(unchanged_matrix)[rowSums(!unchanged_matrix) > 0L]
    stop(
      "Observed covariate values changed during imputation: ",
      paste(changed, collapse = ", "), ".", call. = FALSE
    )
  }

  missingness <- data.frame(
    variable = impute_columns,
    records_n = nrow(frame),
    missing_before_n = vapply(
      frame[impute_columns], function(x) sum(is.na(x)), integer(1L)
    ),
    method = unname(methods[impute_columns]),
    stringsAsFactors = FALSE
  )
  logged_events_n <- if (is.null(fit$loggedEvents)) 0L else nrow(fit$loggedEvents)
  logged_event_summary <- if (!logged_events_n) {
    data.frame(
      target_variable = character(), method = character(),
      affected_variable = character(), n = integer(),
      stringsAsFactors = FALSE
    )
  } else {
    event_method <- as.character(fit$loggedEvents$meth)
    event_target <- as.character(fit$loggedEvents$dep)
    event_output <- as.character(fit$loggedEvents$out)
    key <- paste(event_target, event_method, event_output, sep = "\r")
    counts <- table(key)
    split_key <- strsplit(names(counts), "\r", fixed = TRUE)
    data.frame(
      target_variable = vapply(split_key, `[`, character(1L), 1L),
      method = vapply(split_key, `[`, character(1L), 2L),
      affected_variable = vapply(split_key, `[`, character(1L), 3L),
      n = as.integer(counts), stringsAsFactors = FALSE
    )
  }
  if (logged_events_n && logged_events == "error") {
    stop(
      "MICE logged ", logged_events_n,
      " event(s); modelling is stopped pending review of: ",
      paste(unique(logged_event_summary$affected_variable), collapse = ", "),
      ".", call. = FALSE
    )
  }
  diagnostics <- data.frame(
    imputations_n = m,
    iterations_n = maxit,
    participants_n = nrow(frame),
    targets_n = length(impute_columns),
    active_targets_n = length(active_targets),
      protected_missing_indicators_n =
      length(protected_missing_indicators),
    protected_missing_indicator_policy = if (
      add_protected_missing_indicators
    ) "automatic" else "explicit response-process auxiliaries",
    numeric_predictor_standardization = standardize_numeric_predictors,
    ridge = ridge,
    logged_events_n = logged_events_n,
    completed_without_missing_targets = TRUE,
    observed_values_unchanged = TRUE,
    stringsAsFactors = FALSE
  )
  active_missing_counts <- setNames(
    missingness$missing_before_n, missingness$variable
  )[active_targets]
  chain_diagnostics <- .ih_chain_diagnostics(
    fit, active_targets, active_missing_counts
  )
  invalid_assessable_chain <-
    chain_diagnostics$summary$chain_assessment_available &
    !chain_diagnostics$summary$all_chain_statistics_finite
  if (any(invalid_assessable_chain) &&
      logged_events == "error") {
    stop(
      "At least one assessable MICE chain statistic is nonfinite: ",
      paste(
        chain_diagnostics$summary$variable[invalid_assessable_chain],
        collapse = ", "
      ), ".", call. = FALSE
    )
  }
  distribution_diagnostics <- .ih_distribution_diagnostics(
    participant_data, completed, impute_columns
  )
  output <- list(
    completed = completed,
    missingness = missingness,
    diagnostics = diagnostics,
    logged_event_summary = logged_event_summary,
    chain_trace = chain_diagnostics$trace,
    chain_summary = chain_diagnostics$summary,
    predictor_transformations = if (length(predictor_transformations)) {
      do.call(rbind, predictor_transformations)
    } else {
      data.frame(
        variable = character(), transformation = character(),
        observed_n = integer(), missing_n = integer(),
        center = numeric(), scale = numeric(), stringsAsFactors = FALSE
      )
    },
    distribution_diagnostics = distribution_diagnostics,
    specification = data.frame(
      exposure_imputed = FALSE,
      outcomes_imputed = FALSE,
      eligibility_imputed = FALSE,
      death_imputed = FALSE,
      baseline_covariates_imputed = TRUE,
      unsafe_mids_exposed = FALSE,
      stringsAsFactors = FALSE
    ),
    roles = data.frame(
      variable = c(impute_columns, predictor_columns, present_id_columns),
      role = c(
        rep("imputed_baseline_covariate", length(impute_columns)),
        rep("protected_predictor", length(predictor_columns)),
        rep("identifier_or_cluster_key", length(present_id_columns))
      ),
      stringsAsFactors = FALSE
    )
  )
  class(output) <- c("charls_covariate_imputation", "list")
  output
}

run_imputation_helpers_self_tests <- function() {
  set.seed(41)
  n <- 120L
  data <- data.frame(
    ID = sprintf("%012d", seq_len(n)),
    age_2011 = rnorm(n, 62, 8),
    sex = factor(sample(c("female", "male"), n, TRUE)),
    education_group = factor(
      sample(c("no_formal", "primary", "middle_or_above"), n, TRUE)
    ),
    hypertension = sample(c(FALSE, TRUE), n, TRUE),
    exposure_z = rnorm(n),
    cognition_2015 = rnorm(n, 11, 3),
    cognition_2018 = rnorm(n, 10, 3),
    stringsAsFactors = FALSE
  )
  data$age_2011[seq(2, n, by = 11)] <- NA
  data$sex[seq(3, n, by = 13)] <- NA
  data$education_group[seq(5, n, by = 9)] <- NA
  data$hypertension[seq(7, n, by = 10)] <- NA
  data$cognition_2018[seq(4, n, by = 8)] <- NA
  result <- run_locked_covariate_imputation(
    data,
    impute_columns = c(
      "age_2011", "sex", "education_group", "hypertension"
    ),
    predictor_columns = c(
      "exposure_z", "cognition_2015", "cognition_2018"
    ),
    m = 2L,
    maxit = 2L,
    seed = 99L
  )
  stopifnot(
    inherits(result, "charls_covariate_imputation"),
    length(result$completed) == 2L,
    all(vapply(result$completed, function(x) {
      !anyNA(x[c("age_2011", "sex", "education_group", "hypertension")])
    }, logical(1L))),
    all(is.na(data$cognition_2018) ==
          is.na(result$completed[[1L]]$cognition_2018)),
    identical(result$specification$outcomes_imputed, FALSE),
    identical(result$specification$unsafe_mids_exposed, FALSE),
    !"mids" %in% names(result),
    is.logical(result$completed[[1L]]$hypertension),
    all(c(
      "missing_before_n", "chain_assessment_available",
      "chain_assessment_status"
    ) %in% names(result$chain_summary)),
    any(
      result$predictor_transformations$variable == "exposure_z" &
        result$predictor_transformations$transformation ==
          "centered_and_scaled_for_imputation_only"
    ),
    identical(
      levels(result$completed[[1L]]$education_group),
      .ih_locked_factor_levels$education_group
    )
  )
  overlap_error <- try(
    run_locked_covariate_imputation(
      data,
      impute_columns = "age_2011",
      predictor_columns = "age_2011",
      m = 1L,
      maxit = 1L
    ),
    silent = TRUE
  )
  stopifnot(inherits(overlap_error, "try-error"))
  exposure_error <- try(
    run_locked_covariate_imputation(
      data,
      impute_columns = "exposure_z",
      predictor_columns = "cognition_2015",
      m = 1L,
      maxit = 1L
    ),
    silent = TRUE
  )
  identifier_error <- try(
    run_locked_covariate_imputation(
      data,
      impute_columns = "age_2011",
      predictor_columns = "communityID",
      m = 1L,
      maxit = 1L
    ),
    silent = TRUE
  )
  stopifnot(
    inherits(exposure_error, "try-error"),
    inherits(identifier_error, "try-error")
  )
  sparse <- data.frame(
    ID = sprintf("%012d", seq_len(n)),
    hypertension = sample(c(FALSE, TRUE), n, TRUE),
    exposure_z = rnorm(n),
    stringsAsFactors = FALSE
  )
  sparse$hypertension[1L] <- NA
  sparse_result <- run_locked_covariate_imputation(
    sparse,
    impute_columns = "hypertension",
    predictor_columns = "exposure_z",
    m = 2L,
    maxit = 2L,
    seed = 101L
  )
  stopifnot(
    identical(sparse_result$chain_summary$missing_before_n, 1L),
    identical(
      sparse_result$chain_summary$chain_assessment_available, FALSE
    ),
    grepl(
      "not_assessable_fewer_than_5",
      sparse_result$chain_summary$chain_assessment_status,
      fixed = TRUE
    ),
    all(is.na(sparse_result$chain_trace$chain_mean)),
    all(is.na(sparse_result$chain_trace$chain_variance)),
    all(
      sparse_result$distribution_diagnostics$small_missing_cell_suppressed
    ),
    all(is.na(sparse_result$distribution_diagnostics$imputed_value))
  )
  invisible(TRUE)
}
