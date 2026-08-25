# Pure Gaussian linear mixed-model helpers for the frozen continuous analyses.
#
# This module performs no file I/O, no imputation, and no fitting on its own.
# The primary model is a REML random-intercept model with actual follow-up
# years and community-clustered CR2 fixed-effect inference. Every supplied
# baseline covariate enters as both a main effect and a covariate-by-time term.
# Random-slope and categorical-wave fits are explicit sensitivities, never
# convergence-dependent replacements for the primary fit.

.cm_require_columns <- function(data, columns, label = "data") {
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

.cm_column_name <- function(x, argument, allow_null = FALSE) {
  if (allow_null && is.null(x)) return(NULL)
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    stop("`", argument, "` must name exactly one nonblank column.",
         call. = FALSE)
  }
  x
}

.cm_numeric <- function(x, label) {
  if (!is.numeric(x) || is.factor(x) || is.object(x) && !is.integer(x)) {
    stop("`", label, "` must be a plain numeric or integer vector.",
         call. = FALSE)
  }
  as.numeric(x)
}

.cm_normalize_name <- function(x) {
  tolower(gsub("[^[:alnum:]]", "", x))
}

.cm_duplicate_cognition_name <- function(covariates, outcome) {
  normalized <- .cm_normalize_name(covariates)
  outcome_name <- .cm_normalize_name(outcome)
  blocked <- unique(c(
    outcome_name,
    "baselinecognition", "baselinecognitionscore",
    "baselinecognitivescore", "baselineglobalcognition",
    "baselineprotocolharmonizedcognition",
    "landmarkcognition", "landmarkcognitionscore",
    "landmarkcognitivescore", "landmarkglobalcognition",
    "landmarkprotocolharmonizedcognition",
    "cognition2015", "cognitionscore2015",
    "protocolharmonizedcognition2015",
    "landmarkresearchdefinedcognitiveimpairment"
  ))
  covariates[normalized %in% blocked]
}

.cm_constant_within_id <- function(value, id) {
  groups <- split(seq_along(id), id)
  vapply(groups, function(i) {
    x <- value[i]
    if (is.factor(x)) x <- as.character(x)
    if (inherits(x, "Date") || inherits(x, "POSIXt")) x <- as.character(x)
    key <- ifelse(is.na(x), "<CM_MISSING>", paste0("<CM_VALUE>", x))
    length(unique(key)) == 1L
  }, logical(1L))
}

.cm_validate_covariate_type <- function(x, label) {
  allowed <- is.numeric(x) || is.integer(x) || is.logical(x) ||
    is.character(x) || is.factor(x)
  if (!allowed || is.matrix(x) || is.data.frame(x) || is.list(x) ||
      inherits(x, "Date") || inherits(x, "POSIXt") || is.ordered(x)) {
    stop(
      "Baseline covariate `", label,
      "` must be numeric, integer, logical, character, or an unordered factor.",
      call. = FALSE
    )
  }
  if (is.numeric(x) && any(is.infinite(x))) {
    stop("Baseline covariate `", label, "` contains an infinite value.",
         call. = FALSE)
  }
  invisible(TRUE)
}

.cm_unique_person_values <- function(data, id, value, label) {
  id_value <- as.character(data[[id]])
  if (anyNA(id_value) || any(!nzchar(id_value))) {
    stop("`", id, "` contains a missing or blank identifier.", call. = FALSE)
  }
  x <- .cm_numeric(data[[value]], value)
  if (any(!is.finite(x))) {
    stop("`", value, "` must be finite for every analysis row.",
         call. = FALSE)
  }
  constant <- .cm_constant_within_id(x, id_value)
  if (any(!constant)) {
    stop("`", label, "` must be constant within participant.",
         call. = FALSE)
  }
  first <- !duplicated(id_value)
  data.frame(
    ID = id_value[first], value = x[first], stringsAsFactors = FALSE
  )
}

#' Derive participant-weighted exposure standardization constants.
#'
#' Each participant contributes once, irrespective of their number of repeated
#' cognitive observations.  To standardize against a broader frozen landmark
#' spine, call this helper on that spine and pass the returned object to
#' `fit_continuous_lmm()`.
derive_continuous_exposure_standardization <- function(
    data,
    id = "ID",
    exposure = "marker_value_for_primary_model",
    source = "unique participants in supplied data") {
  id <- .cm_column_name(id, "id")
  exposure <- .cm_column_name(exposure, "exposure")
  .cm_require_columns(data, c(id, exposure))
  values <- .cm_unique_person_values(data, id, exposure, exposure)
  if (nrow(values) < 2L) {
    stop("Exposure standardization requires at least two participants.",
         call. = FALSE)
  }
  center <- mean(values$value)
  scale <- stats::sd(values$value)
  if (!is.finite(scale) || scale <= 0) {
    stop("Exposure standard deviation must be finite and positive.",
         call. = FALSE)
  }
  output <- list(
    exposure = exposure,
    center = center,
    scale = scale,
    reference_n = nrow(values),
    source = as.character(source)[1L]
  )
  class(output) <- c("charls_exposure_standardization", "list")
  output
}

.cm_validate_standardization <- function(standardization, exposure) {
  if (is.null(standardization)) return(NULL)
  if (!is.list(standardization)) {
    stop("`standardization` must be NULL or a list from the standardization helper.",
         call. = FALSE)
  }
  missing <- setdiff(c("center", "scale"), names(standardization))
  if (length(missing)) {
    stop("`standardization` lacks `center` or `scale`.", call. = FALSE)
  }
  center <- as.numeric(standardization$center)
  scale <- as.numeric(standardization$scale)
  if (length(center) != 1L || !is.finite(center) ||
      length(scale) != 1L || !is.finite(scale) || scale <= 0) {
    stop("Exposure standardization center/scale are invalid.", call. = FALSE)
  }
  if (!is.null(standardization$exposure) &&
      !identical(as.character(standardization$exposure)[1L], exposure)) {
    stop("Exposure standardization was derived for a different column.",
         call. = FALSE)
  }
  list(
    exposure = exposure,
    center = center,
    scale = scale,
    reference_n = if (!is.null(standardization$reference_n)) {
      as.integer(standardization$reference_n)[1L]
    } else {
      NA_integer_
    },
    source = if (!is.null(standardization$source)) {
      as.character(standardization$source)[1L]
    } else {
      "externally supplied"
    }
  )
}

#' Freeze categorical covariate and wave levels for reuse across imputations.
derive_continuous_factor_level_contract <- function(
    data, covariates, wave = "wave", time = "analysis_time_years") {
  if (!is.character(covariates) || anyNA(covariates) ||
      any(!nzchar(covariates)) || anyDuplicated(covariates)) {
    stop("`covariates` must contain unique nonblank names.", call. = FALSE)
  }
  wave <- .cm_column_name(wave, "wave", allow_null = TRUE)
  time <- .cm_column_name(time, "time")
  .cm_require_columns(data, unique(c(covariates, wave, time)))
  types <- setNames(character(length(covariates)), covariates)
  levels_list <- list()
  for (column in covariates) {
    .cm_validate_covariate_type(data[[column]], column)
    x <- data[[column]]
    categorical <- is.factor(x) || is.character(x) || is.logical(x)
    types[column] <- if (categorical) "factor" else "numeric"
    if (categorical) {
      observed <- as.character(x[!is.na(x)])
      level <- if (is.factor(x)) levels(x) else sort(unique(observed))
      if (length(level) < 2L || anyNA(level) || any(!nzchar(level)) ||
          anyDuplicated(level)) {
        stop("Categorical covariate `", column,
             "` needs at least two valid frozen levels.", call. = FALSE)
      }
      levels_list[[column]] <- as.character(level)
    }
  }
  wave_levels <- NULL
  if (!is.null(wave)) {
    wave_text <- as.character(data[[wave]])
    time_value <- .cm_numeric(data[[time]], time)
    if (anyNA(wave_text) || any(!nzchar(wave_text)) ||
        any(!is.finite(time_value))) {
      stop("Wave/time values are invalid for a factor-level contract.",
           call. = FALSE)
    }
    medians <- tapply(time_value, wave_text, stats::median)
    wave_levels <- names(sort(medians))
  }
  output <- list(
    covariate_types = types,
    factor_levels = levels_list,
    wave_column = wave,
    wave_levels = wave_levels
  )
  class(output) <- c("charls_factor_level_contract", "list")
  output
}

.cm_validate_factor_contract <- function(
    contract, data, covariates, wave, time) {
  if (is.null(contract)) {
    return(derive_continuous_factor_level_contract(
      data, covariates, wave = wave, time = time
    ))
  }
  if (!is.list(contract) ||
      !all(c("covariate_types", "factor_levels", "wave_column",
             "wave_levels") %in% names(contract))) {
    stop("`factor_level_contract` has an invalid structure.", call. = FALSE)
  }
  types <- contract$covariate_types
  if (is.null(names(types)) || !setequal(names(types), covariates) ||
      any(!types %in% c("numeric", "factor"))) {
    stop("Factor-level contract does not match the supplied covariates.",
         call. = FALSE)
  }
  for (column in covariates) {
    x <- data[[column]]
    actual_type <- if (is.factor(x) || is.character(x) || is.logical(x)) {
      "factor"
    } else {
      "numeric"
    }
    if (!identical(unname(types[column]), actual_type)) {
      stop("Covariate type changed across imputations for `", column, "`.",
           call. = FALSE)
    }
    if (actual_type == "factor") {
      level <- contract$factor_levels[[column]]
      if (!is.character(level) || length(level) < 2L || anyNA(level) ||
          any(!nzchar(level)) || anyDuplicated(level)) {
        stop("Frozen levels are invalid for `", column, "`.", call. = FALSE)
      }
      observed <- unique(as.character(x[!is.na(x)]))
      if (any(!observed %in% level)) {
        stop("An unregistered factor level appears in `", column, "`.",
             call. = FALSE)
      }
    }
  }
  if (!identical(contract$wave_column, wave)) {
    stop("Wave column differs from the factor-level contract.",
         call. = FALSE)
  }
  if (!is.null(wave)) {
    observed_wave <- unique(as.character(data[[wave]]))
    if (!is.character(contract$wave_levels) ||
        any(!observed_wave %in% contract$wave_levels)) {
      stop("Wave levels differ from the factor-level contract.",
           call. = FALSE)
    }
  }
  contract
}

.cm_fixed_formula <- function(model_type, covariates) {
  if (model_type %in% c("primary", "random_slope")) {
    terms <- c(
      ".cm_time", ".cm_exposure_z", ".cm_exposure_z:.cm_time",
      covariates, paste0(covariates, ":.cm_time")
    )
  } else {
    terms <- c(
      ".cm_wave", ".cm_exposure_z", ".cm_exposure_z:.cm_wave",
      covariates, paste0(covariates, ":.cm_wave")
    )
  }
  stats::reformulate(unique(terms), response = ".cm_outcome")
}

.cm_prepare_model_data <- function(
    data, id, outcome, time, exposure, covariates, wave, cluster,
    model_type, standardization, factor_level_contract,
    missing_covariates) {
  id <- .cm_column_name(id, "id")
  outcome <- .cm_column_name(outcome, "outcome")
  time <- .cm_column_name(time, "time")
  exposure <- .cm_column_name(exposure, "exposure")
  wave <- .cm_column_name(wave, "wave", allow_null = TRUE)
  cluster <- .cm_column_name(cluster, "cluster")
  if (!is.character(covariates) || anyNA(covariates) ||
      any(!nzchar(covariates)) || anyDuplicated(covariates)) {
    stop("`covariates` must contain unique, nonblank column names.",
         call. = FALSE)
  }
  structural <- c(id, outcome, time, exposure, cluster)
  if (any(covariates %in% c(structural, wave))) {
    stop("Covariates cannot duplicate ID, outcome, time, exposure, wave, or cluster.",
         call. = FALSE)
  }
  duplicate_names <- .cm_duplicate_cognition_name(covariates, outcome)
  if (length(duplicate_names)) {
    stop(
      "Landmark cognition must not be duplicated as a baseline covariate: ",
      paste(duplicate_names, collapse = ", "), ".", call. = FALSE
    )
  }
  if (!is.null(wave) && !wave %in% names(data)) {
    if (model_type == "categorical_wave") {
      stop("Categorical-wave sensitivity requires the named wave column.",
           call. = FALSE)
    }
    wave <- NULL
  }
  required <- unique(c(structural, covariates, wave))
  .cm_require_columns(data, required)
  if (!nrow(data)) stop("Continuous-model data are empty.", call. = FALSE)

  id_value <- as.character(data[[id]])
  if (anyNA(id_value) || any(!nzchar(id_value))) {
    stop("Participant identifiers must be complete and nonblank.",
         call. = FALSE)
  }
  y <- .cm_numeric(data[[outcome]], outcome)
  time_value <- .cm_numeric(data[[time]], time)
  exposure_value <- .cm_numeric(data[[exposure]], exposure)
  if (any(!is.finite(y)) || any(y < 0 | y > 21)) {
    stop("The repeated cognition outcome must be finite and in 0-21.",
         call. = FALSE)
  }
  if (any(!is.finite(time_value)) || any(time_value < 0)) {
    stop("Analysis time must contain finite, nonnegative actual years.",
         call. = FALSE)
  }
  if (any(!is.finite(exposure_value))) {
    stop("Exposure must be finite for every analysis row.", call. = FALSE)
  }
  if (any(!.cm_constant_within_id(exposure_value, id_value))) {
    stop("The baseline exposure must be constant within participant.",
         call. = FALSE)
  }
  cluster_source <- data[[cluster]]
  if (!(is.character(cluster_source) || is.factor(cluster_source))) {
    stop("The community clustering field must be character or factor.",
         call. = FALSE)
  }
  cluster_value <- as.character(cluster_source)
  if (anyNA(cluster_value) || any(!nzchar(cluster_value)) ||
      any(!.cm_constant_within_id(cluster_value, id_value))) {
    stop("Community cluster must be complete and constant within participant.",
         call. = FALSE)
  }
  if (length(unique(cluster_value)) < 2L) {
    stop("CR2 inference requires at least two community clusters.",
         call. = FALSE)
  }

  rows_by_id <- split(seq_along(id_value), id_value)
  valid_time <- vapply(rows_by_id, function(i) {
    ordered <- sort(time_value[i])
    length(ordered) >= 2L && sum(ordered == 0) == 1L &&
      all(diff(ordered) > 0)
  }, logical(1L))
  if (any(!valid_time)) {
    stop(
      "Every participant must have one time-zero response and at least one ",
      "strictly later response; times must be unique and increasing.",
      call. = FALSE
    )
  }

  for (column in covariates) {
    .cm_validate_covariate_type(data[[column]], column)
    if (any(!.cm_constant_within_id(data[[column]], id_value))) {
      stop("Baseline covariate `", column,
           "` is not constant within participant.", call. = FALSE)
    }
  }

  baseline <- time_value == 0
  baseline_y <- y[baseline]
  for (column in covariates) {
    candidate <- data[[column]][baseline]
    if ((is.numeric(candidate) || is.integer(candidate)) &&
        length(candidate) >= 3L) {
      comparable <- is.finite(candidate) & is.finite(baseline_y)
      if (sum(comparable) >= 3L && all(comparable) &&
          max(abs(as.numeric(candidate) - baseline_y)) <= 1e-10) {
        stop(
          "Baseline covariate `", column,
          "` duplicates the time-zero cognition response.", call. = FALSE
        )
      }
    }
  }

  if (is.null(standardization)) {
    standardization <- derive_continuous_exposure_standardization(
      data, id = id, exposure = exposure
    )
  } else {
    standardization <- .cm_validate_standardization(standardization, exposure)
  }
  exposure_z <- (exposure_value - standardization$center) /
    standardization$scale
  factor_level_contract <- .cm_validate_factor_contract(
    factor_level_contract, data, covariates, wave, time
  )

  work <- data.frame(
    .cm_id = factor(id_value),
    .cm_cluster = factor(cluster_value),
    .cm_outcome = y,
    .cm_time = time_value,
    .cm_exposure_z = exposure_z,
    stringsAsFactors = FALSE
  )
  covariate_map <- data.frame(
    internal = sprintf(".cm_cov_%03d", seq_along(covariates)),
    original = covariates,
    stringsAsFactors = FALSE
  )
  for (i in seq_along(covariates)) {
    x <- data[[covariates[i]]]
    if (factor_level_contract$covariate_types[covariates[i]] == "factor") {
      x <- factor(
        as.character(x),
        levels = factor_level_contract$factor_levels[[covariates[i]]]
      )
    }
    work[[covariate_map$internal[i]]] <- x
  }

  wave_metadata <- NULL
  if (!is.null(wave)) {
    wave_value <- data[[wave]]
    if (is.factor(wave_value)) wave_value <- as.character(wave_value)
    if (anyNA(wave_value) || any(!nzchar(trimws(as.character(wave_value))))) {
      stop("Wave labels must be complete and nonblank.", call. = FALSE)
    }
    wave_key <- paste(id_value, wave_value, sep = "\r")
    if (anyDuplicated(wave_key)) {
      stop("Each participant may contribute at most one row per wave.",
           call. = FALSE)
    }
    baseline_wave <- unique(as.character(wave_value[time_value == 0]))
    if (length(baseline_wave) != 1L ||
        any(as.character(wave_value) == baseline_wave & time_value != 0) ||
        any(as.character(wave_value) != baseline_wave & time_value == 0)) {
      stop("Wave labels do not define one common time-zero wave.",
           call. = FALSE)
    }
    wave_text <- as.character(wave_value)
    wave_times <- tapply(time_value, wave_text, stats::median)
    wave_levels <- factor_level_contract$wave_levels
    if (!length(wave_levels) || !identical(wave_levels[1L], baseline_wave)) {
      stop("The frozen wave reference level must be the common time-zero wave.",
           call. = FALSE)
    }
    work$.cm_wave <- factor(wave_text, levels = wave_levels)
    wave_metadata <- data.frame(
      wave = wave_levels,
      median_time_years = as.numeric(wave_times[wave_levels]),
      baseline_wave = wave_levels == baseline_wave,
      stringsAsFactors = FALSE
    )
  }

  covariate_complete <- if (length(covariate_map$internal)) {
    stats::complete.cases(work[, covariate_map$internal, drop = FALSE])
  } else {
    rep(TRUE, nrow(work))
  }
  if (any(!covariate_complete) && missing_covariates == "fail") {
    stop(
      "Baseline covariates are missing; impute upstream or explicitly request ",
      "the complete-case sensitivity.", call. = FALSE
    )
  }
  used <- if (missing_covariates == "complete_case") {
    covariate_complete
  } else {
    rep(TRUE, nrow(work))
  }
  work <- work[used, , drop = FALSE]
  work$.cm_id <- droplevels(work$.cm_id)
  work$.cm_cluster <- droplevels(work$.cm_cluster)
  if (!nrow(work) || nlevels(work$.cm_id) < 2L) {
    stop("Fewer than two participants remain for model fitting.",
         call. = FALSE)
  }
  remaining_counts <- table(work$.cm_id)
  if (any(remaining_counts < 2L)) {
    stop("Complete-case filtering left a participant with fewer than two scores.",
         call. = FALSE)
  }
  for (i in seq_len(nrow(covariate_map))) {
    x <- work[[covariate_map$internal[i]]]
    variation <- if (is.factor(x)) {
      length(unique(as.character(x[!is.na(x)])))
    } else {
      length(unique(x))
    }
    if (variation < 2L) {
      stop("Baseline covariate `", covariate_map$original[i],
           "` has no variation in the fitted sample.", call. = FALSE)
    }
  }

  fixed_formula <- .cm_fixed_formula(
    model_type, covariate_map$internal
  )
  design <- stats::model.matrix(fixed_formula, data = work)
  if (qr(design)$rank < ncol(design)) {
    stop("The requested fixed-effect design matrix is rank deficient.",
         call. = FALSE)
  }
  if (nrow(design) <= ncol(design)) {
    stop("Too few observations remain for the requested fixed-effect formula.",
         call. = FALSE)
  }

  list(
    data = work,
    fixed_formula = fixed_formula,
    covariate_map = covariate_map,
    standardization = standardization,
    factor_level_contract = factor_level_contract,
    wave_metadata = wave_metadata,
    wave_column = wave,
    input_n = nrow(data),
    input_participants_n = length(unique(id_value)),
    used_n = nrow(work),
    used_participants_n = nlevels(work$.cm_id),
    used_clusters_n = nlevels(work$.cm_cluster),
    missing_covariate_rows_n = sum(!covariate_complete)
  )
}

.cm_interaction_has <- function(term, first, second) {
  pieces <- strsplit(term, ":", fixed = TRUE)[[1L]]
  length(pieces) == 2L && setequal(pieces, c(first, second))
}

.cm_wave_level_from_term <- function(term) {
  matched <- regexec("\\.cm_wave([^:]+)", term)
  pieces <- regmatches(term, matched)
  vapply(pieces, function(piece) {
    if (length(piece) != 2L || !nzchar(piece[2L])) {
      stop("A categorical-wave term lacks one identifiable wave level.",
           call. = FALSE)
    }
    piece[2L]
  }, character(1L))
}

.cm_display_term <- function(term, exposure, time, wave, covariate_map) {
  output <- gsub(".cm_exposure_z", paste0(exposure, " (z)"), term,
                 fixed = TRUE)
  output <- gsub(".cm_time", time, output, fixed = TRUE)
  if (!is.null(wave)) output <- gsub(".cm_wave", wave, output, fixed = TRUE)
  for (i in seq_len(nrow(covariate_map))) {
    output <- gsub(
      covariate_map$internal[i], covariate_map$original[i], output,
      fixed = TRUE
    )
  }
  output
}

.cm_tidy_fixed_effects <- function(
    fit, model_type, exposure, time, wave, covariate_map, conf_level) {
  table <- as.data.frame(summary(fit)$tTable)
  term <- rownames(table)
  rownames(table) <- NULL
  estimate <- table$Value
  standard_error <- table$Std.Error
  df <- table$DF
  critical <- vapply(df, function(value) {
    if (is.finite(value) && value > 0) {
      stats::qt(1 - (1 - conf_level) / 2, df = value)
    } else {
      stats::qnorm(1 - (1 - conf_level) / 2)
    }
  }, numeric(1L))
  estimand <- rep("other_fixed_effect", length(term))
  units <- rep("model coefficient", length(term))
  source_variable <- rep(NA_character_, length(term))
  estimand[term == "(Intercept)"] <- "intercept"
  if (model_type %in% c("primary", "random_slope")) {
    estimand[term == ".cm_time"] <- "time_main"
    units[term == ".cm_time"] <- "cognition points/year"
    exposure_time <- vapply(
      term, .cm_interaction_has, logical(1L),
      first = ".cm_exposure_z", second = ".cm_time"
    )
    estimand[exposure_time] <- "exposure_by_time"
    units[exposure_time] <- "cognition points/year per 1-SD higher exposure"
    source_variable[exposure_time] <- exposure
  } else {
    exposure_wave <- grepl(".cm_exposure_z", term, fixed = TRUE) &
      grepl(".cm_wave", term, fixed = TRUE) & grepl(":", term, fixed = TRUE)
    estimand[exposure_wave] <- paste0(
      "exposure_by_wave::", .cm_wave_level_from_term(term[exposure_wave])
    )
    units[exposure_wave] <-
      "difference in cognition change from time zero per 1-SD higher exposure"
    source_variable[exposure_wave] <- exposure
    wave_main <- grepl(".cm_wave", term, fixed = TRUE) & !grepl(":", term)
    estimand[wave_main] <- paste0(
      "wave_main::", .cm_wave_level_from_term(term[wave_main])
    )
    units[wave_main] <- "cognition-point difference from time-zero wave"
  }
  exposure_main <- term == ".cm_exposure_z"
  estimand[exposure_main] <- "exposure_main"
  units[exposure_main] <- "cognition points at time zero per 1-SD exposure"
  source_variable[exposure_main] <- exposure

  for (i in seq_len(nrow(covariate_map))) {
    internal <- covariate_map$internal[i]
    affected <- grepl(internal, term, fixed = TRUE)
    interaction <- affected & grepl(":", term, fixed = TRUE)
    main <- affected & !interaction
    estimand[main] <- paste0(
      "covariate_main::", covariate_map$original[i], "::", term[main]
    )
    modifier <- if (model_type == "categorical_wave") "wave" else "time"
    estimand[interaction] <- paste0(
      "covariate_by_", modifier, "::", covariate_map$original[i],
      "::", term[interaction]
    )
    source_variable[affected] <- covariate_map$original[i]
  }

  data.frame(
    term = term,
    term_label = vapply(
      term, .cm_display_term, character(1L), exposure = exposure,
      time = time, wave = wave, covariate_map = covariate_map
    ),
    estimand = estimand,
    source_variable = source_variable,
    estimate = estimate,
    std_error = standard_error,
    df = df,
    statistic = table$`t-value`,
    p_value = table$`p-value`,
    conf_low = estimate - critical * standard_error,
    conf_high = estimate + critical * standard_error,
    confidence_level = conf_level,
    units = units,
    stringsAsFactors = FALSE
  )
}

.cm_add_cr2_inference <- function(fixed_effects, fit, cluster, conf_level) {
  if (!requireNamespace("clubSandwich", quietly = TRUE)) {
    stop("Package `clubSandwich` is required for community-clustered CR2 inference.",
         call. = FALSE)
  }
  cr2_vcov <- tryCatch(
    clubSandwich::vcovCR(fit, cluster = cluster, type = "CR2"),
    error = function(error) {
      stop("Community-clustered CR2 covariance failed: ",
           conditionMessage(error), call. = FALSE)
    }
  )
  test <- tryCatch(
    clubSandwich::coef_test(
      fit, vcov = cr2_vcov, test = "Satterthwaite"
    ),
    error = function(error) {
      stop("CR2 Satterthwaite coefficient test failed: ",
           conditionMessage(error), call. = FALSE)
    }
  )
  index <- match(fixed_effects$term, test$Coef)
  variance_index <- match(fixed_effects$term, rownames(cr2_vcov))
  if (anyNA(index) || anyNA(variance_index) ||
      any(abs(test$beta[index] - fixed_effects$estimate) > 1e-8)) {
    stop("CR2 and model-based coefficient tables do not align.",
         call. = FALSE)
  }
  fixed_effects$model_based_variance <- fixed_effects$std_error^2
  fixed_effects$model_based_std_error <- fixed_effects$std_error
  fixed_effects$model_based_df <- fixed_effects$df
  fixed_effects$model_based_statistic <- fixed_effects$statistic
  fixed_effects$model_based_p_value <- fixed_effects$p_value
  fixed_effects$model_based_conf_low <- fixed_effects$conf_low
  fixed_effects$model_based_conf_high <- fixed_effects$conf_high
  fixed_effects$cr2_variance <- diag(cr2_vcov)[variance_index]
  fixed_effects$cr2_std_error <- test$SE[index]
  fixed_effects$cr2_df <- test$df_Satt[index]
  fixed_effects$cr2_statistic <- test$tstat[index]
  fixed_effects$cr2_p_value <- test$p_Satt[index]
  critical <- vapply(fixed_effects$cr2_df, function(df) {
    if (is.finite(df) && df > 0) {
      stats::qt(1 - (1 - conf_level) / 2, df)
    } else {
      NA_real_
    }
  }, numeric(1L))
  fixed_effects$cr2_conf_low <- fixed_effects$estimate -
    critical * fixed_effects$cr2_std_error
  fixed_effects$cr2_conf_high <- fixed_effects$estimate +
    critical * fixed_effects$cr2_std_error
  if (any(!is.finite(fixed_effects$cr2_variance)) ||
      any(fixed_effects$cr2_variance < 0) ||
      any(!is.finite(fixed_effects$cr2_std_error)) ||
      any(!is.finite(fixed_effects$cr2_df) | fixed_effects$cr2_df <= 0) ||
      any(!is.finite(fixed_effects$cr2_p_value))) {
    stop("CR2 inference returned a nonfinite variance, df, or p-value.",
         call. = FALSE)
  }
  # Unprefixed inference columns are the locked CR2/Satterthwaite results.
  fixed_effects$variance <- fixed_effects$cr2_variance
  fixed_effects$std_error <- fixed_effects$cr2_std_error
  fixed_effects$df <- fixed_effects$cr2_df
  fixed_effects$statistic <- fixed_effects$cr2_statistic
  fixed_effects$p_value <- fixed_effects$cr2_p_value
  fixed_effects$conf_low <- fixed_effects$cr2_conf_low
  fixed_effects$conf_high <- fixed_effects$cr2_conf_high
  fixed_effects$inference_method <-
    "community-clustered CR2 with Satterthwaite df"
  list(table = fixed_effects, vcov = as.matrix(cr2_vcov))
}

.cm_prediction_schedule <- function(prepared, model_type, prediction_times) {
  if (model_type == "categorical_wave") {
    if (is.null(prepared$wave_metadata)) {
      stop("Categorical-wave predictions require wave metadata.",
           call. = FALSE)
    }
    if (!is.null(prediction_times)) {
      stop("`prediction_times` is not used for categorical-wave sensitivity.",
           call. = FALSE)
    }
    return(data.frame(
      wave = prepared$wave_metadata$wave,
      time_years = prepared$wave_metadata$median_time_years,
      stringsAsFactors = FALSE
    ))
  }
  observed_range <- range(prepared$data$.cm_time)
  if (is.null(prediction_times)) {
    if (!is.null(prepared$wave_metadata)) {
      schedule <- data.frame(
        wave = prepared$wave_metadata$wave,
        time_years = prepared$wave_metadata$median_time_years,
        stringsAsFactors = FALSE
      )
      schedule$time_years[schedule$time_years == min(schedule$time_years)] <- 0
      return(schedule)
    }
    prediction_times <- unique(c(0, observed_range[2L]))
  }
  if (!is.numeric(prediction_times) || any(!is.finite(prediction_times)) ||
      any(prediction_times < observed_range[1L] - 1e-10) ||
      any(prediction_times > observed_range[2L] + 1e-10) ||
      !any(abs(prediction_times) <= 1e-10)) {
    stop(
      "`prediction_times` must be finite, include zero, and stay within the ",
      "observed time range.", call. = FALSE
    )
  }
  prediction_times <- sort(unique(as.numeric(prediction_times)))
  data.frame(
    wave = rep(NA_character_, length(prediction_times)),
    time_years = prediction_times,
    stringsAsFactors = FALSE
  )
}

.cm_adjusted_predictions <- function(
    fit, prepared, model_type, exposure_z_values, prediction_times,
    conf_level, fixed_covariance, prediction_df) {
  if (!is.numeric(exposure_z_values) || !length(exposure_z_values) ||
      any(!is.finite(exposure_z_values)) || anyDuplicated(exposure_z_values)) {
    stop("`exposure_z_values` must contain unique finite numeric values.",
         call. = FALSE)
  }
  schedule <- .cm_prediction_schedule(prepared, model_type, prediction_times)
  person <- prepared$data[!duplicated(prepared$data$.cm_id), , drop = FALSE]
  beta <- nlme::fixef(fit)
  covariance <- as.matrix(fixed_covariance)
  if (!is.finite(prediction_df)) prediction_df <- Inf
  critical <- if (is.finite(prediction_df)) {
    stats::qt(1 - (1 - conf_level) / 2, prediction_df)
  } else {
    stats::qnorm(1 - (1 - conf_level) / 2)
  }
  fixed_terms <- stats::delete.response(stats::terms(prepared$fixed_formula))
  rows <- list()
  design_rows <- list()
  index <- 0L
  for (z in exposure_z_values) {
    for (j in seq_len(nrow(schedule))) {
      newdata <- person
      newdata$.cm_exposure_z <- z
      newdata$.cm_time <- schedule$time_years[j]
      if (model_type == "categorical_wave") {
        newdata$.cm_wave <- factor(
          schedule$wave[j], levels = levels(prepared$data$.cm_wave)
        )
      }
      design <- stats::model.matrix(fixed_terms, data = newdata)
      if (!setequal(colnames(design), names(beta))) {
        stop("Prediction design does not align with fitted coefficients.",
             call. = FALSE)
      }
      design <- design[, names(beta), drop = FALSE]
      average_design <- colMeans(design)
      mean_estimate <- as.numeric(crossprod(average_design, beta))
      mean_variance <- as.numeric(
        t(average_design) %*% covariance %*% average_design
      )
      index <- index + 1L
      design_rows[[index]] <- average_design
      rows[[index]] <- data.frame(
        exposure_z = z,
        wave = schedule$wave[j],
        analysis_time_years = schedule$time_years[j],
        adjusted_mean = mean_estimate,
        adjusted_mean_std_error = sqrt(max(mean_variance, 0)),
        stringsAsFactors = FALSE
      )
    }
  }
  output <- do.call(rbind, rows)
  rownames(output) <- NULL
  output$adjusted_mean_conf_low <- output$adjusted_mean -
    critical * output$adjusted_mean_std_error
  output$adjusted_mean_conf_high <- output$adjusted_mean +
    critical * output$adjusted_mean_std_error
  output$adjusted_change_from_time_zero <- NA_real_
  output$adjusted_change_std_error <- NA_real_
  output$adjusted_change_conf_low <- NA_real_
  output$adjusted_change_conf_high <- NA_real_
  design_matrix <- do.call(rbind, design_rows)
  for (z in exposure_z_values) {
    z_rows <- which(output$exposure_z == z)
    baseline <- z_rows[which.min(output$analysis_time_years[z_rows])]
    for (row in z_rows) {
      contrast <- design_matrix[row, ] - design_matrix[baseline, ]
      estimate <- as.numeric(crossprod(contrast, beta))
      variance <- as.numeric(t(contrast) %*% covariance %*% contrast)
      standard_error <- sqrt(max(variance, 0))
      output$adjusted_change_from_time_zero[row] <- estimate
      output$adjusted_change_std_error[row] <- standard_error
      output$adjusted_change_conf_low[row] <- estimate - critical * standard_error
      output$adjusted_change_conf_high[row] <- estimate + critical * standard_error
    }
  }
  output$prediction_df <- prediction_df
  output$confidence_level <- conf_level
  output$standardization <-
    paste0(
      "fixed-effect predictions averaged over fitted participants' covariates; ",
      "community-clustered CR2 covariance with conservative minimum ",
      "coefficient Satterthwaite df"
    )
  output
}

.cm_random_sd <- function(fit, row) {
  variance <- nlme::VarCorr(fit)
  if (!row %in% rownames(variance)) return(NA_real_)
  suppressWarnings(as.numeric(variance[row, "StdDev"]))
}

.cm_fit_diagnostics <- function(
    fit, prepared, model_type, warning_messages) {
  residual <- as.numeric(stats::residuals(fit, type = "normalized"))
  fitted <- as.numeric(stats::fitted(fit, level = 0))
  counts <- table(prepared$data$.cm_id)
  cluster_observations <- table(prepared$data$.cm_cluster)
  cluster_participants <- table(unique(
    prepared$data[, c(".cm_id", ".cm_cluster"), drop = FALSE]
  )$.cm_cluster)
  log_likelihood <- stats::logLik(fit)
  data.frame(
    model_type = model_type,
    estimation_method = "REML",
    converged = TRUE,
    input_participants_n = prepared$input_participants_n,
    fitted_participants_n = prepared$used_participants_n,
    community_clusters_n = prepared$used_clusters_n,
    min_participants_per_community = min(cluster_participants),
    max_participants_per_community = max(cluster_participants),
    min_observations_per_community = min(cluster_observations),
    max_observations_per_community = max(cluster_observations),
    input_observations_n = prepared$input_n,
    fitted_observations_n = prepared$used_n,
    omitted_observations_n = prepared$input_n - prepared$used_n,
    missing_covariate_rows_n = prepared$missing_covariate_rows_n,
    fixed_effect_parameters_n = length(nlme::fixef(fit)),
    min_observations_per_participant = min(counts),
    max_observations_per_participant = max(counts),
    min_analysis_time_years = min(prepared$data$.cm_time),
    max_analysis_time_years = max(prepared$data$.cm_time),
    log_likelihood = as.numeric(log_likelihood),
    log_likelihood_df = attr(log_likelihood, "df"),
    AIC = stats::AIC(fit),
    BIC = stats::BIC(fit),
    residual_sd = fit$sigma,
    random_intercept_sd = .cm_random_sd(fit, "(Intercept)"),
    random_slope_sd = .cm_random_sd(fit, ".cm_time"),
    normalized_residual_mean = mean(residual),
    normalized_residual_sd = stats::sd(residual),
    normalized_residual_q01 = unname(stats::quantile(residual, 0.01)),
    normalized_residual_q99 = unname(stats::quantile(residual, 0.99)),
    marginal_fitted_min = min(fitted),
    marginal_fitted_max = max(fitted),
    warnings_n = length(warning_messages),
    stringsAsFactors = FALSE
  )
}

#' Fit a prespecified continuous-cognition Gaussian linear mixed model.
#'
#' `model_type = "primary"` fits the locked random-intercept REML model with
#' actual years.  `"random_slope"` retains the same fixed effects and adds a
#' participant time slope.  `"categorical_wave"` replaces continuous fixed
#' time and every time interaction with ordered wave indicators while keeping
#' a random intercept.
fit_continuous_lmm <- function(
    data,
    covariates,
    id = "ID",
    outcome = "protocol_harmonized_cognition",
    time = "analysis_time_years",
    exposure = "marker_value_for_primary_model",
    wave = "wave",
    cluster = "communityID",
    model_type = c("primary", "random_slope", "categorical_wave"),
    standardization = NULL,
    factor_level_contract = NULL,
    missing_covariates = c("fail", "complete_case"),
    exposure_z_values = c(-1, 0, 1),
    prediction_times = NULL,
    conf_level = 0.95,
    control = NULL) {
  model_type <- match.arg(model_type)
  missing_covariates <- match.arg(missing_covariates)
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("`conf_level` must be one finite number strictly between 0 and 1.",
         call. = FALSE)
  }
  if (!requireNamespace("nlme", quietly = TRUE)) {
    stop("Package `nlme` is required for continuous mixed models.",
         call. = FALSE)
  }
  if (!requireNamespace("clubSandwich", quietly = TRUE)) {
    stop("Package `clubSandwich` is required for locked CR2 inference.",
         call. = FALSE)
  }
  if (!is.null(control) && !is.list(control)) {
    stop("`control` must be NULL or a list returned by `nlme::lmeControl()`.",
         call. = FALSE)
  }
  if (is.null(control)) control <- nlme::lmeControl()

  prepared <- .cm_prepare_model_data(
    data = data, id = id, outcome = outcome, time = time,
    exposure = exposure, covariates = covariates, wave = wave,
    cluster = cluster,
    model_type = model_type, standardization = standardization,
    factor_level_contract = factor_level_contract,
    missing_covariates = missing_covariates
  )
  random_formula <- if (model_type == "random_slope") {
    stats::as.formula("~ .cm_time | .cm_id")
  } else {
    stats::as.formula("~ 1 | .cm_id")
  }
  warning_messages <- character()
  fit <- tryCatch(
    withCallingHandlers(
      nlme::lme(
        fixed = prepared$fixed_formula,
        random = random_formula,
        data = prepared$data,
        method = "REML",
        na.action = stats::na.fail,
        control = control
      ),
      warning = function(warning) {
        warning_messages <<- unique(c(
          warning_messages, conditionMessage(warning)
        ))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(error) {
      stop("Continuous mixed model failed: ", conditionMessage(error),
           call. = FALSE)
    }
  )
  model_fixed_effects <- .cm_tidy_fixed_effects(
    fit, model_type, exposure, time, prepared$wave_column,
    prepared$covariate_map, conf_level
  )
  cr2 <- .cm_add_cr2_inference(
    model_fixed_effects, fit, prepared$data$.cm_cluster, conf_level
  )
  fixed_effects <- cr2$table
  if (model_type %in% c("primary", "random_slope") &&
      sum(fixed_effects$estimand == "exposure_by_time") != 1L) {
    stop("The exposure-by-time estimand was not uniquely identified.",
         call. = FALSE)
  }
  predictions <- .cm_adjusted_predictions(
    fit, prepared, model_type, exposure_z_values, prediction_times,
    conf_level, fixed_covariance = cr2$vcov,
    prediction_df = suppressWarnings(min(
      fixed_effects$cr2_df[is.finite(fixed_effects$cr2_df) &
                             fixed_effects$cr2_df > 0]
    ))
  )
  diagnostics <- .cm_fit_diagnostics(
    fit, prepared, model_type, warning_messages
  )
  standardization_table <- data.frame(
    exposure = exposure,
    center = prepared$standardization$center,
    scale = prepared$standardization$scale,
    reference_n = prepared$standardization$reference_n,
    source = prepared$standardization$source,
    participant_weighted = TRUE,
    stringsAsFactors = FALSE
  )
  formula_specification <- data.frame(
    model_type = model_type,
    fixed_formula = paste(deparse(prepared$fixed_formula), collapse = " "),
    random_formula = paste(deparse(random_formula), collapse = " "),
    estimation_method = "REML",
    fixed_effect_inference =
      paste0(cluster, "-clustered CR2 with Satterthwaite df"),
    cluster_column = cluster,
    actual_years_used = model_type != "categorical_wave",
    covariates_enter_main_and_time_or_wave_interactions = TRUE,
    duplicate_landmark_cognition_covariate = FALSE,
    stringsAsFactors = FALSE
  )
  output <- list(
    model_type = model_type,
    fixed_effects = fixed_effects,
    primary_estimand = if (model_type %in% c("primary", "random_slope")) {
      fixed_effects[fixed_effects$estimand == "exposure_by_time", , drop = FALSE]
    } else {
      fixed_effects[grepl("^exposure_by_wave::", fixed_effects$estimand),
                    , drop = FALSE]
    },
    fit_diagnostics = diagnostics,
    adjusted_predictions = predictions,
    exposure_standardization = standardization_table,
    factor_level_contract = prepared$factor_level_contract,
    formula_specification = formula_specification,
    fit_warnings = warning_messages,
    cr2_vcov = cr2$vcov,
    fit = fit
  )
  class(output) <- c("charls_continuous_lmm", "list")
  output
}

#' Pool one named coefficient from estimates and within-imputation variances.
pool_rubin_coefficient <- function(
    estimates, variances, coefficient, conf_level = 0.95,
    variance_type = "CR2", complete_data_df = NULL) {
  if (!is.character(coefficient) || length(coefficient) != 1L ||
      is.na(coefficient) || !nzchar(coefficient)) {
    stop("`coefficient` must be one nonblank name.", call. = FALSE)
  }
  if (!is.character(variance_type) || length(variance_type) != 1L ||
      is.na(variance_type) || !nzchar(variance_type)) {
    stop("`variance_type` must be one nonblank label.", call. = FALSE)
  }
  if (!is.numeric(estimates) || !is.numeric(variances) ||
      length(estimates) != length(variances) || length(estimates) < 2L ||
      any(!is.finite(estimates)) || any(!is.finite(variances)) ||
      any(variances < 0)) {
    stop(
      "Rubin pooling requires at least two finite estimates and equally many ",
      "finite nonnegative within-imputation variances.", call. = FALSE
    )
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("`conf_level` must be strictly between 0 and 1.", call. = FALSE)
  }
  if (!is.null(complete_data_df)) {
    if (!is.numeric(complete_data_df) ||
        length(complete_data_df) != length(estimates) ||
        any(!is.finite(complete_data_df)) || any(complete_data_df <= 0)) {
      stop(
        "`complete_data_df` must contain one finite positive df per estimate.",
        call. = FALSE
      )
    }
  }
  m <- length(estimates)
  pooled <- mean(estimates)
  within <- mean(variances)
  between <- stats::var(estimates)
  inflation <- (1 + 1 / m) * between
  total <- within + inflation
  if (!is.finite(total) || total <= 0) {
    stop("Rubin total variance must be finite and positive.", call. = FALSE)
  }
  relative_increase <- if (within > 0) inflation / within else Inf
  rubin_old_df <- if (inflation > 0) {
    (m - 1) * (1 + within / inflation)^2
  } else {
    Inf
  }
  complete_df <- if (is.null(complete_data_df)) {
    Inf
  } else {
    min(complete_data_df)
  }
  if (is.finite(complete_df)) {
    lambda_old <- if (is.finite(rubin_old_df)) {
      (relative_increase + 2 / (rubin_old_df + 3)) /
        (relative_increase + 1)
    } else {
      relative_increase / (relative_increase + 1)
    }
    observed_df <- ((complete_df + 1) / (complete_df + 3)) *
      complete_df * (1 - lambda_old)
    df <- if (is.finite(rubin_old_df)) {
      1 / (1 / rubin_old_df + 1 / observed_df)
    } else {
      observed_df
    }
  } else {
    observed_df <- Inf
    df <- rubin_old_df
  }
  standard_error <- sqrt(total)
  statistic <- pooled / standard_error
  critical <- if (is.finite(df)) {
    stats::qt(1 - (1 - conf_level) / 2, df)
  } else {
    stats::qnorm(1 - (1 - conf_level) / 2)
  }
  p_value <- if (is.finite(df)) {
    2 * stats::pt(abs(statistic), df = df, lower.tail = FALSE)
  } else {
    2 * stats::pnorm(abs(statistic), lower.tail = FALSE)
  }
  lambda <- inflation / total
  fraction_missing_information <- if (is.finite(df)) {
    lambda + (2 / (df + 3)) * (1 - lambda)
  } else {
    lambda
  }
  monte_carlo_error <- sqrt(between / m)
  data.frame(
    coefficient = coefficient,
    within_imputation_variance_type = as.character(variance_type)[1L],
    imputations_m = m,
    estimate = pooled,
    within_variance = within,
    between_variance = between,
    total_variance = total,
    std_error = standard_error,
    df = df,
    rubin_old_df = rubin_old_df,
    complete_data_df = complete_df,
    observed_data_df = observed_df,
    df_method = if (is.finite(complete_df)) {
      "Barnard-Rubin with conservative minimum complete-data df"
    } else {
      "Rubin large-sample df"
    },
    statistic = statistic,
    p_value = p_value,
    conf_low = pooled - critical * standard_error,
    conf_high = pooled + critical * standard_error,
    confidence_level = conf_level,
    relative_increase_in_variance = relative_increase,
    fraction_missing_information = fraction_missing_information,
    monte_carlo_error = monte_carlo_error,
    monte_carlo_error_fraction_of_std_error =
      monte_carlo_error / standard_error,
    stringsAsFactors = FALSE
  )
}

#' Rubin-pool estimates using community-clustered CR2 variances.
pool_rubin_cr2_coefficient <- function(
    estimates, cr2_variances, coefficient, conf_level = 0.95,
    cr2_dfs = NULL) {
  pool_rubin_coefficient(
    estimates = estimates,
    variances = cr2_variances,
    coefficient = coefficient,
    conf_level = conf_level,
    variance_type = "community-clustered CR2",
    complete_data_df = cr2_dfs
  )
}

#' Extract and Rubin-pool one estimand/term from imputed model results.
pool_continuous_model_coefficient <- function(
    fits, coefficient = "exposure_by_time", conf_level = 0.95,
    variance_type = c("CR2", "model_based")) {
  variance_type <- match.arg(variance_type)
  if (!is.list(fits) || length(fits) < 2L ||
      any(!vapply(fits, inherits, logical(1L), "charls_continuous_lmm"))) {
    stop("`fits` must contain at least two continuous-model results.",
         call. = FALSE)
  }
  reference_contract <- fits[[1L]]$factor_level_contract
  reference_formula <- fits[[1L]]$formula_specification$fixed_formula
  reference_standardization <- fits[[1L]]$exposure_standardization
  reference_model_type <- fits[[1L]]$model_type
  reference_cluster <- fits[[1L]]$formula_specification$cluster_column
  contracts_equal <- vapply(fits, function(fit) {
    identical(fit$factor_level_contract, reference_contract) &&
      identical(fit$formula_specification$fixed_formula, reference_formula) &&
      identical(fit$exposure_standardization, reference_standardization) &&
      identical(fit$model_type, reference_model_type) &&
      identical(fit$formula_specification$cluster_column, reference_cluster)
  }, logical(1L))
  if (any(!contracts_equal)) {
    stop(
      "Imputed fits do not share one frozen factor-level/formula contract.",
      call. = FALSE
    )
  }
  extracted <- lapply(seq_along(fits), function(i) {
    table <- fits[[i]]$fixed_effects
    row <- which(table$estimand == coefficient | table$term == coefficient)
    if (length(row) != 1L) {
      stop(
        "Coefficient `", coefficient,
        "` is not unique in imputed fit ", i, ".", call. = FALSE
      )
    }
    variance <- if (variance_type == "CR2") {
      table$cr2_variance[row]
    } else {
      table$model_based_variance[row]
    }
    complete_df <- if (variance_type == "CR2") {
      table$cr2_df[row]
    } else {
      table$model_based_df[row]
    }
    c(
      estimate = table$estimate[row], variance = variance,
      complete_data_df = complete_df
    )
  })
  extracted <- do.call(rbind, extracted)
  pool_rubin_coefficient(
    estimates = extracted[, "estimate"],
    variances = extracted[, "variance"],
    coefficient = coefficient,
    conf_level = conf_level,
    variance_type = if (variance_type == "CR2") {
      "community-clustered CR2"
    } else {
      "nlme model-based"
    },
    complete_data_df = extracted[, "complete_data_df"]
  )
}

# Synthetic integration tests. No file is read or written and no real data are
# fitted. The data-generating exposure-by-time coefficient is -0.25 points/year
# per sample SD.
run_continuous_models_self_tests <- function() {
  if (!requireNamespace("nlme", quietly = TRUE)) {
    stop("Package `nlme` is required for continuous-model self-tests.",
         call. = FALSE)
  }
  set.seed(20260817)
  participants <- 240L
  ids <- sprintf("%012d", seq_len(participants))
  raw_exposure <- stats::rnorm(participants, 50, 8)
  exposure_z <- as.numeric(scale(raw_exposure))
  age <- stats::rnorm(participants, 64, 6)
  sex <- factor(
    sample(c("male", "female"), participants, replace = TRUE),
    levels = c("male", "female")
  )
  random_intercept <- stats::rnorm(participants, 0, 0.65)
  random_slope <- stats::rnorm(participants, 0, 0.035)
  times <- c(0, 3, 5)
  data <- expand.grid(
    ID = ids, analysis_time_years = times,
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  person <- match(data$ID, ids)
  data$wave <- factor(
    c("2015", "2018", "2020")[match(data$analysis_time_years, times)],
    levels = c("2015", "2018", "2020")
  )
  data$marker_value_for_primary_model <- raw_exposure[person]
  communities <- sprintf("%07d", rep(seq_len(60L), each = 4L))
  data$communityID <- communities[person]
  data$age_2011 <- age[person]
  data$sex <- sex[person]
  centered_age <- (age[person] - 64) / 10
  error <- stats::rnorm(nrow(data), 0, 0.12)
  data$protocol_harmonized_cognition <-
    14.2 + random_intercept[person] +
    0.30 * exposure_z[person] - 0.12 * data$analysis_time_years -
    0.25 * exposure_z[person] * data$analysis_time_years +
    0.20 * centered_age - 0.03 * centered_age * data$analysis_time_years +
    0.25 * (sex[person] == "female") +
    0.02 * (sex[person] == "female") * data$analysis_time_years +
    random_slope[person] * data$analysis_time_years + error
  stopifnot(
    all(data$protocol_harmonized_cognition >= 0),
    all(data$protocol_harmonized_cognition <= 21)
  )

  factor_contract <- derive_continuous_factor_level_contract(
    data, covariates = c("age_2011", "sex")
  )
  primary <- fit_continuous_lmm(
    data, covariates = c("age_2011", "sex"), model_type = "primary",
    factor_level_contract = factor_contract
  )
  effect <- primary$primary_estimand$estimate
  stopifnot(
    nrow(primary$primary_estimand) == 1L,
    abs(effect - (-0.25)) < 0.035,
    primary$primary_estimand$units ==
      "cognition points/year per 1-SD higher exposure",
    primary$fit_diagnostics$estimation_method == "REML",
    primary$fit_diagnostics$community_clusters_n == 60L,
    is.finite(primary$primary_estimand$cr2_variance),
    is.finite(primary$primary_estimand$cr2_df),
    primary$primary_estimand$inference_method ==
      "community-clustered CR2 with Satterthwaite df",
    primary$formula_specification$actual_years_used,
    all(primary$adjusted_predictions$adjusted_change_from_time_zero[
      primary$adjusted_predictions$analysis_time_years == 0
    ] == 0),
    any(grepl("covariate_by_time::age_2011", primary$fixed_effects$estimand,
              fixed = TRUE)),
    any(grepl("covariate_by_time::sex", primary$fixed_effects$estimand,
              fixed = TRUE))
  )

  random_slope_fit <- fit_continuous_lmm(
    data, covariates = c("age_2011", "sex"),
    model_type = "random_slope", factor_level_contract = factor_contract
  )
  categorical_fit <- fit_continuous_lmm(
    data, covariates = c("age_2011", "sex"),
    model_type = "categorical_wave", factor_level_contract = factor_contract
  )
  stopifnot(
    is.finite(random_slope_fit$fit_diagnostics$random_slope_sd),
    identical(
      categorical_fit$primary_estimand$estimand,
      c("exposure_by_wave::2018", "exposure_by_wave::2020")
    ),
    !categorical_fit$formula_specification$actual_years_used
  )
  escaped <- data
  names(escaped)[names(escaped) == "ID"] <- "person ID"
  names(escaped)[names(escaped) == "analysis_time_years"] <- "actual years"
  names(escaped)[names(escaped) == "marker_value_for_primary_model"] <-
    "marker TWA"
  names(escaped)[names(escaped) == "protocol_harmonized_cognition"] <-
    "cognition score"
  names(escaped)[names(escaped) == "age_2011"] <- "age 2011"
  names(escaped)[names(escaped) == "communityID"] <- "community ID"
  names(escaped)[names(escaped) == "wave"] <- "visit wave"
  escaped_contract <- derive_continuous_factor_level_contract(
    escaped, c("age 2011", "sex"), wave = "visit wave",
    time = "actual years"
  )
  escaped_fit <- fit_continuous_lmm(
    escaped, covariates = c("age 2011", "sex"), id = "person ID",
    outcome = "cognition score", time = "actual years",
    exposure = "marker TWA", wave = "visit wave",
    cluster = "community ID", factor_level_contract = escaped_contract,
    control = nlme::lmeControl(msMaxIter = 100)
  )
  stopifnot(
    nrow(escaped_fit$primary_estimand) == 1L,
    grepl("age 2011", paste(escaped_fit$fixed_effects$term_label,
                             collapse = " "), fixed = TRUE)
  )

  baseline <- data$protocol_harmonized_cognition[
    data$analysis_time_years == 0
  ]
  names(baseline) <- data$ID[data$analysis_time_years == 0]
  duplicate <- data
  duplicate$baseline_cognition_duplicate <- baseline[duplicate$ID]
  duplicate_error <- try(
    fit_continuous_lmm(
      duplicate,
      covariates = c("age_2011", "sex", "baseline_cognition_duplicate")
    ),
    silent = TRUE
  )
  invalid_time <- data
  invalid_time$analysis_time_years[
    invalid_time$ID == ids[1L] & invalid_time$wave == "2018"
  ] <- 0
  time_error <- try(
    fit_continuous_lmm(
      invalid_time, covariates = c("age_2011", "sex")
    ),
    silent = TRUE
  )
  changed_level <- data
  changed_level$sex <- as.character(changed_level$sex)
  changed_level$sex[changed_level$ID == ids[1L]] <- "other"
  factor_contract_error <- try(
    fit_continuous_lmm(
      changed_level, covariates = c("age_2011", "sex"),
      factor_level_contract = factor_contract
    ),
    silent = TRUE
  )
  stopifnot(
    inherits(duplicate_error, "try-error"),
    inherits(time_error, "try-error"),
    inherits(factor_contract_error, "try-error")
  )

  estimates <- c(-0.24, -0.25, -0.23, -0.26)
  variances <- c(0.010, 0.011, 0.009, 0.010)
  pooled <- pool_rubin_cr2_coefficient(
    estimates, variances, coefficient = "exposure_by_time"
  )
  expected_total <- mean(variances) +
    (1 + 1 / length(estimates)) * stats::var(estimates)
  stopifnot(
    pooled$imputations_m == 4L,
    pooled$within_imputation_variance_type == "community-clustered CR2",
    abs(pooled$estimate - mean(estimates)) < 1e-12,
    abs(pooled$total_variance - expected_total) < 1e-12
  )
  pooled_fits <- pool_continuous_model_coefficient(
    list(primary, primary), coefficient = "exposure_by_time",
    variance_type = "CR2"
  )
  stopifnot(
    pooled_fits$within_imputation_variance_type ==
      "community-clustered CR2"
  )
  incompatible_fit <- primary
  incompatible_fit$factor_level_contract$factor_levels$sex <-
    rev(incompatible_fit$factor_level_contract$factor_levels$sex)
  incompatible_pool_error <- try(
    pool_continuous_model_coefficient(
      list(primary, incompatible_fit), coefficient = "exposure_by_time"
    ),
    silent = TRUE
  )
  stopifnot(inherits(incompatible_pool_error, "try-error"))
  invisible(TRUE)
}
