# Formal B-event multinomial, standardized-risk, and bootstrap analysis.
#
# The pilot branch is activated with CHARLS_EVENT_PILOT_ONLY=1 and uses
# m=2, maxit=5, and B=10. The formal branch uses m=30, maxit=20, and B=500.
# Both branches rebuild the locked in-memory panels and persist aggregates only.

options(stringsAsFactors = FALSE)

.p5_script_path <- function() {
  arguments <- commandArgs(trailingOnly = FALSE)
  file_argument <- grep("^--file=", arguments, value = TRUE)
  if (length(file_argument)) {
    return(normalizePath(
      sub("^--file=", "", file_argument[[1L]]),
      winslash = "/", mustWork = TRUE
    ))
  }
  normalizePath(
    file.path(getwd(), "analysis", "05_event_models.R"),
    winslash = "/", mustWork = TRUE
  )
}

script_path <- .p5_script_path()
inferred_project_root <- normalizePath(
  file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE
)
if (!nzchar(Sys.getenv("CHARLS_PROJECT_ROOT", unset = ""))) {
  Sys.setenv(CHARLS_PROJECT_ROOT = inferred_project_root)
}

source(file.path(inferred_project_root, "analysis", "config.R"))
for (module in c(
  "archive_io.R", "wave_maps.R", "exposure_scores.R",
  "cognition_scores.R", "cognitive_outcomes.R",
  "build_cognitive_outcomes.R", "followup_states.R",
  "covariate_harmonization.R", "build_exposure_panel.R",
  "build_cognition_panel.R", "build_followup_tracking.R",
  "build_covariate_panel.R", "cohort_helpers.R",
  "final_cohort_construction.R", "model_input_construction.R",
  "imputation_helpers.R", "primary_model_prep.R"
)) {
  source(file.path(analysis_dir, "R", module))
}

# build_exposure_panel.R and event_model_prep.R both use the private `.ep_*`
# prefix. Source the event modules in chained environments so their closures
# retain their own helpers instead of mutating the locked upstream namespace.
.p5_event_prep_env <- new.env(parent = globalenv())
sys.source(
  file.path(analysis_dir, "R", "event_model_prep.R"),
  envir = .p5_event_prep_env
)
.p5_event_models_env <- new.env(parent = .p5_event_prep_env)
event_models_path <- normalizePath(
  file.path(analysis_dir, "R", "event_models.R"),
  winslash = "/", mustWork = TRUE
)
options(charls.event_models.source_path = event_models_path)
sys.source(
  event_models_path,
  envir = .p5_event_models_env
)
for (api in c(
  "prepare_b_event_imputation_frame",
  "attach_event_covariate_imputations",
  "run_event_model_prep_self_tests"
)) {
  assign(api, get(api, envir = .p5_event_prep_env, inherits = FALSE),
         envir = globalenv())
}
for (api in c(
  "fit_event_multinomial",
  "pool_event_I_vs_N_exposure_inference",
  "standardize_event_2020_risks_mi",
  "bootstrap_event_2020_risks",
  "run_event_models_self_tests"
)) {
  assign(api, get(api, envir = .p5_event_models_env, inherits = FALSE),
         envir = globalenv())
}
.p5_cluster_robust_method <- get(
  ".em_cluster_robust_method", envir = .p5_event_models_env,
  inherits = FALSE
)
.p5_participant_cluster_robust_sensitivity_method <- get(
  ".em_participant_cluster_robust_sensitivity_method",
  envir = .p5_event_models_env,
  inherits = FALSE
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
started_all <- proc.time()[["elapsed"]]
.p5_binary_environment_flag <- function(name) {
  value <- Sys.getenv(name, unset = "0")
  if (!value %in% c("0", "1")) {
    stop("`", name, "` must be exactly 0 or 1.", call. = FALSE)
  }
  identical(value, "1")
}
pilot_only <- .p5_binary_environment_flag("CHARLS_EVENT_PILOT_ONLY")
synthetic_only <- .p5_binary_environment_flag("CHARLS_EVENT_SYNTHETIC_ONLY")
bootstrap_workers_env_was_set <- nzchar(Sys.getenv(
  "CHARLS_EVENT_BOOTSTRAP_WORKERS", unset = ""
))
bootstrap_workers_text <- trimws(Sys.getenv(
  "CHARLS_EVENT_BOOTSTRAP_WORKERS", unset = "1"
))
if (!bootstrap_workers_text %in% c("1", "4")) {
  stop(
    "`CHARLS_EVENT_BOOTSTRAP_WORKERS` must be exactly 1 or 4; ",
    "the default is 1 (serial).", call. = FALSE
  )
}
bootstrap_workers <- as.integer(bootstrap_workers_text)
bootstrap_backend <- if (bootstrap_workers == 1L) "serial" else "psock"

.p5_elapsed <- function(start) unname(proc.time()[["elapsed"]] - start)

.p5_numeric <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  output <- suppressWarnings(as.numeric(x))
  output[!is.finite(output)] <- NA_real_
  output
}

.p5_scalar <- function(data, column, default = NA) {
  if (!is.data.frame(data) || nrow(data) != 1L ||
      !column %in% names(data)) return(default)
  data[[column]][1L]
}

.p5_run_test <- function(name, test) {
  started <- proc.time()[["elapsed"]]
  error_message <- ""
  status <- tryCatch(
    {
      test()
      "passed"
    },
    error = function(error) {
      error_message <<- conditionMessage(error)
      "failed"
    }
  )
  data.frame(
    test = name,
    status = status,
    elapsed_seconds = .p5_elapsed(started),
    message = error_message,
    stringsAsFactors = FALSE
  )
}

.p5_gate <- function(
    marker, phase, gate, passed, observed = "", expected = "") {
  data.frame(
    marker = marker,
    phase = phase,
    gate = gate,
    status = if (isTRUE(passed)) "passed" else "failed",
    observed = paste(observed, collapse = ";"),
    expected = paste(expected, collapse = ";"),
    stringsAsFactors = FALSE
  )
}

.p5_add_metadata <- function(data, marker, phase, imputation = NULL) {
  if (!is.data.frame(data)) {
    stop("Internal aggregate metadata target is not a data.frame.",
         call. = FALSE)
  }
  data$marker <- rep(marker, nrow(data))
  data$phase <- rep(phase, nrow(data))
  if (!is.null(imputation)) {
    data$imputation <- rep(as.integer(imputation), nrow(data))
  }
  first <- c("marker", "phase")
  if (!is.null(imputation)) first <- c(first, "imputation")
  data[, c(first, setdiff(names(data), first)), drop = FALSE]
}

.p5_bind <- function(results, name) {
  rows <- lapply(results, function(result) {
    if (is.null(result) || !is.list(result)) return(NULL)
    result[[name]]
  })
  rows <- rows[vapply(rows, is.data.frame, logical(1L))]
  if (!length(rows)) return(data.frame())
  output <- do.call(rbind, rows)
  rownames(output) <- NULL
  output
}

.p5_assert_aggregate <- function(data, name) {
  if (!is.data.frame(data) || any(vapply(data, is.list, logical(1L)))) {
    stop("Aggregate output `", name, "` is not a flat data.frame.",
         call. = FALSE)
  }
  normalized <- gsub("[^a-z0-9]", "", tolower(names(data)))
  forbidden <- c(
    "id", "personid", "participantid", "householdid", "communityid",
    "participantkey", "participantrow"
  )
  if (any(normalized %in% forbidden)) {
    stop("Aggregate output `", name, "` contains an identifier column.",
         call. = FALSE)
  }
  text_columns <- names(data)[vapply(
    data, function(x) is.character(x) || is.factor(x), logical(1L)
  )]
  for (column in text_columns) {
    value <- as.character(data[[column]])
    if (any(grepl("^[0-9]{12}$", value[!is.na(value)]))) {
      stop("Aggregate output `", name,
           "` contains an exact identifier-like value.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

.p5_factor_contract_table <- function(contract, marker, phase) {
  variable <- names(contract$covariate_types)
  output <- data.frame(
    variable = variable,
    model_type = unname(contract$covariate_types),
    frozen_levels = vapply(variable, function(column) {
      value <- contract$factor_levels[[column]]
      if (is.null(value)) "" else paste(value, collapse = "|")
    }, character(1L)),
    stringsAsFactors = FALSE
  )
  .p5_add_metadata(output, marker, phase)
}

.p5_load_continuous_release <- function() {
  paths <- c(
    model_code = file.path(analysis_dir, "03_primary_continuous_models.R"),
    pooled = file.path(output_dir, "03_primary_pooled_models.csv"),
    fit_diagnostics = file.path(
      output_dir, "03_primary_fit_diagnostics.csv"
    ),
    release_record = file.path(
      analysis_dir, "specs", "primary_continuous_results_release.md"
    )
  )
  if (any(!file.exists(paths))) {
    stop("The validated 03 aggregate release is unavailable.", call. = FALSE)
  }
  if (!suppressWarnings(requireNamespace("digest", quietly = TRUE))) {
    stop("Package `digest` is required to bind the 03 release files.",
         call. = FALSE)
  }
  expected_sha256 <- c(
    model_code =
      "ead39a709dcf2b5418540955c02d0ebc302a55d06a64e142e3596fde35df8cb8",
    pooled =
      "6541b1882284ba2d7eb1ec2d4be58e748f9178f5a6e472edae5bd70e2f0cbfd7",
    fit_diagnostics =
      "87854c83face5b633d2eb04c269139993eb9c13836839068b013a9e1bb20650e",
    release_record =
      "a9bf68aea16a2eb4f82dd825ad75137bee3031a058c8043217a8747303c73a99"
  )
  actual_sha256 <- vapply(paths, function(path) {
    digest::digest(path, algo = "sha256", file = TRUE)
  }, character(1L))
  if (!identical(actual_sha256, expected_sha256)) {
    stop("A locked 03 code, aggregate, or release-record SHA-256 changed.",
         call. = FALSE)
  }
  release_lines <- readLines(paths[["release_record"]], warn = FALSE)
  if (!any(grepl(
    "**Status:** GO after independent aggregate-only review",
    release_lines, fixed = TRUE
  ))) {
    stop("The 03 release record does not carry the locked GO status.",
         call. = FALSE)
  }
  released <- utils::read.csv(paths[["pooled"]], stringsAsFactors = FALSE)
  required_pooled <- c(
    "marker", "population", "analysis", "confirmatory_status",
    "coefficient", "within_imputation_variance_type", "imputations_m",
    "estimate", "std_error", "df", "p_value", "conf_low", "conf_high"
  )
  if (!all(required_pooled %in% names(released))) {
    stop("The locked 03 pooled-result schema changed.", call. = FALSE)
  }
  markers <- c("CHG-WC", "CHG-CVAI")
  rows <- released[
    released$marker %in% markers &
      released$population == "B-continuous" &
      released$analysis == "30-imputation primary" &
      released$coefficient == "exposure_by_time" &
      released$within_imputation_variance_type == "community-clustered CR2",
    , drop = FALSE
  ]
  if (nrow(rows) != 2L ||
      any(table(factor(rows$marker, levels = markers)) != 1L)) {
    stop("The two locked 03 continuous primary rows are not unique.",
         call. = FALSE)
  }
  rows <- rows[match(markers, rows$marker), , drop = FALSE]
  expected_status <- c("single confirmatory test", "key-secondary family")
  if (anyNA(rows$marker) ||
      !identical(as.character(rows$marker), markers) ||
      !identical(as.character(rows$confirmatory_status), expected_status)) {
    stop("The two locked 03 continuous primary rows are not unique.",
         call. = FALSE)
  }
  expected_numeric <- data.frame(
    marker = markers,
    estimate = c(0.00242674653393197, -8.32195777282141e-05),
    std_error = c(0.0170448441509257, 0.0171584544117069),
    df = c(147.09795786128, 153.200832605557),
    p_value = c(0.886979241074491, 0.996136534894372),
    conf_low = c(-0.0312576560525652, -0.0339809417070066),
    conf_high = c(0.0361111491204291, 0.0338145025515502),
    stringsAsFactors = FALSE
  )
  numeric_columns <- c(
    "estimate", "std_error", "df", "p_value", "conf_low", "conf_high"
  )
  actual_numeric <- as.data.frame(lapply(
    rows[, numeric_columns, drop = FALSE], .p5_numeric
  ), stringsAsFactors = FALSE)
  expected_matrix <- as.matrix(
    expected_numeric[, numeric_columns, drop = FALSE]
  )
  actual_matrix <- as.matrix(actual_numeric)
  if (any(!is.finite(actual_matrix)) ||
      any(abs(actual_matrix - expected_matrix) > 1e-14) ||
      !identical(as.integer(.p5_numeric(rows$imputations_m)), rep(30L, 2L))) {
    stop("A current 03 continuous primary estimate differs from its GO release.",
         call. = FALSE)
  }
  fit_diagnostics <- utils::read.csv(
    paths[["fit_diagnostics"]], stringsAsFactors = FALSE
  )
  required_fit <- c(
    "marker", "imputation", "model_type", "estimation_method", "converged",
    "input_participants_n", "fitted_participants_n",
    "input_observations_n", "fitted_observations_n", "omitted_observations_n",
    "community_clusters_n", "warnings_n"
  )
  if (!all(required_fit %in% names(fit_diagnostics))) {
    stop("The locked 03 primary-fit diagnostic schema changed.",
         call. = FALSE)
  }
  formal_fit <- fit_diagnostics[
    fit_diagnostics$marker %in% markers &
      .p5_numeric(fit_diagnostics$imputation) %in% seq_len(30L) &
      fit_diagnostics$model_type == "primary" &
      fit_diagnostics$estimation_method == "REML",
    , drop = FALSE
  ]
  sample_lock <- data.frame(
    marker = markers,
    participants_n = c(1995L, 1966L),
    observations_n = c(5062L, 4989L),
    communities_n = c(350L, 349L),
    stringsAsFactors = FALSE
  )
  fit_contract_ok <- nrow(formal_fit) == 60L &&
    !anyDuplicated(paste(formal_fit$marker, formal_fit$imputation, sep = "\r")) &&
    all(formal_fit$converged %in% TRUE) &&
    all(.p5_numeric(formal_fit$warnings_n) == 0) &&
    all(.p5_numeric(formal_fit$omitted_observations_n) == 0) &&
    all(vapply(markers, function(marker) {
      data <- formal_fit[formal_fit$marker == marker, , drop = FALSE]
      expected <- sample_lock[sample_lock$marker == marker, , drop = FALSE]
      identical(sort(as.integer(.p5_numeric(data$imputation))), seq_len(30L)) &&
        all(.p5_numeric(data$input_participants_n) ==
              expected$participants_n) &&
        all(.p5_numeric(data$fitted_participants_n) ==
              expected$participants_n) &&
        all(.p5_numeric(data$input_observations_n) == expected$observations_n) &&
        all(.p5_numeric(data$fitted_observations_n) ==
              expected$observations_n) &&
        all(.p5_numeric(data$community_clusters_n) == expected$communities_n)
    }, logical(1L)))
  if (!fit_contract_ok) {
    stop("The locked 03 sample-size or primary-fit contract changed.",
         call. = FALSE)
  }
  data.frame(
    marker = markers,
    family_member = paste(markers, "B-continuous exposure-by-time"),
    multiplicity_role = c(
      "single confirmatory test; outside key-secondary Holm family",
      "key-secondary Holm family member 1"
    ),
    single_confirmatory_test = c(TRUE, FALSE),
    included_in_key_secondary_holm = c(FALSE, TRUE),
    confirmatory_status = expected_status,
    source_file = basename(paths[["pooled"]]),
    fit_diagnostics_file = basename(paths[["fit_diagnostics"]]),
    model_code_file = basename(paths[["model_code"]]),
    release_record = basename(paths[["release_record"]]),
    release_status = "GO after independent aggregate-only review",
    source_sha256 = actual_sha256[["pooled"]],
    fit_diagnostics_sha256 = actual_sha256[["fit_diagnostics"]],
    model_code_sha256 = actual_sha256[["model_code"]],
    release_record_sha256 = actual_sha256[["release_record"]],
    participants_n = sample_lock$participants_n,
    observations_n = sample_lock$observations_n,
    communities_n = sample_lock$communities_n,
    imputations_m = 30L,
    estimate = actual_numeric$estimate,
    std_error = actual_numeric$std_error,
    df = actual_numeric$df,
    conf_low = actual_numeric$conf_low,
    conf_high = actual_numeric$conf_high,
    p_value = actual_numeric$p_value,
    within_imputation_variance_type = "community-clustered CR2",
    participant_ids_returned = FALSE,
    participant_rows_returned = FALSE,
    stringsAsFactors = FALSE
  )
}

.p5_validate_holm_family <- function(family) {
  expected_names <- c(
    "phase", "family_name", "family_position", "family_member", "marker",
    "outcome_analysis", "source", "raw_p_value", "holm_adjusted_p_value",
    "family_size", "family_fixed_without_shrinking",
    "family_run_unconditionally", "confirmatory_result_used_as_gate",
    "chg_cvai_continuous_p_included", "chg_wc_confirmatory_p_included"
  )
  expected_members <- c(
    "CHG-CVAI B-continuous exposure-by-time",
    "CHG-WC B-event robust beta_I",
    "CHG-CVAI B-event robust beta_I"
  )
  valid <- is.data.frame(family) && identical(names(family), expected_names) &&
    nrow(family) == 3L &&
    identical(as.integer(family$family_position), 1:3) &&
    identical(as.character(family$family_member), expected_members) &&
    identical(as.character(family$marker), c("CHG-CVAI", "CHG-WC", "CHG-CVAI")) &&
    all(family$family_name == "key-secondary Holm") &&
    all(.p5_numeric(family$family_size) == 3L) &&
    all(family$family_fixed_without_shrinking %in% TRUE) &&
    all(family$family_run_unconditionally %in% TRUE) &&
    all(family$confirmatory_result_used_as_gate %in% FALSE) &&
    all(family$chg_cvai_continuous_p_included %in% TRUE) &&
    all(family$chg_wc_confirmatory_p_included %in% FALSE)
  raw_p <- if (is.data.frame(family) && "raw_p_value" %in% names(family)) {
    .p5_numeric(family$raw_p_value)
  } else {
    numeric()
  }
  adjusted <- if (is.data.frame(family) &&
      "holm_adjusted_p_value" %in% names(family)) {
    .p5_numeric(family$holm_adjusted_p_value)
  } else {
    numeric()
  }
  valid <- valid && length(raw_p) == 3L && all(is.finite(raw_p)) &&
    all(raw_p >= 0 & raw_p <= 1) && length(adjusted) == 3L &&
    all(is.finite(adjusted)) &&
    identical(adjusted, unname(stats::p.adjust(raw_p, method = "holm", n = 3L)))
  if (!isTRUE(valid)) {
    stop("The fixed key-secondary three-test Holm family contract failed.",
         call. = FALSE)
  }
  invisible(TRUE)
}

.p5_validate_multiplicity_report_text <- function(lines) {
  if (!is.character(lines) || length(lines) == 0L || anyNA(lines)) {
    stop("The multiplicity report must be a complete character vector.",
         call. = FALSE)
  }
  text <- paste(lines, collapse = " ")
  forbidden <- c(
    paste(
      "The CHG-CVAI continuous-model p-value",
      "is not a family member."
    ),
    "- 1. CHG-WC B-continuous exposure-by-time"
  )
  required <- c(
    "## Single confirmatory result (outside Holm family)",
    "- CHG-WC B-continuous exposure-by-time:",
    "95% CI [",
    "raw p=0.886979",
    "## Fixed unconditional key-secondary Holm family",
    "- 1. CHG-CVAI B-continuous exposure-by-time:",
    "The family is fixed at three tests, is never shrunk, and runs regardless",
    "CHG-CVAI continuous is member 1",
    "CHG-WC confirmatory continuous p-value is excluded"
  )
  valid <- all(vapply(required, grepl, logical(1L), x = text, fixed = TRUE)) &&
    !any(vapply(forbidden, grepl, logical(1L), x = text, fixed = TRUE))
  if (!isTRUE(valid)) {
    stop("The confirmatory/key-secondary report-text contract failed.",
         call. = FALSE)
  }
  invisible(TRUE)
}

.p5_validate_community_report_text <- function(lines) {
  if (!is.character(lines) || !length(lines) || anyNA(lines)) {
    stop("The community-inference report must be complete.", call. = FALSE)
  }
  text <- paste(lines, collapse = " ")
  required <- c(
    "Community-cluster HC1 variance is primary",
    paste(
      "Participant-cluster HC1 and multinom observed-Hessian variances",
      "are sensitivities only"
    ),
    "## Whole-community pairs bootstrap",
    "community-position draw SHA-256"
  )
  forbidden <- c(
    "Participant-cluster robust variance is primary",
    "## Paired participant bootstrap",
    "paired participant bootstrap B=500",
    "participant-position draw"
  )
  valid <- all(vapply(required, grepl, logical(1L), x = text, fixed = TRUE)) &&
    !any(vapply(forbidden, grepl, logical(1L), x = text, fixed = TRUE))
  if (!isTRUE(valid)) {
    stop("The community-primary report-text contract failed.", call. = FALSE)
  }
  invisible(TRUE)
}

.p5_holm_family <- function(pooled_beta, continuous_release, phase) {
  required_event <- c(
    "marker", "coefficient", "p_value", "inference_role",
    "inference_variant", "cluster_level",
    "within_imputation_variance_method"
  )
  if (!is.data.frame(pooled_beta) ||
      !all(required_event %in% names(pooled_beta))) {
    stop("The community-primary event beta_I contract is unavailable.",
         call. = FALSE)
  }
  primary <- pooled_beta[
    pooled_beta$inference_role == "primary" &
      pooled_beta$inference_variant == "community_cluster_robust_primary" &
      pooled_beta$cluster_level == "community" &
      pooled_beta$within_imputation_variance_method ==
        .p5_cluster_robust_method &
      pooled_beta$coefficient == "I_vs_N_exposure",
    , drop = FALSE
  ]
  expected_markers <- c("CHG-WC", "CHG-CVAI")
  marker_counts <- table(factor(primary$marker, levels = expected_markers))
  if (nrow(primary) != 2L || any(marker_counts != 1L) ||
      any(!primary$marker %in% expected_markers)) {
    stop("The community-primary event beta_I family must contain one row per marker.",
         call. = FALSE)
  }
  primary <- primary[match(expected_markers, primary$marker), , drop = FALSE]
  if (nrow(primary) != 2L || anyNA(primary$marker) ||
      !identical(as.character(primary$marker), expected_markers) ||
      any(!is.finite(.p5_numeric(primary$p_value)))) {
    stop("Both community-primary event beta_I family members are required.",
         call. = FALSE)
  }
  release_required <- c(
    "marker", "family_member", "multiplicity_role", "single_confirmatory_test",
    "included_in_key_secondary_holm", "p_value"
  )
  if (!is.data.frame(continuous_release) ||
      !all(release_required %in% names(continuous_release)) ||
      nrow(continuous_release) != 2L) {
    stop("The locked two-row continuous release contract is unavailable.",
         call. = FALSE)
  }
  continuous_release <- continuous_release[
    match(expected_markers, continuous_release$marker), , drop = FALSE
  ]
  if (anyNA(continuous_release$marker) ||
      !identical(as.character(continuous_release$marker), expected_markers) ||
      !identical(
        as.logical(continuous_release$single_confirmatory_test),
        c(TRUE, FALSE)
      ) ||
      !identical(
        as.logical(continuous_release$included_in_key_secondary_holm),
        c(FALSE, TRUE)
      ) ||
      any(!is.finite(.p5_numeric(continuous_release$p_value)))) {
    stop("The confirmatory/key-secondary continuous release roles changed.",
         call. = FALSE)
  }
  cvai_continuous <- continuous_release[
    continuous_release$marker == "CHG-CVAI", , drop = FALSE
  ]
  member <- c(
    "CHG-CVAI B-continuous exposure-by-time",
    "CHG-WC B-event robust beta_I",
    "CHG-CVAI B-event robust beta_I"
  )
  raw_p <- c(
    .p5_numeric(cvai_continuous$p_value),
    .p5_numeric(primary$p_value)
  )
  output <- data.frame(
    phase = phase,
    family_name = "key-secondary Holm",
    family_position = 1:3,
    family_member = member,
    marker = c("CHG-CVAI", "CHG-WC", "CHG-CVAI"),
    outcome_analysis = c(
      "B-continuous exposure-by-actual-time",
      "B-event I-vs-N exposure log-odds",
      "B-event I-vs-N exposure log-odds"
    ),
    source = c(
      "validated current 03 aggregate release",
      "current 05 community-cluster robust beta_I primary",
      "current 05 community-cluster robust beta_I primary"
    ),
    raw_p_value = raw_p,
    holm_adjusted_p_value = stats::p.adjust(raw_p, method = "holm", n = 3L),
    family_size = 3L,
    family_fixed_without_shrinking = TRUE,
    family_run_unconditionally = TRUE,
    confirmatory_result_used_as_gate = FALSE,
    chg_cvai_continuous_p_included = TRUE,
    chg_wc_confirmatory_p_included = FALSE,
    stringsAsFactors = FALSE
  )
  .p5_validate_holm_family(output)
  output
}

.p5_bootstrap_mc_precision <- function(summary, marker, phase) {
  se <- .p5_numeric(summary$bootstrap_std_error)
  mc_mean <- .p5_numeric(summary$mcse_bootstrap_mean)
  mc_se <- .p5_numeric(summary$mcse_bootstrap_std_error)
  ci_width <- .p5_numeric(summary$percentile_conf_high) -
    .p5_numeric(summary$percentile_conf_low)
  low_span <- .p5_numeric(summary$percentile_low_mc_upper) -
    .p5_numeric(summary$percentile_low_mc_lower)
  high_span <- .p5_numeric(summary$percentile_high_mc_upper) -
    .p5_numeric(summary$percentile_high_mc_lower)
  output <- data.frame(
    estimand = summary$estimand,
    successful_replicates_n = summary$successful_replicates_n,
    mcse_mean_over_bootstrap_std_error = mc_mean / se,
    mcse_std_error_over_bootstrap_std_error = mc_se / se,
    percentile_interval_width = ci_width,
    lower_endpoint_mc_span = low_span,
    upper_endpoint_mc_span = high_span,
    max_endpoint_mc_span = pmax(low_span, high_span),
    endpoint_mc_span_over_interval_width = pmax(low_span, high_span) /
      abs(ci_width),
    formal_mean_mc_fraction_target_met = mc_mean / se <= 0.05,
    formal_std_error_mc_fraction_target_met = mc_se / se <= 0.05,
    stringsAsFactors = FALSE
  )
  .p5_add_metadata(output, marker, phase)
}

.p5_bootstrap_common_fields <- function(x) {
  if (!inherits(x, "charls_event_risk_bootstrap") ||
      !is.list(x) || !is.data.frame(x$bootstrap_diagnostics) ||
      nrow(x$bootstrap_diagnostics) != 1L) {
    stop("A bootstrap backend result violates its public contract.",
         call. = FALSE)
  }
  common_diagnostics <- c(
    "requested_replicates_B", "successful_replicates_n",
    "failed_replicates_n", "success_rate",
    "confidence_intervals_available", "min_success_fraction",
    "min_success_n", "inference_reliability_threshold_met",
    "locked_production_target_500_met", "imputations_m",
    "locked_primary_imputations_30_met",
    "point_multinomial_fits_performed_n",
    "bootstrap_multinomial_fits_planned_n",
    "bootstrap_multinomial_fit_attempts_n",
    "bootstrap_multinomial_fit_attempts_closed",
    "successful_replicates_with_separation_flag_n",
    "successful_replicates_with_fit_warning_n",
    "resampling_unit", "whole_community_resampling",
    "communities_in_sampling_spine_n",
    "participants_per_community_min_n",
    "participants_per_community_max_n",
    "communities_sampled_per_replicate_n",
    "all_participants_and_period_rows_within_sampled_community_retained",
    "paired_draw_reused_across_imputations",
    "frozen_exposure_standardization_reused", "frozen_factor_levels_reused",
    "unresolved_U_rows_enter_likelihood", "returning_U_history_retained",
    "midpoint_or_exact_event_time_used", "participant_ids_returned",
    "participant_rows_returned", "community_labels_returned",
    "replicate_estimates_returned", "community_draw_positions_returned",
    "task_level_results_returned",
    "default_backend_is_serial", "nested_parallel_used",
    "master_precomputed_all_community_position_draws",
    "precomputed_draws_n", "result_b_index_carried_internally",
    "result_order_restored_by_b", "result_input_order_was_canonical",
    "worker_rng_used", "execution_module_sha256_verified",
    "execution_runtime_sha256_verified", "runtime_contract_schema",
    "runtime_contract_sha256", "draw_fingerprint_schema",
    "draw_fingerprint_algorithm", "draw_sha256", "community_spine_sha256",
    "bootstrap_module_sha256", "bootstrap_module_sha256_scope",
    "module_source_path_returned", "seed", "rng",
    "caller_rng_state_preserved_on_success_and_error", "confidence_level",
    "mc_confidence_level", "interval_method", "endpoint_mc_method"
  )
  missing <- setdiff(common_diagnostics, names(x$bootstrap_diagnostics))
  if (length(missing)) {
    stop("Bootstrap diagnostics lack a locked common field.", call. = FALSE)
  }
  list(
    point_state_risks = x$point_state_risks,
    point_impairment_contrast = x$point_impairment_contrast,
    point_standardization_diagnostics = x$point_standardization_diagnostics,
    bootstrap_summary = x$bootstrap_summary,
    bootstrap_diagnostics = x$bootstrap_diagnostics[
      , common_diagnostics, drop = FALSE
    ],
    failure_counts = x$failure_counts,
    combination_rule = x$combination_rule
  )
}

.p5_compare_bootstrap_backends <- function(
    serial, psock, marker, phase, seed, serial_seconds, psock_seconds,
    selected_workers) {
  serial_diag <- serial$bootstrap_diagnostics
  psock_diag <- psock$bootstrap_diagnostics
  common_exact <- identical(
    .p5_bootstrap_common_fields(serial),
    .p5_bootstrap_common_fields(psock)
  )
  summary_exact <- identical(
    serial$bootstrap_summary, psock$bootstrap_summary
  )
  failures_exact <- identical(serial$failure_counts, psock$failure_counts)
  point_exact <- identical(
    list(
      serial$point_state_risks, serial$point_impairment_contrast,
      serial$point_standardization_diagnostics
    ),
    list(
      psock$point_state_risks, psock$point_impairment_contrast,
      psock$point_standardization_diagnostics
    )
  )
  draw_exact <- identical(serial_diag$draw_sha256, psock_diag$draw_sha256)
  module_exact <- identical(
    serial_diag$bootstrap_module_sha256,
    psock_diag$bootstrap_module_sha256
  )
  runtime_exact <- identical(
    serial_diag$runtime_contract_sha256,
    psock_diag$runtime_contract_sha256
  )
  attempts_exact <- identical(
    serial_diag$bootstrap_multinomial_fit_attempts_n,
    psock_diag$bootstrap_multinomial_fit_attempts_n
  ) && isTRUE(serial_diag$bootstrap_multinomial_fit_attempts_closed) &&
    isTRUE(psock_diag$bootstrap_multinomial_fit_attempts_closed)
  execution_contract <-
    identical(serial_diag$bootstrap_backend, "serial") &&
    serial_diag$bootstrap_workers_used_n == 1L &&
    identical(psock_diag$bootstrap_backend, "psock") &&
    psock_diag$bootstrap_workers_used_n == 4L &&
    psock_diag$psock_workers_initialized_n == 4L &&
    isTRUE(psock_diag$
      psock_worker_numeric_thread_environment_forced_one) &&
    !isTRUE(serial_diag$worker_rng_used) &&
    !isTRUE(psock_diag$worker_rng_used) &&
    identical(serial_diag$resampling_unit, "community") &&
    identical(psock_diag$resampling_unit, "community") &&
    isTRUE(serial_diag$master_precomputed_all_community_position_draws) &&
    isTRUE(psock_diag$master_precomputed_all_community_position_draws) &&
    isTRUE(serial_diag$result_order_restored_by_b) &&
    isTRUE(psock_diag$result_order_restored_by_b)
  all_passed <- all(c(
    common_exact, summary_exact, failures_exact, point_exact, draw_exact,
    module_exact, runtime_exact, attempts_exact, execution_contract
  ))
  data.frame(
    marker = marker,
    phase = phase,
    comparison = "same-seed serial workers=1 vs Windows PSOCK workers=4",
    equivalence_test_performed = TRUE,
    bootstrap_seed = as.integer(seed),
    workers_environment_variable_explicitly_set =
      bootstrap_workers_env_was_set,
    selected_backend = if (selected_workers == 1L) "serial" else "psock",
    selected_workers_n = as.integer(selected_workers),
    serial_workers_n = 1L,
    psock_workers_n = 4L,
    serial_elapsed_seconds = as.numeric(serial_seconds),
    psock_elapsed_seconds = as.numeric(psock_seconds),
    observed_speedup_serial_over_psock =
      as.numeric(serial_seconds / psock_seconds),
    inferential_common_fields_exact = common_exact,
    bootstrap_summary_and_CI_exact = summary_exact,
    failure_counts_exact = failures_exact,
    point_standardization_exact = point_exact,
    paired_draw_sha256_exact = draw_exact,
    module_sha256_exact = module_exact,
    runtime_contract_sha256_exact = runtime_exact,
    fit_attempt_counts_exact_and_closed = attempts_exact,
    master_precomputed_draws = TRUE,
    result_order_restored_by_b = TRUE,
    worker_rng_used = FALSE,
    resampling_unit = "community",
    community_labels_returned = FALSE,
    participant_ids_returned = FALSE,
    participant_rows_returned = FALSE,
    draw_positions_returned = FALSE,
    replicate_estimates_returned = FALSE,
    all_exact_equivalence_checks_passed = all_passed,
    stringsAsFactors = FALSE
  )
}

.p5_event_mi_design <- function(preparation, marker, phase) {
  trajectory_name <- "event_state_history_trajectory"
  first_name <- "event_state_2018_auxiliary"
  final_name <- "event_state_2020_or_absorbed_auxiliary"
  required <- c(
    trajectory_name, "exposure_z", "landmark_cognition_2015",
    "visit_time_years_2018", "visit_time_years_2020"
  )
  if (!inherits(preparation, "charls_event_imputation_prep") ||
      !all(required %in% names(preparation$participant_data)) ||
      !trajectory_name %in% preparation$predictor_columns) {
    stop("The locked event preparation lacks its trajectory contract.",
         call. = FALSE)
  }
  trajectory <- as.character(
    preparation$participant_data[[trajectory_name]]
  )
  first <- sub("^2018_([NIDCMU]).*$", "\\1", trajectory)
  final <- ifelse(
    grepl("__absorbed$", trajectory), first,
    sub("^.*__2020_([NIDCMU])$", "\\1", trajectory)
  )
  raw_state_levels <- c("N", "I", "D", "C", "M", "U")
  if (anyNA(trajectory) || any(!first %in% raw_state_levels) ||
      any(!final %in% raw_state_levels)) {
    stop("The event trajectory cannot be split into locked state auxiliaries.",
         call. = FALSE)
  }
  mi_state_levels <- c("N", "I", "D", "Mstar", "U")
  collapse_mstar <- function(value) {
    ifelse(value %in% c("C", "M"), "Mstar", value)
  }
  first_auxiliary <- collapse_mstar(first)
  final_auxiliary <- collapse_mstar(final)
  participant_data <- preparation$participant_data
  participant_data[[first_name]] <- factor(
    first_auxiliary, levels = mi_state_levels
  )
  participant_data[[final_name]] <- factor(
    final_auxiliary, levels = mi_state_levels
  )
  predictor_columns <- c(
    "exposure_z", "landmark_cognition_2015", first_name, final_name,
    "visit_time_years_2018", "visit_time_years_2020"
  )
  dictionary <- data.frame(
    variable = predictor_columns,
    role = c(
      "externally frozen marker-specific exposure Z",
      "exact observed 2015 landmark cognition",
      "2018 event state with C+M collapsed to model-aligned Mstar; U separate",
      paste(
        "2020 or absorbed event state with C+M collapsed to model-aligned",
        "Mstar; U separate"
      ),
      "observed 2018 state/visit time in years from landmark",
      "observed 2020 state/visit time in years from landmark"
    ),
    imputation_role = "protected_predictor_not_imputed",
    design_version = "split_marginal_state_auxiliaries_mstar_v2",
    stringsAsFactors = FALSE
  )
  original_levels <- levels(preparation$participant_data[[trajectory_name]])
  original_counts <- table(factor(trajectory, levels = original_levels))
  trajectory_counts <- data.frame(
    marker = marker,
    phase = phase,
    trajectory_code = names(original_counts),
    participants_n = as.integer(original_counts),
    stringsAsFactors = FALSE
  )
  count_state <- function(value, auxiliary) {
    counts <- table(factor(value, levels = mi_state_levels))
    data.frame(
      marker = marker,
      phase = phase,
      auxiliary = auxiliary,
      state_code = names(counts),
      participants_n = as.integer(counts),
      stringsAsFactors = FALSE
    )
  }
  auxiliary_counts <- rbind(
    count_state(first_auxiliary, first_name),
    count_state(final_auxiliary, final_name)
  )
  transition_table <- as.data.frame(
    table(
      initial_state_code = factor(first, levels = raw_state_levels),
      final_or_absorbed_state_code = factor(
        final, levels = raw_state_levels
      )
    ),
    stringsAsFactors = FALSE,
    responseName = "participants_n"
  )
  transition_table$marker <- marker
  transition_table$phase <- phase
  transition_counts <- transition_table[, c(
    "marker", "phase", "initial_state_code",
    "final_or_absorbed_state_code", "participants_n"
  ), drop = FALSE]
  contract <- data.frame(
    marker = marker,
    phase = phase,
    design_version = "split_marginal_state_auxiliaries_mstar_v2",
    original_joint_trajectory_used_in_strict_MI = FALSE,
    raw_event_state_levels = paste(raw_state_levels, collapse = "|"),
    MI_auxiliary_state_levels = paste(mi_state_levels, collapse = "|"),
    C_and_M_collapsed_to_model_aligned_Mstar_for_MI_only = TRUE,
    U_retained_as_separate_MI_auxiliary_state = TRUE,
    raw_C_M_U_preserved_in_event_spine_and_model = TRUE,
    initial_state_auxiliary = first_name,
    final_or_absorbed_state_auxiliary = final_name,
    split_rule_uses_only_locked_event_states = TRUE,
    covariate_or_exposure_values_used_to_choose_split = FALSE,
    participant_rows_for_persistence = FALSE,
    stringsAsFactors = FALSE
  )
  list(
    participant_data = participant_data,
    predictor_columns = predictor_columns,
    dictionary = dictionary,
    trajectory_counts = trajectory_counts,
    auxiliary_counts = auxiliary_counts,
    transition_counts = transition_counts,
    contract = contract,
    trajectory_name = trajectory_name
  )
}

.p5_expand_mice_event_codes <- function(events, marker, phase) {
  required <- c(
    "target_variable", "event_method", "affected_predictor_code", "events_n"
  )
  if (!is.data.frame(events) || !all(required %in% names(events))) {
    stop("The aggregate MICE event table is invalid.", call. = FALSE)
  }
  empty <- data.frame(
    marker = character(), phase = character(), target_variable = character(),
    event_method = character(), affected_predictor_code = character(),
    events_n = integer(), stringsAsFactors = FALSE
  )
  if (!nrow(events)) return(empty)
  rows <- lapply(seq_len(nrow(events)), function(i) {
    codes <- trimws(strsplit(
      as.character(events$affected_predictor_code[i]), ",", fixed = TRUE
    )[[1L]])
    codes <- unique(codes[nzchar(codes)])
    if (!length(codes)) {
      stop("A MICE event lacks an affected predictor code.", call. = FALSE)
    }
    data.frame(
      target_variable = events$target_variable[i],
      event_method = events$event_method[i],
      affected_predictor_code = codes,
      events_n = as.integer(events$events_n[i]),
      stringsAsFactors = FALSE
    )
  })
  expanded <- do.call(rbind, rows)
  key <- paste(
    expanded$target_variable, expanded$event_method,
    expanded$affected_predictor_code, sep = "\r"
  )
  totals <- rowsum(expanded$events_n, group = key, reorder = FALSE)
  first <- match(rownames(totals), key)
  output <- expanded[first, c(
    "target_variable", "event_method", "affected_predictor_code"
  ), drop = FALSE]
  output$events_n <- as.integer(totals[, 1L])
  rownames(output) <- NULL
  .p5_add_metadata(output, marker, phase)
}

.p5_run_driver_self_tests <- function() {
  trajectory_levels <- c(
    "2018_I__absorbed", "2018_D__absorbed",
    "2018_N__2018N_to_2020__2020_N",
    "2018_N__2018N_to_2020__2020_C",
    "2018_C__2015N_to_2020_after_C_M_U__2020_I",
    "2018_M__2015N_to_2020_after_C_M_U__2020_D",
    "2018_U__2015N_to_2020_after_C_M_U__2020_M"
  )
  participant <- data.frame(
    event_state_history_trajectory = factor(
      trajectory_levels, levels = trajectory_levels
    ),
    exposure_z = seq_along(trajectory_levels),
    landmark_cognition_2015 = seq_along(trajectory_levels) + 10,
    visit_time_years_2018 = rep(3, length(trajectory_levels)),
    visit_time_years_2020 = rep(5, length(trajectory_levels)),
    stringsAsFactors = FALSE
  )
  preparation <- structure(
    list(
      participant_data = participant,
      predictor_columns = c(
        "exposure_z", "landmark_cognition_2015",
        "event_state_history_trajectory", "visit_time_years_2018",
        "visit_time_years_2020"
      )
    ),
    class = c("charls_event_imputation_prep", "list")
  )
  design <- .p5_event_mi_design(preparation, "synthetic", "test")
  invalid_binary_flag <- local({
    name <- "CHARLS_EVENT_SYNTHETIC_FLAG_SELFTEST"
    old <- Sys.getenv(name, unset = NA_character_)
    on.exit({
      if (is.na(old)) {
        Sys.unsetenv(name)
      } else {
        do.call(Sys.setenv, stats::setNames(list(old), name))
      }
    }, add = TRUE)
    do.call(Sys.setenv, stats::setNames(list("TRUE"), name))
    try(.p5_binary_environment_flag(name), silent = TRUE)
  })
  stopifnot(
    !"event_state_history_trajectory" %in% design$predictor_columns,
    all(c(
      "event_state_2018_auxiliary",
      "event_state_2020_or_absorbed_auxiliary"
    ) %in% design$predictor_columns),
    sum(design$trajectory_counts$participants_n) == nrow(participant),
    sum(design$transition_counts$participants_n) == nrow(participant),
    all(tapply(
      design$auxiliary_counts$participants_n,
      design$auxiliary_counts$auxiliary, sum
    ) == nrow(participant)),
    all(c("Mstar", "U") %in% design$auxiliary_counts$state_code),
    nrow(design$dictionary) == length(design$predictor_columns),
    isFALSE(design$contract$original_joint_trajectory_used_in_strict_MI),
    isTRUE(design$contract$
      C_and_M_collapsed_to_model_aligned_Mstar_for_MI_only),
    isTRUE(design$contract$U_retained_as_separate_MI_auxiliary_state),
    isTRUE(design$contract$raw_C_M_U_preserved_in_event_spine_and_model),
    length(formals(.ep_numeric)) == 1L,
    length(formals(get(
      ".ep_numeric", envir = .p5_event_prep_env, inherits = FALSE
    ))) == 3L,
    identical(
      .p5_cluster_robust_method,
      paste(
        "sandwich::vcovCL one-way communityID-cluster HC1",
        "(cadjust=TRUE, fix=FALSE)"
      )
    ),
    identical(
      .p5_participant_cluster_robust_sensitivity_method,
      paste(
        "sandwich::vcovCL one-way participant-cluster HC1 sensitivity",
        "(cadjust=TRUE, fix=FALSE)"
      )
    ),
    bootstrap_workers %in% c(1L, 4L),
    identical(
      bootstrap_backend,
      if (bootstrap_workers == 1L) "serial" else "psock"
    ),
    identical(formals(bootstrap_event_2020_risks)$workers, 1L),
    identical(formals(bootstrap_event_2020_risks)$community, "communityID"),
    identical(
      deparse(formals(bootstrap_event_2020_risks)$backend),
      "c(\"serial\", \"psock\")"
    ),
    inherits(invalid_binary_flag, "try-error")
  )
  synthetic_continuous_release <- data.frame(
    marker = c("CHG-WC", "CHG-CVAI"),
    family_member = c(
      "CHG-WC B-continuous exposure-by-time",
      "CHG-CVAI B-continuous exposure-by-time"
    ),
    multiplicity_role = c(
      "single confirmatory test; outside key-secondary Holm family",
      "key-secondary Holm family member 1"
    ),
    single_confirmatory_test = c(TRUE, FALSE),
    included_in_key_secondary_holm = c(FALSE, TRUE),
    p_value = c(0.886979241074491, 0.996136534894372),
    stringsAsFactors = FALSE
  )
  synthetic_beta <- data.frame(
    marker = c("CHG-CVAI", "CHG-WC"),
    inference_role = "primary",
    inference_variant = "community_cluster_robust_primary",
    cluster_level = "community",
    within_imputation_variance_method = .p5_cluster_robust_method,
    coefficient = "I_vs_N_exposure",
    p_value = c(0.30, 0.20),
    stringsAsFactors = FALSE
  )
  synthetic_family <- .p5_holm_family(
    synthetic_beta, synthetic_continuous_release, "test"
  )
  old_wrong_family <- synthetic_family
  old_wrong_family$family_member[1L] <-
    "CHG-WC B-continuous exposure-by-time"
  old_wrong_family$marker[1L] <- "CHG-WC"
  old_wrong_family_error <- try(
    .p5_validate_holm_family(old_wrong_family), silent = TRUE
  )
  shrunk_family_error <- try(
    .p5_validate_holm_family(
      synthetic_family[-3L, , drop = FALSE]
    ),
    silent = TRUE
  )
  reordered_family_error <- try(
    .p5_validate_holm_family(
      synthetic_family[c(2L, 1L, 3L), , drop = FALSE]
    ),
    silent = TRUE
  )
  old_release <- synthetic_continuous_release[1L, , drop = FALSE]
  old_release_error <- try(
    .p5_holm_family(synthetic_beta, old_release, "test"), silent = TRUE
  )
  missing_event_error <- try(
    .p5_holm_family(
      synthetic_beta[synthetic_beta$marker == "CHG-WC", , drop = FALSE],
      synthetic_continuous_release, "test"
    ),
    silent = TRUE
  )
  participant_primary <- synthetic_beta
  participant_primary$inference_variant <-
    "participant_cluster_robust_sensitivity"
  participant_primary$cluster_level <- "participant"
  participant_primary$within_imputation_variance_method <-
    .p5_participant_cluster_robust_sensitivity_method
  participant_primary_error <- try(
    .p5_holm_family(
      participant_primary, synthetic_continuous_release, "test"
    ),
    silent = TRUE
  )
  valid_report_text <- c(
    "## Single confirmatory result (outside Holm family)",
    paste(
      "- CHG-WC B-continuous exposure-by-time: estimate 0.002427",
      "(95% CI [-0.031258 to 0.036111]); raw p=0.886979."
    ),
    "## Fixed unconditional key-secondary Holm family",
    "- 1. CHG-CVAI B-continuous exposure-by-time: raw p=0.996137.",
    paste(
      "The family is fixed at three tests, is never shrunk, and runs regardless",
      "of the confirmatory result. CHG-CVAI continuous is member 1; the CHG-WC",
      "confirmatory continuous p-value is excluded."
    )
  )
  .p5_validate_multiplicity_report_text(valid_report_text)
  valid_community_report_text <- c(
    "Community-cluster HC1 variance is primary.",
    paste(
      "Participant-cluster HC1 and multinom observed-Hessian variances",
      "are sensitivities only."
    ),
    "## Whole-community pairs bootstrap",
    "The community-position draw SHA-256 is aggregate-only."
  )
  .p5_validate_community_report_text(valid_community_report_text)
  old_participant_primary_report_error <- try(
    .p5_validate_community_report_text(c(
      valid_community_report_text,
      "Participant-cluster robust variance is primary."
    )),
    silent = TRUE
  )
  old_report_text <- c(
    valid_report_text,
    paste(
      "The CHG-CVAI continuous-model p-value",
      "is not a family member."
    )
  )
  old_report_text_error <- try(
    .p5_validate_multiplicity_report_text(old_report_text), silent = TRUE
  )
  old_first_report_text <- sub(
    "- 1. CHG-CVAI B-continuous exposure-by-time",
    "- 1. CHG-WC B-continuous exposure-by-time",
    valid_report_text,
    fixed = TRUE
  )
  old_first_report_text_error <- try(
    .p5_validate_multiplicity_report_text(old_first_report_text), silent = TRUE
  )
  missing_ci_report_text_error <- try(
    .p5_validate_multiplicity_report_text(
      valid_report_text[!grepl("95% CI", valid_report_text, fixed = TRUE)]
    ),
    silent = TRUE
  )
  missing_p_report_text <- sub(
    "raw p=0.886979", "raw p unavailable", valid_report_text, fixed = TRUE
  )
  missing_p_report_text_error <- try(
    .p5_validate_multiplicity_report_text(missing_p_report_text), silent = TRUE
  )
  stopifnot(
    identical(
      as.character(synthetic_family$family_member),
      c(
        "CHG-CVAI B-continuous exposure-by-time",
        "CHG-WC B-event robust beta_I",
        "CHG-CVAI B-event robust beta_I"
      )
    ),
    identical(
      .p5_numeric(synthetic_family$raw_p_value),
      c(0.996136534894372, 0.20, 0.30)
    ),
    all(synthetic_family$chg_cvai_continuous_p_included %in% TRUE),
    all(synthetic_family$chg_wc_confirmatory_p_included %in% FALSE),
    all(synthetic_family$family_run_unconditionally %in% TRUE),
    all(synthetic_family$confirmatory_result_used_as_gate %in% FALSE),
    !any(.p5_numeric(synthetic_family$raw_p_value) ==
           0.886979241074491),
    inherits(old_wrong_family_error, "try-error"),
    inherits(shrunk_family_error, "try-error"),
    inherits(reordered_family_error, "try-error"),
    inherits(old_release_error, "try-error"),
    inherits(missing_event_error, "try-error"),
    inherits(participant_primary_error, "try-error"),
    inherits(old_report_text_error, "try-error"),
    inherits(old_first_report_text_error, "try-error"),
    inherits(missing_ci_report_text_error, "try-error"),
    inherits(missing_p_report_text_error, "try-error"),
    inherits(old_participant_primary_report_error, "try-error")
  )
  adversarial <- preparation
  adversarial$participant_data$event_state_history_trajectory <- factor(
    c("invalid_trajectory", trajectory_levels[-1L])
  )
  malformed <- try(
    .p5_event_mi_design(adversarial, "synthetic", "test"), silent = TRUE
  )
  stopifnot(inherits(malformed, "try-error"))
  expanded_events <- .p5_expand_mice_event_codes(
    data.frame(
      target_variable = "synthetic_target", event_method = "logreg",
      affected_predictor_code = "code_C, code_Mstar", events_n = 2L,
      stringsAsFactors = FALSE
    ),
    "synthetic", "test"
  )
  stopifnot(
    nrow(expanded_events) == 2L,
    identical(expanded_events$affected_predictor_code,
              c("code_C", "code_Mstar")),
    identical(expanded_events$events_n, c(2L, 2L))
  )
  synthetic_risk <- list(
    state_risks = data.frame(
      exposure_z = rep(c(0, 1), each = 4L),
      state = rep(c("I", "D", "M*", "N"), 2L),
      risk = c(0.2, 0.1, 0.3, 0.4, 0.3, 0.1, 0.2, 0.4),
      stringsAsFactors = FALSE
    ),
    impairment_contrast = data.frame(
      estimand = "2020 first-detected impairment",
      risk_z0 = 0.2, risk_z1 = 0.3,
      risk_difference_z1_minus_z0 = NA_real_,
      risk_ratio_z1_over_z0 = NA_real_,
      stringsAsFactors = FALSE
    )
  )
  repaired <- .p5_finalize_impairment_contrast(
    synthetic_risk, "synthetic", "test"
  )
  stopifnot(
    abs(repaired$point_risk$impairment_contrast$
          risk_difference_z1_minus_z0 - 0.1) < 1e-12,
    abs(repaired$point_risk$impairment_contrast$
          risk_ratio_z1_over_z0 - 1.5) < 1e-12,
    isTRUE(repaired$contract$recomputed_from_pooled_I_state_risks)
  )
  invisible(TRUE)
}

.p5_finalize_impairment_contrast <- function(point_risk, marker, phase) {
  if (!is.list(point_risk) ||
      !all(c("state_risks", "impairment_contrast") %in% names(point_risk)) ||
      !is.data.frame(point_risk$state_risks) ||
      !is.data.frame(point_risk$impairment_contrast) ||
      nrow(point_risk$impairment_contrast) != 1L) {
    stop("The MI-standardized risk object is invalid.", call. = FALSE)
  }
  impairment <- point_risk$state_risks[
    point_risk$state_risks$state == "I", , drop = FALSE
  ]
  risk_at <- function(z) {
    value <- .p5_numeric(impairment$risk[impairment$exposure_z == z])
    if (length(value) != 1L || !is.finite(value) || value <= 0 || value >= 1) {
      stop("A pooled standardized impairment risk is invalid.", call. = FALSE)
    }
    value
  }
  risk_z0 <- risk_at(0)
  risk_z1 <- risk_at(1)
  original_columns <- c(
    "risk_z0", "risk_z1", "risk_difference_z1_minus_z0",
    "risk_ratio_z1_over_z0"
  )
  original_finite <- all(original_columns %in%
                           names(point_risk$impairment_contrast)) &&
    all(vapply(
      point_risk$impairment_contrast[, intersect(
        original_columns, names(point_risk$impairment_contrast)
      ), drop = FALSE],
      function(value) all(is.finite(.p5_numeric(value))), logical(1L)
    ))
  point_risk$impairment_contrast$risk_z0 <- risk_z0
  point_risk$impairment_contrast$risk_z1 <- risk_z1
  point_risk$impairment_contrast$risk_difference_z1_minus_z0 <-
    risk_z1 - risk_z0
  point_risk$impairment_contrast$risk_ratio_z1_over_z0 <- risk_z1 / risk_z0
  contract <- data.frame(
    marker = marker,
    phase = phase,
    source = "MI-pooled standardized four-state modeled non-U risks",
    risk_difference_formula = "risk_z1_I - risk_z0_I",
    risk_ratio_formula = "risk_z1_I / risk_z0_I",
    recomputed_from_pooled_I_state_risks = TRUE,
    module_contrast_row_originally_all_finite = original_finite,
    participant_rows_returned = FALSE,
    stringsAsFactors = FALSE
  )
  list(point_risk = point_risk, contract = contract)
}

.p5_beta_rows <- function(fit, marker, phase, imputation) {
  make_row <- function(table, role, variant) {
    data.frame(
      marker = marker,
      phase = phase,
      imputation = as.integer(imputation),
      coefficient = "I_vs_N_exposure",
      contrast = .p5_scalar(table, "contrast", "I vs N"),
      inference_role = role,
      inference_variant = .p5_scalar(table, "inference_variant", variant),
      cluster_level = .p5_scalar(table, "cluster_level", "not_clustered"),
      variance_method = .p5_scalar(table, "variance_method", ""),
      estimate = .p5_numeric(.p5_scalar(table, "estimate")),
      variance = .p5_numeric(.p5_scalar(table, "variance")),
      std_error = .p5_numeric(.p5_scalar(table, "std_error")),
      df = .p5_numeric(.p5_scalar(table, "df")),
      statistic = .p5_numeric(.p5_scalar(table, "statistic")),
      p_value = .p5_numeric(.p5_scalar(table, "p_value")),
      conf_low = .p5_numeric(.p5_scalar(table, "conf_low")),
      conf_high = .p5_numeric(.p5_scalar(table, "conf_high")),
      odds_ratio = .p5_numeric(.p5_scalar(table, "odds_ratio")),
      odds_ratio_conf_low =
        .p5_numeric(.p5_scalar(table, "odds_ratio_conf_low")),
      odds_ratio_conf_high =
        .p5_numeric(.p5_scalar(table, "odds_ratio_conf_high")),
      community_clusters_n = as.integer(.p5_scalar(
        table, "community_clusters_n"
      )),
      community_cluster_size_min_n = as.integer(.p5_scalar(
        table, "community_cluster_size_min_n"
      )),
      community_cluster_size_max_n = as.integer(.p5_scalar(
        table, "community_cluster_size_max_n"
      )),
      participant_clusters_n = as.integer(.p5_scalar(
        table, "participant_clusters_n"
      )),
      complete_data_df = .p5_numeric(
        .p5_scalar(table, "complete_data_df")
      ),
      community_labels_returned = FALSE,
      participant_ids_returned = FALSE,
      participant_scores_returned = FALSE,
      participant_rows_returned = FALSE,
      stringsAsFactors = FALSE
    )
  }
  rbind(
    make_row(
      fit$primary_I_vs_N_exposure, "primary",
      "community_cluster_robust_primary"
    ),
    make_row(
      fit$participant_I_vs_N_exposure_sensitivity, "sensitivity",
      "participant_cluster_robust_sensitivity"
    ),
    make_row(
      fit$primary_I_vs_N_exposure_model_based_sensitivity,
      "sensitivity", "model_based_hessian_sensitivity"
    )
  )
}

.p5_fit_marker <- function(
    marker, exposure_column, seed, bootstrap_seed, m, maxit, B, phase,
    bootstrap_workers, membership, exposure_panel, b_event_person_period) {
  marker_started <- proc.time()[["elapsed"]]
  standardization <- derive_b_landmark_exposure_standardization(
    membership = membership,
    exposure_panel = exposure_panel,
    marker = marker,
    exposure_column = exposure_column
  )
  preparation <- prepare_b_event_imputation_frame(
    b_event_person_period = b_event_person_period,
    standardization = standardization,
    marker = marker
  )
  mi_design <- .p5_event_mi_design(preparation, marker, phase)
  diagnostic_events <- data.frame(
    target_variable = character(), event_method = character(),
    affected_predictor_code = character(), events_n = integer(),
    stringsAsFactors = FALSE
  )
  diagnostic_code_counts <- .p5_expand_mice_event_codes(
    diagnostic_events, marker, phase
  )
  diagnostic_summary <- data.frame(
    marker = marker,
    phase = phase,
    diagnostic_design = "original_joint_trajectory",
    diagnostic_run = phase == "pilot",
    imputations_m = if (phase == "pilot") m else NA_integer_,
    iterations_n = if (phase == "pilot") maxit else NA_integer_,
    logged_events_n = NA_integer_,
    target_variables_n = NA_integer_,
    affected_predictor_codes_n = NA_integer_,
    strict_design = "split_marginal_state_auxiliaries_mstar_v2",
    stringsAsFactors = FALSE
  )
  if (phase == "pilot") {
    diagnostic_imputed <- suppressWarnings(run_locked_covariate_imputation(
      participant_data = preparation$participant_data,
      impute_columns = preparation$impute_columns,
      predictor_columns = preparation$predictor_columns,
      id_column = preparation$id_column,
      id_columns = preparation$id_columns,
      m = m,
      maxit = maxit,
      seed = as.integer(seed + 7000L),
      logged_events = "report",
      add_protected_missing_indicators =
        preparation$imputation_options$add_protected_missing_indicators,
      standardize_numeric_predictors =
        preparation$imputation_options$standardize_numeric_predictors,
      ridge = 1e-4
    ))
    diagnostic_events <- diagnostic_imputed$logged_event_summary
    names(diagnostic_events)[match(
      c("method", "affected_variable", "n"), names(diagnostic_events)
    )] <- c("event_method", "affected_predictor_code", "events_n")
    diagnostic_code_counts <- .p5_expand_mice_event_codes(
      diagnostic_events, marker, phase
    )
    diagnostic_summary$logged_events_n <-
      diagnostic_imputed$diagnostics$logged_events_n
    diagnostic_summary$target_variables_n <-
      length(unique(diagnostic_events$target_variable))
    diagnostic_summary$affected_predictor_codes_n <-
      length(unique(diagnostic_code_counts$affected_predictor_code))
    rm(diagnostic_imputed)
    invisible(gc())
  }
  strict_imputation <- function() run_locked_covariate_imputation(
    participant_data = mi_design$participant_data,
    impute_columns = preparation$impute_columns,
    predictor_columns = mi_design$predictor_columns,
    id_column = preparation$id_column,
    id_columns = preparation$id_columns,
    m = m,
    maxit = maxit,
    seed = seed,
    logged_events = if (phase == "pilot") "report" else "error",
    add_protected_missing_indicators =
      preparation$imputation_options$add_protected_missing_indicators,
    standardize_numeric_predictors =
      preparation$imputation_options$standardize_numeric_predictors,
    ridge = 1e-4
  )
  imputed <- if (phase == "pilot") {
    suppressWarnings(strict_imputation())
  } else {
    strict_imputation()
  }
  if (imputed$diagnostics$logged_events_n > 0L) {
    strict_events <- imputed$logged_event_summary
    names(strict_events)[match(
      c("method", "affected_variable", "n"), names(strict_events)
    )] <- c("event_method", "affected_predictor_code", "events_n")
    diagnostic_result <- list(
      source_qc = .p5_add_metadata(preparation$aggregate_qc, marker, phase),
      mi_auxiliary_design_contract = mi_design$contract,
      mi_auxiliary_dictionary =
        .p5_add_metadata(mi_design$dictionary, marker, phase),
      original_trajectory_counts = mi_design$trajectory_counts,
      split_state_auxiliary_counts = mi_design$auxiliary_counts,
      state_transition_counts = mi_design$transition_counts,
      original_trajectory_mice_diagnostic_summary = diagnostic_summary,
      original_trajectory_mice_events =
        .p5_add_metadata(diagnostic_events, marker, phase),
      original_trajectory_mice_code_counts = diagnostic_code_counts,
      imputation_diagnostics =
        .p5_add_metadata(imputed$diagnostics, marker, phase),
      imputation_logged_events =
        .p5_add_metadata(strict_events, marker, phase),
      marker_gates = .p5_gate(
        marker, phase, "strict split-state MI has zero logged events",
        FALSE, imputed$diagnostics$logged_events_n, 0L
      ),
      runtime = data.frame(
        marker = marker, phase = phase, imputations_m = m,
        iterations_n = maxit, bootstrap_replicates_B = B,
        elapsed_seconds = .p5_elapsed(marker_started),
        stringsAsFactors = FALSE
      )
    )
    for (name in names(diagnostic_result)) {
      .p5_assert_aggregate(diagnostic_result[[name]], name)
    }
    rm(
      standardization, preparation, mi_design, diagnostic_events,
      diagnostic_code_counts,
      diagnostic_summary, strict_imputation, strict_events, imputed
    )
    invisible(gc())
    return(diagnostic_result)
  }
  original_trajectory <- preparation$participant_data[, c(
    preparation$id_column, mi_design$trajectory_name
  ), drop = FALSE]
  for (i in seq_along(imputed$completed)) {
    completed_id <- as.character(
      imputed$completed[[i]][[preparation$id_column]]
    )
    original_id <- as.character(
      original_trajectory[[preparation$id_column]]
    )
    index <- match(completed_id, original_id)
    if (anyNA(index) || anyDuplicated(completed_id) ||
        length(index) != nrow(original_trajectory)) {
      stop("Completed MI participants do not reproduce the event MI key set.",
           call. = FALSE)
    }
    imputed$completed[[i]][[mi_design$trajectory_name]] <-
      original_trajectory[[mi_design$trajectory_name]][index]
  }
  completed <- attach_event_covariate_imputations(
    b_event_person_period, imputed, preparation
  )
  fits <- lapply(completed, function(data) {
    fit_event_multinomial(
      data = data,
      standardization = standardization,
      factor_level_contract = preparation$factor_level_contract,
      missing_covariates = "fail"
    )
  })

  per_imputation_beta <- do.call(rbind, lapply(seq_along(fits), function(i) {
    .p5_beta_rows(fits[[i]], marker, phase, i)
  }))
  fit_diagnostics <- do.call(rbind, lapply(seq_along(fits), function(i) {
    .p5_add_metadata(fits[[i]]$fit_diagnostics, marker, phase, i)
  }))
  fit_state_qc <- do.call(rbind, lapply(seq_along(fits), function(i) {
    .p5_add_metadata(fits[[i]]$state_qc, marker, phase, i)
  }))
  fit_history_qc <- do.call(rbind, lapply(seq_along(fits), function(i) {
    .p5_add_metadata(fits[[i]]$history_outcome_qc, marker, phase, i)
  }))
  fit_binding <- do.call(rbind, lapply(seq_along(fits), function(i) {
    data.frame(
      marker = marker,
      phase = phase,
      imputation = i,
      predictor_fingerprint_schema =
        fits[[i]]$predictor_data_fingerprint$schema,
      predictor_sha256 = fits[[i]]$predictor_data_fingerprint$digest,
      mi_core_fingerprint_schema = fits[[i]]$mi_core_fingerprint$schema,
      mi_core_sha256 = fits[[i]]$mi_core_fingerprint$digest,
      community_spine_fingerprint_schema =
        fits[[i]]$community_spine_fingerprint$schema,
      community_spine_sha256 =
        fits[[i]]$community_spine_fingerprint$digest,
      communities_n = fits[[i]]$community_spine_fingerprint$communities_n,
      participants_per_community_min_n =
        fits[[i]]$community_spine_fingerprint$
          participants_per_community_min_n,
      participants_per_community_max_n =
        fits[[i]]$community_spine_fingerprint$
          participants_per_community_max_n,
      community_labels_returned = FALSE,
      participant_keys_returned = FALSE,
      participant_rows_returned = FALSE,
      stringsAsFactors = FALSE
    )
  }))

  pooled_bundle <- pool_event_I_vs_N_exposure_inference(fits)
  pooled_primary <- .p5_add_metadata(
    pooled_bundle$primary_community_cluster_robust, marker, phase
  )
  pooled_participant_sensitivity <- .p5_add_metadata(
    pooled_bundle$participant_cluster_robust_sensitivity, marker, phase
  )
  pooled_hessian_sensitivity <- .p5_add_metadata(
    pooled_bundle$model_based_hessian_sensitivity, marker, phase
  )
  pooled_beta <- rbind(
    pooled_primary, pooled_participant_sensitivity,
    pooled_hessian_sensitivity
  )
  rownames(pooled_beta) <- NULL

  point_risk <- standardize_event_2020_risks_mi(fits, completed)
  finalized_contrast <- .p5_finalize_impairment_contrast(
    point_risk, marker, phase
  )
  point_risk <- finalized_contrast$point_risk
  point_contrast_contract <- finalized_contrast$contract
  rm(finalized_contrast)
  min_success_fraction <- 0.90
  min_success_n <- as.integer(ceiling(min_success_fraction * B))
  run_bootstrap <- function(workers) {
    bootstrap_event_2020_risks(
      datasets = completed,
      standardization = standardization,
      factor_level_contract = preparation$factor_level_contract,
      fits = fits,
      B = B,
      seed = bootstrap_seed,
      min_success_fraction = min_success_fraction,
      min_success_n = min_success_n,
      missing_covariates = "fail",
      community = "communityID",
      workers = as.integer(workers),
      backend = if (workers == 1L) "serial" else "psock"
    )
  }
  if (phase == "pilot") {
    serial_started <- proc.time()[["elapsed"]]
    serial_boot <- run_bootstrap(1L)
    serial_seconds <- .p5_elapsed(serial_started)
    psock_started <- proc.time()[["elapsed"]]
    psock_boot <- run_bootstrap(4L)
    psock_seconds <- .p5_elapsed(psock_started)
    bootstrap_execution_equivalence <- .p5_compare_bootstrap_backends(
      serial = serial_boot,
      psock = psock_boot,
      marker = marker,
      phase = phase,
      seed = bootstrap_seed,
      serial_seconds = serial_seconds,
      psock_seconds = psock_seconds,
      selected_workers = bootstrap_workers
    )
    boot <- if (bootstrap_workers == 1L) serial_boot else psock_boot
    rm(serial_boot, psock_boot)
  } else {
    if (bootstrap_workers != 4L) {
      stop(
        "Formal B=500 requires `CHARLS_EVENT_BOOTSTRAP_WORKERS=4`; ",
        "no formal bootstrap was started.", call. = FALSE
      )
    }
    psock_started <- proc.time()[["elapsed"]]
    boot <- run_bootstrap(4L)
    psock_seconds <- .p5_elapsed(psock_started)
    boot_diag_record <- boot$bootstrap_diagnostics
    bootstrap_execution_equivalence <- data.frame(
      marker = marker,
      phase = phase,
      comparison = paste(
        "formal single PSOCK workers=4 execution; same-process pilot",
        "serial-vs-PSOCK equivalence is prerequisite"
      ),
      equivalence_test_performed = FALSE,
      bootstrap_seed = as.integer(bootstrap_seed),
      workers_environment_variable_explicitly_set =
        bootstrap_workers_env_was_set,
      selected_backend = "psock",
      selected_workers_n = 4L,
      serial_workers_n = 1L,
      psock_workers_n = 4L,
      serial_elapsed_seconds = NA_real_,
      psock_elapsed_seconds = psock_seconds,
      observed_speedup_serial_over_psock = NA_real_,
      inferential_common_fields_exact = NA,
      bootstrap_summary_and_CI_exact = NA,
      failure_counts_exact = NA,
      point_standardization_exact = NA,
      paired_draw_sha256_exact = NA,
      module_sha256_exact = NA,
      runtime_contract_sha256_exact = NA,
      fit_attempt_counts_exact_and_closed =
        isTRUE(boot_diag_record$bootstrap_multinomial_fit_attempts_closed),
      master_precomputed_draws = isTRUE(boot_diag_record$
        master_precomputed_all_community_position_draws),
      result_order_restored_by_b =
        isTRUE(boot_diag_record$result_order_restored_by_b),
      worker_rng_used = isTRUE(boot_diag_record$worker_rng_used),
      resampling_unit = "community",
      community_labels_returned = FALSE,
      participant_ids_returned = FALSE,
      participant_rows_returned = FALSE,
      draw_positions_returned = FALSE,
      replicate_estimates_returned = FALSE,
      all_exact_equivalence_checks_passed = NA,
      stringsAsFactors = FALSE
    )
    rm(boot_diag_record)
  }
  bootstrap_mc <- .p5_bootstrap_mc_precision(
    boot$bootstrap_summary, marker, phase
  )

  assessable <- imputed$chain_summary$chain_assessment_available %in% TRUE
  robust_rows <- per_imputation_beta$inference_role == "primary" &
    per_imputation_beta$inference_variant ==
      "community_cluster_robust_primary"
  participant_sensitivity_rows <-
    per_imputation_beta$inference_role == "sensitivity" &
      per_imputation_beta$inference_variant ==
        "participant_cluster_robust_sensitivity"
  hessian_sensitivity_rows <-
    per_imputation_beta$inference_role == "sensitivity" &
      per_imputation_beta$inference_variant ==
        "model_based_hessian_sensitivity"
  state_sum <- tapply(
    point_risk$state_risks$risk,
    point_risk$state_risks$exposure_z, sum
  )
  boot_diag <- boot$bootstrap_diagnostics
  boot_summary <- boot$bootstrap_summary
  bootstrap_contrast <- boot_summary[
    boot_summary$estimand %in% c("I_risk_difference", "I_risk_ratio"),
    , drop = FALSE
  ]
  bootstrap_contrast <- bootstrap_contrast[match(
    c("I_risk_difference", "I_risk_ratio"), bootstrap_contrast$estimand
  ), , drop = FALSE]
  point_contrast <- point_risk$impairment_contrast
  bootstrap_point_matches <- nrow(bootstrap_contrast) == 2L &&
    !anyNA(bootstrap_contrast$estimand) &&
    abs(.p5_numeric(bootstrap_contrast$point_estimate[1L]) -
          .p5_numeric(point_contrast$risk_difference_z1_minus_z0)) < 1e-12 &&
    abs(.p5_numeric(bootstrap_contrast$point_estimate[2L]) -
          .p5_numeric(point_contrast$risk_ratio_z1_over_z0)) < 1e-12
  mi_precision <- .p5_numeric(
    pooled_primary$mi_monte_carlo_error_over_std_error
  )
  bootstrap_precision_finite <- all(vapply(
    bootstrap_mc[c(
      "mcse_mean_over_bootstrap_std_error",
      "mcse_std_error_over_bootstrap_std_error",
      "lower_endpoint_mc_span", "upper_endpoint_mc_span"
    )],
    function(x) all(is.finite(.p5_numeric(x))), logical(1L)
  ))
  formal_bootstrap_precision <- all(
    bootstrap_mc$formal_mean_mc_fraction_target_met %in% TRUE &
      bootstrap_mc$formal_std_error_mc_fraction_target_met %in% TRUE
  )
  production_flags <- if (phase == "formal") {
    isTRUE(boot_diag$locked_production_target_500_met) &&
      isTRUE(boot_diag$locked_primary_imputations_30_met)
  } else {
    !isTRUE(boot_diag$locked_production_target_500_met) &&
      !isTRUE(boot_diag$locked_primary_imputations_30_met)
  }
  backend_gate <- if (phase == "pilot") {
    nrow(bootstrap_execution_equivalence) == 1L &&
      isTRUE(bootstrap_execution_equivalence$equivalence_test_performed) &&
      isTRUE(bootstrap_execution_equivalence$
        all_exact_equivalence_checks_passed)
  } else {
    identical(boot_diag$bootstrap_backend, "psock") &&
      boot_diag$bootstrap_workers_used_n == 4L &&
      boot_diag$psock_workers_initialized_n == 4L
  }
  gates <- do.call(rbind, list(
    .p5_gate(
      marker, phase, "participant-wide covariate-only MI preparation",
      isTRUE(preparation$specification$
        targets_are_exactly_13_baseline_covariates) &&
        !isTRUE(preparation$specification$exposure_imputed) &&
        !isTRUE(preparation$specification$cognition_imputed) &&
        !isTRUE(preparation$specification$death_or_impairment_imputed) &&
        !isTRUE(preparation$specification$eligibility_imputed),
      preparation$aggregate_qc$participants_n,
      "locked B-event participants; only 13 baseline covariates imputed"
    ),
    .p5_gate(
      marker, phase, "prespecified split state auxiliary MI design",
      identical(
        mi_design$contract$design_version,
        "split_marginal_state_auxiliaries_mstar_v2"
      ) &&
        !mi_design$trajectory_name %in% mi_design$predictor_columns &&
        all(c(
          "event_state_2018_auxiliary",
          "event_state_2020_or_absorbed_auxiliary"
        ) %in% mi_design$predictor_columns) &&
        all(mi_design$predictor_columns %in% imputed$roles$variable) &&
        all(imputed$roles$role[
          match(mi_design$predictor_columns, imputed$roles$variable)
        ] == "protected_predictor") &&
        isFALSE(mi_design$contract$
          covariate_or_exposure_values_used_to_choose_split) &&
        isTRUE(mi_design$contract$
          C_and_M_collapsed_to_model_aligned_Mstar_for_MI_only) &&
        isTRUE(mi_design$contract$
          raw_C_M_U_preserved_in_event_spine_and_model),
      mi_design$contract$design_version,
      paste(
        "split_marginal_state_auxiliaries_mstar_v2; C+M=Mstar for MI only;",
        "U separate; raw C/M/U retained in model"
      )
    ),
    .p5_gate(
      marker, phase, "exact MI configuration",
      imputed$diagnostics$imputations_n == m &&
        imputed$diagnostics$iterations_n == maxit &&
        imputed$diagnostics$targets_n == 13L,
      paste(imputed$diagnostics$imputations_n,
            imputed$diagnostics$iterations_n, sep = "/"),
      paste(m, maxit, sep = "/")
    ),
    .p5_gate(
      marker, phase, "MI completed without target missingness or changes",
      imputed$diagnostics$logged_events_n == 0L &&
        isTRUE(imputed$diagnostics$completed_without_missing_targets) &&
        isTRUE(imputed$diagnostics$observed_values_unchanged) &&
        nrow(imputed$logged_event_summary) == 0L &&
        length(completed) == m,
      paste(imputed$diagnostics$logged_events_n, length(completed), sep = "/"),
      paste(0L, m, sep = "/")
    ),
    .p5_gate(
      marker, phase, "all assessable MI chains finite",
      any(assessable) &&
        all(imputed$chain_summary$all_chain_statistics_finite[assessable] %in%
              TRUE),
      sum(assessable), "at least one assessable; all finite"
    ),
    .p5_gate(
      marker, phase, "all multinomial fits converged cleanly",
      length(fits) == m && nrow(fit_diagnostics) == m &&
        all(fit_diagnostics$converged %in% TRUE) &&
        all(.p5_numeric(fit_diagnostics$warnings_n) == 0) &&
        all(fit_diagnostics$possible_separation %in% FALSE) &&
        all(.p5_numeric(fit_diagnostics$hessian_min_eigenvalue) > 0) &&
        all(is.finite(.p5_numeric(
          fit_diagnostics$hessian_condition_number
        ))),
      nrow(fit_diagnostics), m
    ),
    .p5_gate(
      marker, phase, "community-cluster robust beta_I primary valid",
      sum(robust_rows) == m &&
        all(is.finite(.p5_numeric(per_imputation_beta$estimate[robust_rows]))) &&
        all(.p5_numeric(per_imputation_beta$variance[robust_rows]) > 0) &&
        all(.p5_numeric(
          per_imputation_beta$community_clusters_n[robust_rows]
        ) > 1) &&
        all(.p5_numeric(per_imputation_beta$complete_data_df[robust_rows]) ==
              .p5_numeric(
                per_imputation_beta$community_clusters_n[robust_rows]
              ) - 1) &&
        all(per_imputation_beta$cluster_level[robust_rows] == "community") &&
        all(per_imputation_beta$inference_variant[robust_rows] ==
              "community_cluster_robust_primary") &&
        all(per_imputation_beta$variance_method[robust_rows] ==
              .p5_cluster_robust_method) &&
        all(!per_imputation_beta$community_labels_returned[robust_rows]) &&
        all(!per_imputation_beta$participant_ids_returned[robust_rows]) &&
        all(!per_imputation_beta$participant_scores_returned[robust_rows]) &&
        all(!per_imputation_beta$participant_rows_returned[robust_rows]),
      sum(robust_rows), m
    ),
    .p5_gate(
      marker, phase, "participant-cluster beta_I sensitivity retained",
      sum(participant_sensitivity_rows) == m &&
        all(is.finite(.p5_numeric(
          per_imputation_beta$estimate[participant_sensitivity_rows]
        ))) &&
        all(.p5_numeric(
          per_imputation_beta$variance[participant_sensitivity_rows]
        ) > 0) &&
        all(.p5_numeric(
          per_imputation_beta$participant_clusters_n[
            participant_sensitivity_rows
          ]
        ) > 1) &&
        all(per_imputation_beta$cluster_level[
          participant_sensitivity_rows
        ] == "participant") &&
        all(per_imputation_beta$variance_method[
          participant_sensitivity_rows
        ] == .p5_participant_cluster_robust_sensitivity_method),
      sum(participant_sensitivity_rows), m
    ),
    .p5_gate(
      marker, phase, "model-based Hessian beta_I sensitivity retained",
      sum(hessian_sensitivity_rows) == m &&
        all(is.finite(.p5_numeric(
          per_imputation_beta$estimate[hessian_sensitivity_rows]
        ))) &&
        all(.p5_numeric(
          per_imputation_beta$variance[hessian_sensitivity_rows]
        ) > 0) &&
        all(per_imputation_beta$variance_method[hessian_sensitivity_rows] ==
              "multinom observed-Hessian model-based"),
      sum(hessian_sensitivity_rows), m
    ),
    .p5_gate(
      marker, phase, "cross-MI core binding invariant",
      length(unique(fit_binding$mi_core_sha256)) == 1L &&
        all(!fit_binding$participant_keys_returned) &&
        all(!fit_binding$participant_rows_returned),
      length(unique(fit_binding$mi_core_sha256)), 1L
    ),
    .p5_gate(
      marker, phase, "cross-MI community spine invariant",
      length(unique(fit_binding$community_spine_sha256)) == 1L &&
        all(fit_binding$community_spine_fingerprint_schema ==
              "charls_event_community_spine_v1") &&
        length(unique(fit_binding$communities_n)) == 1L &&
        all(.p5_numeric(fit_binding$communities_n) >= 2L) &&
        length(unique(fit_binding$participants_per_community_min_n)) == 1L &&
        length(unique(fit_binding$participants_per_community_max_n)) == 1L &&
        all(!fit_binding$community_labels_returned),
      length(unique(fit_binding$community_spine_sha256)), 1L
    ),
    .p5_gate(
      marker, phase, "Barnard-Rubin community-primary beta_I pooling valid",
      nrow(pooled_primary) == 1L &&
        pooled_primary$imputations_m == m &&
        pooled_primary$inference_role == "primary" &&
        pooled_primary$inference_variant ==
          "community_cluster_robust_primary" &&
        pooled_primary$cluster_level == "community" &&
        pooled_primary$within_imputation_variance_method ==
          .p5_cluster_robust_method &&
        .p5_numeric(pooled_primary$community_clusters_min_n) >= 2L &&
        .p5_numeric(pooled_primary$complete_data_df) ==
          .p5_numeric(pooled_primary$community_clusters_min_n) - 1L &&
        is.finite(.p5_numeric(pooled_primary$estimate)) &&
        .p5_numeric(pooled_primary$total_variance) > 0 &&
        .p5_numeric(pooled_primary$df) > 0 &&
        .p5_numeric(pooled_primary$df) <=
          .p5_numeric(pooled_primary$complete_data_df) &&
        .p5_numeric(pooled_primary$fraction_missing_information) >= 0 &&
        .p5_numeric(pooled_primary$fraction_missing_information) <= 1 &&
        is.finite(mi_precision),
      pooled_primary$imputations_m, m
    ),
    .p5_gate(
      marker, phase, "pooled beta_I sensitivities remain nonprimary",
      nrow(pooled_participant_sensitivity) == 1L &&
        nrow(pooled_hessian_sensitivity) == 1L &&
        pooled_participant_sensitivity$inference_role == "sensitivity" &&
        pooled_hessian_sensitivity$inference_role == "sensitivity" &&
        pooled_participant_sensitivity$inference_variant ==
          "participant_cluster_robust_sensitivity" &&
        pooled_hessian_sensitivity$inference_variant ==
          "model_based_hessian_sensitivity" &&
        pooled_participant_sensitivity$cluster_level == "participant" &&
        pooled_hessian_sensitivity$cluster_level == "not_clustered",
      "2 sensitivity rows", "participant HC1 and Hessian only"
    ),
    .p5_gate(
      marker, phase, "standardized four-state modeled non-U risks valid",
      nrow(point_risk$state_risks) == 8L &&
        all(point_risk$state_risks$risk >= 0 &
              point_risk$state_risks$risk <= 1) &&
        all(abs(state_sum - 1) < 1e-10) &&
        nrow(point_risk$impairment_contrast) == 1L &&
        all(vapply(
          point_risk$impairment_contrast[, c(
            "risk_z0", "risk_z1", "risk_difference_z1_minus_z0",
            "risk_ratio_z1_over_z0"
          ), drop = FALSE],
          function(value) all(is.finite(.p5_numeric(value))),
          logical(1L)
        )) &&
        point_risk$impairment_contrast$risk_ratio_z1_over_z0 > 0 &&
        bootstrap_point_matches,
      nrow(point_risk$state_risks), 8L
    ),
    .p5_gate(
      marker, phase, "paired whole-community bootstrap contract and privacy",
      boot_diag$requested_replicates_B == B &&
        boot_diag$imputations_m == m &&
        identical(boot_diag$resampling_unit, "community") &&
        isTRUE(boot_diag$whole_community_resampling) &&
        boot_diag$communities_in_sampling_spine_n >= 2L &&
        boot_diag$communities_sampled_per_replicate_n ==
          boot_diag$communities_in_sampling_spine_n &&
        boot_diag$participants_per_community_min_n >= 1L &&
        boot_diag$participants_per_community_max_n >=
          boot_diag$participants_per_community_min_n &&
        isTRUE(boot_diag$
          all_participants_and_period_rows_within_sampled_community_retained) &&
        isTRUE(boot_diag$paired_draw_reused_across_imputations) &&
        isTRUE(boot_diag$frozen_exposure_standardization_reused) &&
        isTRUE(boot_diag$frozen_factor_levels_reused) &&
        boot_diag$point_multinomial_fits_performed_n == 0L &&
        isTRUE(boot_diag$master_precomputed_all_community_position_draws) &&
        boot_diag$precomputed_draws_n == B &&
        isTRUE(boot_diag$result_b_index_carried_internally) &&
        isTRUE(boot_diag$result_order_restored_by_b) &&
        !isTRUE(boot_diag$worker_rng_used) &&
        isTRUE(boot_diag$bootstrap_multinomial_fit_attempts_closed) &&
        isTRUE(boot_diag$execution_module_sha256_verified) &&
        isTRUE(boot_diag$execution_runtime_sha256_verified) &&
        (identical(boot_diag$bootstrap_backend, "serial") ||
           isTRUE(boot_diag$
             psock_worker_numeric_thread_environment_forced_one)) &&
        isTRUE(boot_diag$caller_rng_state_preserved_on_success_and_error) &&
        !isTRUE(boot_diag$participant_ids_returned) &&
        !isTRUE(boot_diag$participant_rows_returned) &&
        !isTRUE(boot_diag$community_labels_returned) &&
        !isTRUE(boot_diag$replicate_estimates_returned) &&
        !isTRUE(boot_diag$community_draw_positions_returned) &&
        !isTRUE(boot_diag$task_level_results_returned) &&
        grepl("^[0-9a-f]{64}$", boot_diag$draw_sha256) &&
        grepl("^[0-9a-f]{64}$", boot_diag$community_spine_sha256) &&
        identical(
          boot_diag$draw_fingerprint_schema,
          "charls_event_community_position_draws_v1"
        ) &&
        grepl("^[0-9a-f]{64}$", boot_diag$bootstrap_module_sha256) &&
        grepl("^[0-9a-f]{64}$", boot_diag$runtime_contract_sha256),
      paste(boot_diag$requested_replicates_B,
            boot_diag$imputations_m, sep = "/"),
      paste(B, m, sep = "/")
    ),
    .p5_gate(
      marker, phase,
      if (phase == "pilot") {
        "same-seed serial vs PSOCK-4 exact aggregate equivalence"
      } else {
        "formal PSOCK-4 execution contract"
      },
      backend_gate,
      if (phase == "pilot") {
        bootstrap_execution_equivalence$all_exact_equivalence_checks_passed
      } else {
        paste(boot_diag$bootstrap_backend,
              boot_diag$bootstrap_workers_used_n, sep = "/")
      },
      if (phase == "pilot") "TRUE" else "psock/4"
    ),
    .p5_gate(
      marker, phase, "bootstrap success-rate threshold",
      boot_diag$success_rate >= min_success_fraction &&
        boot_diag$successful_replicates_n >= min_success_n &&
        isTRUE(boot_diag$inference_reliability_threshold_met) &&
        sum(boot$failure_counts$failed_replicates_n) ==
          boot_diag$failed_replicates_n,
      paste(boot_diag$successful_replicates_n,
            formatC(boot_diag$success_rate, digits = 3, format = "f"),
            sep = "/"),
      paste(min_success_n, min_success_fraction, sep = "/")
    ),
    .p5_gate(
      marker, phase, "bootstrap fits and percentile intervals clean",
      boot_diag$successful_replicates_with_separation_flag_n == 0L &&
        boot_diag$successful_replicates_with_fit_warning_n == 0L &&
        nrow(boot_summary) == 10L &&
        all(boot_summary$confidence_interval_available %in% TRUE) &&
        all(boot_summary$inference_reliability_threshold_met %in% TRUE) &&
        all(is.finite(.p5_numeric(boot_summary$percentile_conf_low))) &&
        all(is.finite(.p5_numeric(boot_summary$percentile_conf_high))),
      nrow(boot_summary), 10L
    ),
    .p5_gate(
      marker, phase, "phase-specific production flags",
      production_flags,
      paste(boot_diag$locked_primary_imputations_30_met,
            boot_diag$locked_production_target_500_met, sep = "/"),
      if (phase == "formal") "TRUE/TRUE" else "FALSE/FALSE"
    ),
    .p5_gate(
      marker, phase, "MI Monte Carlo precision diagnostic",
      is.finite(mi_precision) &&
        (phase != "formal" || mi_precision <= 0.10),
      formatC(mi_precision, digits = 4, format = "f"),
      if (phase == "formal") "<=0.10" else "finite pilot diagnostic"
    ),
    .p5_gate(
      marker, phase, "bootstrap Monte Carlo precision diagnostic",
      bootstrap_precision_finite &&
        (phase != "formal" || formal_bootstrap_precision),
      paste(
        formatC(max(
          bootstrap_mc$mcse_mean_over_bootstrap_std_error,
          na.rm = TRUE
        ), digits = 4, format = "f"),
        formatC(max(
          bootstrap_mc$mcse_std_error_over_bootstrap_std_error,
          na.rm = TRUE
        ), digits = 4, format = "f"),
        sep = "/"
      ),
      if (phase == "formal") "both <=0.05" else "finite pilot diagnostics"
    )
  ))
  rownames(gates) <- NULL

  add_imputation_metadata <- function(data) {
    .p5_add_metadata(data, marker, phase)
  }
  model_specification <- data.frame(
    marker = marker,
    phase = phase,
    model = fits[[1L]]$specification$model,
    formula = fits[[1L]]$formula,
    reference_state = fits[[1L]]$specification$reference_state,
    modeled_states = fits[[1L]]$specification$modeled_states,
    Mstar_definition = fits[[1L]]$specification$Mstar_definition,
    primary_beta_I_variance_method =
      fits[[1L]]$beta_I_inference_contract$primary_variance_method,
    complete_data_df_method =
      fits[[1L]]$beta_I_inference_contract$complete_data_df_method,
    participant_cluster_sensitivity_method =
      fits[[1L]]$beta_I_inference_contract$
        participant_cluster_sensitivity_method,
    model_based_sensitivity_method =
      fits[[1L]]$beta_I_inference_contract$model_based_sensitivity_method,
    primary_resampling_unit = "whole community PSU",
    unresolved_U_in_likelihood = FALSE,
    standardized_risk_probability_scope =
      "four-state modeled non-U process; not unconditional six-state risk",
    midpoint_or_exact_event_time_used = FALSE,
    stringsAsFactors = FALSE
  )
  exposure_standardization <- data.frame(
    marker = marker,
    phase = phase,
    exposure = standardization$exposure,
    source_column = standardization$source_column,
    center = standardization$center,
    scale = standardization$scale,
    reference_n = standardization$reference_n,
    source = standardization$source,
    frozen_external = TRUE,
    stringsAsFactors = FALSE
  )
  result <- list(
    source_qc = add_imputation_metadata(preparation$aggregate_qc),
    prep_specification =
      add_imputation_metadata(preparation$specification),
    auxiliary_dictionary =
      add_imputation_metadata(preparation$auxiliary_dictionary),
    mi_auxiliary_design_contract = mi_design$contract,
    mi_auxiliary_dictionary = add_imputation_metadata(mi_design$dictionary),
    original_trajectory_counts = mi_design$trajectory_counts,
    split_state_auxiliary_counts = mi_design$auxiliary_counts,
    state_transition_counts = mi_design$transition_counts,
    original_trajectory_mice_diagnostic_summary = diagnostic_summary,
    original_trajectory_mice_events =
      add_imputation_metadata(diagnostic_events),
    original_trajectory_mice_code_counts = diagnostic_code_counts,
    factor_level_contract = .p5_factor_contract_table(
      preparation$factor_level_contract, marker, phase
    ),
    exposure_standardization = exposure_standardization,
    imputation_missingness = add_imputation_metadata(imputed$missingness),
    imputation_diagnostics = add_imputation_metadata(imputed$diagnostics),
    imputation_roles = add_imputation_metadata(imputed$roles),
    imputation_chain_trace = add_imputation_metadata(imputed$chain_trace),
    imputation_chain_summary = add_imputation_metadata(imputed$chain_summary),
    imputation_distributions =
      add_imputation_metadata(imputed$distribution_diagnostics),
    predictor_transformations =
      add_imputation_metadata(imputed$predictor_transformations),
    imputation_logged_events =
      add_imputation_metadata(imputed$logged_event_summary),
    imputation_specification =
      add_imputation_metadata(imputed$specification),
    per_imputation_beta = per_imputation_beta,
    fit_diagnostics = fit_diagnostics,
    fit_state_qc = fit_state_qc,
    fit_history_qc = fit_history_qc,
    fit_binding = fit_binding,
    model_specification = model_specification,
    pooled_beta = pooled_beta,
    point_state_risks =
      .p5_add_metadata(point_risk$state_risks, marker, phase),
    point_impairment_contrast =
      .p5_add_metadata(point_risk$impairment_contrast, marker, phase),
    point_impairment_contrast_contract = point_contrast_contract,
    standardization_diagnostics =
      .p5_add_metadata(point_risk$diagnostics, marker, phase),
    bootstrap_summary =
      .p5_add_metadata(boot$bootstrap_summary, marker, phase),
    bootstrap_diagnostics =
      .p5_add_metadata(boot$bootstrap_diagnostics, marker, phase),
    bootstrap_failure_counts =
      .p5_add_metadata(boot$failure_counts, marker, phase),
    bootstrap_combination_rule =
      .p5_add_metadata(boot$combination_rule, marker, phase),
    bootstrap_execution_equivalence = bootstrap_execution_equivalence,
    bootstrap_mc_precision = bootstrap_mc,
    marker_gates = gates,
    runtime = data.frame(
      marker = marker,
      phase = phase,
      imputations_m = m,
      iterations_n = maxit,
      bootstrap_replicates_B = B,
      elapsed_seconds = .p5_elapsed(marker_started),
      stringsAsFactors = FALSE
    )
  )
  for (name in names(result)) .p5_assert_aggregate(result[[name]], name)
  rm(
    standardization, preparation, mi_design, diagnostic_events,
    diagnostic_code_counts,
    diagnostic_summary, imputed, original_trajectory, completed, fits,
    strict_imputation, run_bootstrap, pooled_bundle, point_risk,
    point_contrast_contract,
    point_contrast, bootstrap_contrast, boot
  )
  invisible(gc())
  result
}

.p5_event_reconciliation <- function(b_event_person_period, existing_flow) {
  expected_markers <- c("CHG-WC", "CHG-CVAI")
  rows <- lapply(expected_markers, function(marker) {
    data <- b_event_person_period[
      b_event_person_period$marker == marker, , drop = FALSE
    ]
    expected <- existing_flow[
      existing_flow$marker == marker &
        existing_flow$cohort == "Cohort B-event" &
        existing_flow$stage_code == "B-E2",
      , drop = FALSE
    ]
    current_n <- length(unique(as.character(data$ID)))
    expected_n <- if (nrow(expected) == 1L) {
      .p5_numeric(expected$remaining_n)
    } else {
      NA_real_
    }
    key <- paste(data$marker, data$ID, data$period_index, sep = "\r")
    data.frame(
      marker = marker,
      current_event_participants_n = current_n,
      existing_01_B_E2_n = expected_n,
      person_period_rows_n = nrow(data),
      period_2018_rows_n = sum(data$period_index == 1L),
      period_2020_rows_n = sum(data$period_index == 2L),
      period_keys_unique = !anyDuplicated(key),
      reconciles_with_existing_01 =
        is.finite(expected_n) && current_n == expected_n,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.p5_run_phase <- function(
    phase, m, maxit, B, markers, membership, exposure_panel,
    b_event_person_period, bootstrap_workers) {
  results <- vector("list", nrow(markers))
  gates <- vector("list", nrow(markers))
  for (j in seq_len(nrow(markers))) {
    marker <- markers$marker[j]
    started <- proc.time()[["elapsed"]]
    error_message <- ""
    marker_result <- tryCatch(
      .p5_fit_marker(
        marker = marker,
        exposure_column = markers$exposure_column[j],
        seed = if (phase == "pilot") {
          markers$pilot_imputation_seed[j]
        } else {
          markers$formal_imputation_seed[j]
        },
        bootstrap_seed = if (phase == "pilot") {
          markers$pilot_bootstrap_seed[j]
        } else {
          markers$formal_bootstrap_seed[j]
        },
        m = m, maxit = maxit, B = B, phase = phase,
        bootstrap_workers = bootstrap_workers,
        membership = membership,
        exposure_panel = exposure_panel,
        b_event_person_period = b_event_person_period
      ),
      error = function(error) {
        error_message <<- conditionMessage(error)
        NULL
      }
    )
    results[j] <- list(marker_result)
    internal_pass <- !is.null(results[[j]]) &&
      all(results[[j]]$marker_gates$status == "passed")
    if (!internal_pass && !is.null(results[[j]]) && !nzchar(error_message)) {
      failed_gates <- results[[j]]$marker_gates$gate[
        results[[j]]$marker_gates$status != "passed"
      ]
      error_message <- paste0(
        "Failed aggregate marker gate(s): ",
        paste(failed_gates, collapse = " | ")
      )
    }
    gates[[j]] <- data.frame(
      marker = marker,
      phase = phase,
      gate = paste0(
        m, "-imputation, ", maxit, "-iteration, B=", B,
        " event analysis"
      ),
      status = if (internal_pass) "passed" else "failed",
      elapsed_seconds = .p5_elapsed(started),
      message = error_message,
      stringsAsFactors = FALSE
    )
  }
  list(results = results, phase_gate = do.call(rbind, gates))
}

.p5_collect_phase <- function(
    phase_run, phase, synthetic_tests, continuous_release,
    reconciliation, model_input_invariants, build_seconds) {
  results <- phase_run$results
  pooled_beta <- .p5_bind(results, "pooled_beta")
  holm_family <- .p5_holm_family(pooled_beta, continuous_release, phase)
  marker_gates <- .p5_bind(results, "marker_gates")
  continuous_release <- continuous_release[
    match(c("CHG-WC", "CHG-CVAI"), continuous_release$marker), , drop = FALSE
  ]
  overall_gates <- rbind(
    .p5_gate(
      "all", phase, "all synthetic module tests",
      all(synthetic_tests$status == "passed"),
      sum(synthetic_tests$status == "passed"), nrow(synthetic_tests)
    ),
    .p5_gate(
      "all", phase, "all current model-input invariants",
      all(model_input_invariants$passed %in% TRUE),
      sum(model_input_invariants$passed %in% TRUE),
      nrow(model_input_invariants)
    ),
    .p5_gate(
      "all", phase, "current B-event counts reconcile with 01",
      nrow(reconciliation) == 2L &&
        all(reconciliation$reconciles_with_existing_01 %in% TRUE) &&
        all(reconciliation$period_keys_unique %in% TRUE),
      sum(reconciliation$reconciles_with_existing_01 %in% TRUE), 2L
    ),
    .p5_gate(
      "all", phase, "both marker phase gates",
      nrow(phase_run$phase_gate) == 2L &&
        all(phase_run$phase_gate$status == "passed"),
      sum(phase_run$phase_gate$status == "passed"), 2L
    ),
    .p5_gate(
      "all", phase,
      "locked 03 confirmatory and key-secondary continuous release",
      nrow(continuous_release) == 2L &&
        identical(
          as.character(continuous_release$marker), c("CHG-WC", "CHG-CVAI")
        ) &&
        identical(
          as.logical(continuous_release$single_confirmatory_test),
          c(TRUE, FALSE)
        ) &&
        identical(
          as.logical(continuous_release$included_in_key_secondary_holm),
          c(FALSE, TRUE)
        ) &&
        identical(
          as.integer(.p5_numeric(continuous_release$participants_n)),
          c(1995L, 1966L)
        ) &&
        identical(
          as.integer(.p5_numeric(continuous_release$observations_n)),
          c(5062L, 4989L)
        ) &&
        identical(
          as.integer(.p5_numeric(continuous_release$communities_n)),
          c(350L, 349L)
        ) &&
        all(continuous_release$model_code_sha256 ==
          "ead39a709dcf2b5418540955c02d0ebc302a55d06a64e142e3596fde35df8cb8") &&
        all(continuous_release$source_sha256 ==
          "6541b1882284ba2d7eb1ec2d4be58e748f9178f5a6e472edae5bd70e2f0cbfd7") &&
        all(continuous_release$fit_diagnostics_sha256 ==
          "87854c83face5b633d2eb04c269139993eb9c13836839068b013a9e1bb20650e") &&
        all(continuous_release$release_record_sha256 ==
          "a9bf68aea16a2eb4f82dd825ad75137bee3031a058c8043217a8747303c73a99") &&
        identical(
          as.integer(.p5_numeric(continuous_release$imputations_m)),
          c(30L, 30L)
        ) &&
        all(abs(.p5_numeric(continuous_release$estimate) -
          c(0.00242674653393197, -8.32195777282141e-05)) <= 1e-14) &&
        all(abs(.p5_numeric(continuous_release$std_error) -
          c(0.0170448441509257, 0.0171584544117069)) <= 1e-14) &&
        all(abs(.p5_numeric(continuous_release$df) -
          c(147.09795786128, 153.200832605557)) <= 1e-14) &&
        all(abs(.p5_numeric(continuous_release$p_value) -
          c(0.886979241074491, 0.996136534894372)) <= 1e-14),
      paste(
        continuous_release$marker,
        continuous_release$multiplicity_role,
        sep = ":", collapse = " | "
      ),
      "CHG-WC confirmatory outside Holm | CHG-CVAI key-secondary member 1"
    ),
    .p5_gate(
      "all", phase, "fixed unconditional key-secondary three-member Holm family",
      nrow(holm_family) == 3L &&
        identical(
          holm_family$family_member,
          c(
            "CHG-CVAI B-continuous exposure-by-time",
            "CHG-WC B-event robust beta_I",
            "CHG-CVAI B-event robust beta_I"
          )
        ) &&
        all(holm_family$family_size == 3L) &&
        all(holm_family$family_fixed_without_shrinking) &&
        all(holm_family$family_run_unconditionally) &&
        all(!holm_family$confirmatory_result_used_as_gate) &&
        all(holm_family$chg_cvai_continuous_p_included) &&
        all(!holm_family$chg_wc_confirmatory_p_included) &&
        abs(.p5_numeric(holm_family$raw_p_value[1L]) -
              0.996136534894372) <= 1e-14,
      paste(holm_family$family_member, collapse = " | "),
      paste(
        "exact SAP section 6 order; n=3; unconditional;",
        "CHG-CVAI continuous included; CHG-WC confirmatory excluded"
      )
    ),
    marker_gates
  )
  output_names <- c(
    "source_qc", "prep_specification", "auxiliary_dictionary",
    "mi_auxiliary_design_contract", "mi_auxiliary_dictionary",
    "original_trajectory_counts", "split_state_auxiliary_counts",
    "state_transition_counts",
    "original_trajectory_mice_diagnostic_summary",
    "original_trajectory_mice_events",
    "original_trajectory_mice_code_counts",
    "factor_level_contract", "exposure_standardization",
    "imputation_missingness", "imputation_diagnostics", "imputation_roles",
    "imputation_chain_trace", "imputation_chain_summary",
    "imputation_distributions", "predictor_transformations",
    "imputation_logged_events", "imputation_specification",
    "per_imputation_beta", "fit_diagnostics", "fit_state_qc",
    "fit_history_qc", "fit_binding", "model_specification", "pooled_beta",
    "point_state_risks", "point_impairment_contrast",
    "point_impairment_contrast_contract",
    "standardization_diagnostics", "bootstrap_summary",
    "bootstrap_diagnostics", "bootstrap_failure_counts",
    "bootstrap_combination_rule", "bootstrap_execution_equivalence",
    "bootstrap_mc_precision", "marker_gates"
  )
  outputs <- list(
    synthetic_tests = synthetic_tests,
    continuous_release_lock = continuous_release,
    cohort_reconciliation = reconciliation,
    model_input_invariants = model_input_invariants,
    phase_gate = phase_run$phase_gate,
    overall_gates = overall_gates,
    holm_family = holm_family
  )
  for (name in output_names) outputs[[name]] <- .p5_bind(results, name)
  outputs$runtime <- rbind(
    data.frame(
      marker = "all", phase = "real-data in-memory build",
      imputations_m = NA_integer_, iterations_n = NA_integer_,
      bootstrap_replicates_B = NA_integer_, elapsed_seconds = build_seconds,
      stringsAsFactors = FALSE
    ),
    .p5_bind(results, "runtime"),
    data.frame(
      marker = "all", phase = paste0(phase, " total through aggregation"),
      imputations_m = if (phase == "formal") 30L else 2L,
      iterations_n = if (phase == "formal") 20L else 5L,
      bootstrap_replicates_B = if (phase == "formal") 500L else 10L,
      elapsed_seconds = .p5_elapsed(started_all),
      stringsAsFactors = FALSE
    )
  )
  for (name in names(outputs)) .p5_assert_aggregate(outputs[[name]], name)
  outputs
}

.p5_report_lines <- function(outputs, phase) {
  primary <- outputs$pooled_beta[
    outputs$pooled_beta$inference_role == "primary" &
      outputs$pooled_beta$inference_variant ==
        "community_cluster_robust_primary",
    , drop = FALSE
  ]
  participant_sensitivity <- outputs$pooled_beta[
    outputs$pooled_beta$inference_variant ==
      "participant_cluster_robust_sensitivity", , drop = FALSE
  ]
  hessian_sensitivity <- outputs$pooled_beta[
    outputs$pooled_beta$inference_variant ==
      "model_based_hessian_sensitivity", , drop = FALSE
  ]
  contrast <- outputs$point_impairment_contrast
  bootstrap_contrast <- outputs$bootstrap_summary[
    outputs$bootstrap_summary$estimand %in%
      c("I_risk_difference", "I_risk_ratio"), , drop = FALSE
  ]
  bootstrap_diagnostics <- outputs$bootstrap_diagnostics
  bootstrap_equivalence <- outputs$bootstrap_execution_equivalence
  confirmatory <- outputs$continuous_release_lock[
    outputs$continuous_release_lock$marker == "CHG-WC" &
      outputs$continuous_release_lock$single_confirmatory_test %in% TRUE,
    , drop = FALSE
  ]
  if (nrow(confirmatory) != 1L) {
    stop("The separate CHG-WC confirmatory release row is unavailable.",
         call. = FALSE)
  }
  lines <- c(
    paste0("# ", if (phase == "pilot") "Pilot" else "Formal",
           " B-event model analysis"),
    "",
    paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    "",
    "## Status",
    "",
    if (phase == "pilot") {
      "Pilot only (m=2, maxit=5, B=10); formal m=30/B=500 was not started."
    } else {
      "Formal analysis (m=30, maxit=20, whole-community pairs bootstrap B=500)."
    },
    paste0(
      "- Overall gates: ", sum(outputs$overall_gates$status == "passed"),
      "/", nrow(outputs$overall_gates), " passed."
    ),
    if (all(outputs$overall_gates$status == "passed")) {
      "- Gate verdict: PASSED."
    } else {
      "- Gate verdict: FAILED; formal analysis remains blocked."
    },
    paste0(
      "- Synthetic tests: ", sum(outputs$synthetic_tests$status == "passed"),
      "/", nrow(outputs$synthetic_tests), " passed."
    ),
    "",
    "## Community-cluster robust beta_I primary",
    "",
    paste0(
      "- ", primary$marker, ": log-OR ",
      formatC(primary$estimate, digits = 4, format = "f"),
      ", OR ", formatC(primary$odds_ratio, digits = 4, format = "f"),
      " (95% CI ",
      formatC(primary$odds_ratio_conf_low, digits = 4, format = "f"),
      " to ",
      formatC(primary$odds_ratio_conf_high, digits = 4, format = "f"),
      "; p=", formatC(primary$p_value, digits = 4, format = "f"),
      "; MI MC error/SE=",
      formatC(
        primary$mi_monte_carlo_error_over_std_error,
        digits = 4, format = "f"
      ), ")."
    ),
    "",
    paste(
      "Community-cluster HC1 variance is primary with cadjust=TRUE and",
      "complete-data t df equal to G_community minus 1."
    ),
    paste(
      "Participant-cluster HC1 and multinom observed-Hessian variances",
      "are sensitivities only and do not enter Holm."
    ),
    paste0(
      "Participant-cluster/Hessian sensitivity rows available: ",
      nrow(participant_sensitivity), "/", nrow(hessian_sensitivity), "."
    ),
    "",
    "## Standardized 2020 modeled non-U risks",
    "",
    paste0(
      "- ", contrast$marker, ": I risk at Z=0 ",
      formatC(contrast$risk_z0, digits = 4, format = "f"),
      ", at Z=1 ", formatC(contrast$risk_z1, digits = 4, format = "f"),
      ", RD ",
      formatC(contrast$risk_difference_z1_minus_z0,
              digits = 4, format = "f"),
      ", RR ",
      formatC(contrast$risk_ratio_z1_over_z0, digits = 4, format = "f"), "."
    ),
    "",
    "These are standardized risks under the modeled four-state non-U process;",
    "they are not unconditional six-state cumulative incidence estimates.",
    "",
    "## Whole-community pairs bootstrap",
    "",
    paste0(
      "- ", bootstrap_diagnostics$marker, ": ",
      bootstrap_diagnostics$successful_replicates_n, "/",
      bootstrap_diagnostics$requested_replicates_B,
      " successful (rate ",
      formatC(bootstrap_diagnostics$success_rate,
              digits = 3, format = "f"), ")."
    ),
    paste0(
      "- ", bootstrap_diagnostics$marker, ": backend ",
      bootstrap_diagnostics$bootstrap_backend, ", workers ",
      bootstrap_diagnostics$bootstrap_workers_used_n,
      "; community-position draw SHA-256 ",
      bootstrap_diagnostics$draw_sha256, "."
    ),
    if (phase == "pilot") {
      paste0(
        "- ", bootstrap_equivalence$marker,
        ": serial/PSOCK-4 exact aggregate equivalence ",
        bootstrap_equivalence$all_exact_equivalence_checks_passed,
        "; serial ",
        formatC(bootstrap_equivalence$serial_elapsed_seconds,
                digits = 2, format = "f"),
        " s, PSOCK-4 ",
        formatC(bootstrap_equivalence$psock_elapsed_seconds,
                digits = 2, format = "f"),
        " s (observed speedup ",
        formatC(bootstrap_equivalence$observed_speedup_serial_over_psock,
                digits = 2, format = "f"), "x)."
      )
    } else {
      "- Formal execution uses PSOCK-4; the same-process pilot equivalence gate passed before launch."
    },
    paste0(
      "- ", bootstrap_contrast$marker, " ",
      bootstrap_contrast$estimand, ": percentile 95% CI ",
      formatC(bootstrap_contrast$percentile_conf_low,
              digits = 4, format = "f"), " to ",
      formatC(bootstrap_contrast$percentile_conf_high,
              digits = 4, format = "f"), "."
    ),
    "",
    "## Single confirmatory result (outside Holm family)",
    "",
    paste0(
      "- CHG-WC B-continuous exposure-by-time: n=",
      confirmatory$participants_n, " participants / ",
      confirmatory$observations_n, " observations / ",
      confirmatory$communities_n, " communities; estimate ",
      formatC(confirmatory$estimate, digits = 6, format = "f"),
      ", SE ", formatC(confirmatory$std_error, digits = 6, format = "f"),
      ", df ", formatC(confirmatory$df, digits = 3, format = "f"),
      ", 95% CI [",
      formatC(confirmatory$conf_low, digits = 6, format = "f"),
      " to ",
      formatC(confirmatory$conf_high, digits = 6, format = "f"),
      "]",
      ", raw p=", formatC(confirmatory$p_value, digits = 6, format = "f"),
      "."
    ),
    "This is the single two-sided confirmatory test at alpha 0.05 and is not",
    "a member of, or a gate for, the key-secondary Holm family.",
    "",
    "## Fixed unconditional key-secondary Holm family",
    "",
    paste0(
      "- ", outputs$holm_family$family_position, ". ",
      outputs$holm_family$family_member, ": raw p=",
      formatC(outputs$holm_family$raw_p_value, digits = 4, format = "f"),
      ", Holm p=",
      formatC(outputs$holm_family$holm_adjusted_p_value,
              digits = 4, format = "f"), "."
    ),
    "",
    "The family is fixed at three tests, is never shrunk, and runs regardless",
    "of the confirmatory result. CHG-CVAI continuous is member 1; the CHG-WC",
    "confirmatory continuous p-value is excluded.",
    "",
    "## Interpretation and privacy",
    "",
    if (phase == "pilot") {
      paste(
        "B-event values above are pilot diagnostics and are not manuscript",
        "results; the continuous values are locked formal 03 release results."
      )
    } else {
      "Results describe adjusted associations and must not be interpreted causally."
    },
    "Only aggregate QC, diagnostics, estimates, and interval summaries were",
    "persisted. No community labels, participant identifiers, participant",
    "rows, community draws, score contributions, or bootstrap replicate",
    "matrices were written."
  )
  .p5_validate_multiplicity_report_text(lines)
  .p5_validate_community_report_text(lines)
  lines
}

.p5_write_phase <- function(outputs, prefix, report_lines) {
  if (!grepl("^05(_pilot)?_$", prefix)) {
    stop("Output prefix violates the locked 05 naming contract.",
         call. = FALSE)
  }
  for (name in names(outputs)) .p5_assert_aggregate(outputs[[name]], name)
  file_map <- stats::setNames(
    file.path(output_dir, paste0(prefix, names(outputs), ".csv")),
    names(outputs)
  )
  report_path <- file.path(output_dir, paste0(prefix, "report.md"))
  if (prefix == "05_pilot_" &&
      any(!grepl("^05_pilot_", basename(c(file_map, report_path))))) {
    stop("Pilot mode attempted to write a non-pilot 05 artifact.",
         call. = FALSE)
  }
  for (name in names(file_map)) {
    utils::write.csv(
      outputs[[name]], file_map[[name]], row.names = FALSE, na = ""
    )
  }
  writeLines(report_lines, report_path, useBytes = TRUE)
  written <- c(unname(file_map), report_path)
  if (any(!tolower(tools::file_ext(written)) %in% c("csv", "md"))) {
    stop("The 05 driver wrote a prohibited file type.", call. = FALSE)
  }
  for (path in written) {
    lines <- readLines(path, warn = FALSE)
    if (grepl("\\.csv$", path, ignore.case = TRUE) && length(lines)) {
      header <- tolower(gsub(
        '^"|"$', "", strsplit(lines[1L], ",", fixed = TRUE)[[1L]]
      ))
      normalized <- gsub("[^a-z0-9]", "", header)
      if (any(normalized %in% c(
        "id", "personid", "participantid", "householdid", "communityid",
        "participantkey", "participantrow"
      ))) {
        stop("Privacy scan found an identifier column in ", basename(path),
             ".", call. = FALSE)
      }
      if (any(grepl(
        '(^|,)"?[0-9]{12}"?(,|$)', lines, perl = TRUE
      ))) {
        stop("Privacy scan found an exact 12-digit CSV field in ",
             basename(path), ".", call. = FALSE)
      }
    } else if (any(grepl(
      "(?<![0-9A-Za-z])[0-9]{12}(?![0-9A-Za-z])", lines, perl = TRUE
    ))) {
      stop("Privacy scan found an identifier-like report token.",
           call. = FALSE)
    }
  }
  written
}

synthetic_tests <- do.call(rbind, list(
  .p5_run_test("required event packages", function() {
    required <- c("mice", "nnet", "digest", "sandwich")
    available <- vapply(required, function(package) {
      suppressWarnings(requireNamespace(package, quietly = TRUE))
    }, logical(1L))
    if (any(!available)) {
      stop("Missing package(s): ",
           paste(required[!available], collapse = ", "), call. = FALSE)
    }
    invisible(TRUE)
  }),
  .p5_run_test(
    "run_05_event_driver_self_tests", .p5_run_driver_self_tests
  ),
  .p5_run_test("run_exposure_score_self_tests", run_exposure_score_self_tests),
  .p5_run_test("self_check_cognition_scores", self_check_cognition_scores),
  .p5_run_test(
    "run_cognitive_outcomes_self_tests", run_cognitive_outcomes_self_tests
  ),
  .p5_run_test(
    "run_build_cognitive_outcomes_self_tests",
    run_build_cognitive_outcomes_self_tests
  ),
  .p5_run_test("run_followup_states_self_tests", run_followup_states_self_tests),
  .p5_run_test(
    "run_covariate_harmonization_self_tests",
    run_covariate_harmonization_self_tests
  ),
  .p5_run_test(
    "run_build_exposure_panel_self_tests", run_build_exposure_panel_self_tests
  ),
  .p5_run_test(
    "run_build_cognition_panel_self_tests", run_build_cognition_panel_self_tests
  ),
  .p5_run_test(
    "run_build_followup_tracking_self_tests",
    run_build_followup_tracking_self_tests
  ),
  .p5_run_test(
    "run_build_covariate_panel_self_tests",
    run_build_covariate_panel_self_tests
  ),
  .p5_run_test("run_cohort_helper_self_tests", run_cohort_helper_self_tests),
  .p5_run_test(
    "run_final_cohort_construction_self_tests",
    run_final_cohort_construction_self_tests
  ),
  .p5_run_test(
    "run_model_input_construction_self_tests",
    run_model_input_construction_self_tests
  ),
  .p5_run_test(
    "run_imputation_helpers_self_tests", run_imputation_helpers_self_tests
  ),
  .p5_run_test(
    "run_primary_model_prep_self_tests", run_primary_model_prep_self_tests
  ),
  .p5_run_test(
    "run_event_model_prep_self_tests", run_event_model_prep_self_tests
  ),
  .p5_run_test("run_event_models_self_tests", run_event_models_self_tests)
))
rownames(synthetic_tests) <- NULL
.p5_assert_aggregate(synthetic_tests, "synthetic_tests")
if (any(synthetic_tests$status != "passed")) {
  failure_path <- file.path(
    output_dir,
    if (pilot_only) {
      "05_pilot_synthetic_tests.csv"
    } else {
      "05_synthetic_tests.csv"
    }
  )
  utils::write.csv(synthetic_tests, failure_path, row.names = FALSE, na = "")
  stop("A 05 synthetic gate failed; no real data were read.", call. = FALSE)
}
if (synthetic_only) {
  message(
    "All 05 synthetic gates passed; no real data were read and no analysis ",
    "outputs were written."
  )
  quit(save = "no", status = 0L, runLast = FALSE)
}

continuous_release <- .p5_load_continuous_release()
.p5_assert_aggregate(continuous_release, "continuous_release")

required_archives <- unique(unname(archive_paths[c(
  "wave2011_questionnaire", "wave2011_blood", "wave2013",
  "wave2015_questionnaire", "wave2015_blood", "wave2018", "wave2020"
)]))
missing_archives <- required_archives[!file.exists(required_archives)]
if (length(missing_archives)) {
  stop("Required CHARLS archive(s) are absent: ",
       paste(basename(missing_archives), collapse = ", "), call. = FALSE)
}

reader <- function(archive_path, member, columns) {
  charls_read_dta_columns(
    archive = archive_path, member = member, columns = columns,
    strict = TRUE, n_max = Inf
  )
}

build_started <- proc.time()[["elapsed"]]
exposure_sources <- .ep_read_exposure_sources(
  archive_paths = archive_paths,
  archive_members = archive_members,
  wave_maps = exposure_wave_maps,
  archive_reader = reader,
  wave2011_interview_map = c(
    interview_year = "iyear", interview_month = "imonth"
  )
)
exposure_panel <- build_exposure_panel_from_frames(
  wave2011 = exposure_sources$wave2011,
  wave2015 = exposure_sources$wave2015,
  constants = analysis_constants,
  source_join_qc = exposure_sources$join_qc
)
cognition_panel <- build_cognition_panel(
  archive_paths = archive_paths,
  archive_members = archive_members,
  wave_maps = cognition_wave_maps,
  date_maps = cognition_date_maps,
  archive_reader = charls_read_dta_columns,
  scorer = score_charls_cognition,
  multiselect_encoding = "option_code"
)
tracking_panel <- build_followup_tracking_panel(
  archive_paths = archive_paths,
  archive_members = archive_members,
  tracking_maps = followup_tracking_maps,
  archive_reader = charls_read_dta_columns
)
covariate_result <- build_baseline_covariate_panel(
  archive_paths = archive_paths,
  archive_members = archive_members,
  covariate_maps = covariate_wave_maps,
  archive_reader = charls_read_dta_columns
)
covariate_panel <- covariate_result$panel
assessment_age_panel <- build_assessment_age_panel(
  archive_paths = archive_paths,
  archive_members = archive_members,
  age_maps = assessment_age_maps,
  archive_reader = charls_read_dta_columns
)
frozen_cutoff_result <- derive_frozen_2015_cutoffs_from_panels(
  cognition_panel = cognition_panel,
  age_panel = assessment_age_panel,
  covariate_panel = covariate_panel
)
cognitive_outcome_panel <- build_cognitive_outcome_panel(
  cognition_panel = cognition_panel,
  age_panel = assessment_age_panel,
  covariate_panel = covariate_panel,
  cutoffs = frozen_cutoff_result$cutoffs
)
final_cohort_result <- construct_final_cohorts(
  standardized_2011_exposure = exposure_sources$wave2011,
  exposure_panel = exposure_panel,
  cognition_panel = cognition_panel,
  tracking_panel = tracking_panel,
  covariate_panel = covariate_panel,
  cognitive_outcome_panel = cognitive_outcome_panel,
  constants = analysis_constants
)
baseline_marker_panel <- derive_2011_baseline_marker_panel(
  exposure_sources$wave2011, analysis_constants
)
model_input_result <- construct_model_inputs(
  final_cohorts = final_cohort_result,
  baseline_marker_panel = baseline_marker_panel,
  exposure_panel = exposure_panel,
  cognition_panel = cognition_panel,
  cognitive_outcome_panel = cognitive_outcome_panel,
  tracking_panel = tracking_panel,
  covariate_panel = covariate_panel,
  covariate_columns = unique(c(.mi_default_covariates, "communityID"))
)
membership <- final_cohort_result$in_memory_membership
b_event_person_period <- model_input_result$b_event_person_period
model_input_invariants <- model_input_result$invariants
build_seconds <- .p5_elapsed(build_started)

existing_flow_path <- file.path(output_dir, "01_final_cohort_flow.csv")
if (!file.exists(existing_flow_path)) {
  stop("The aggregate 01 final cohort flow is required for reconciliation.",
       call. = FALSE)
}
existing_flow <- utils::read.csv(
  existing_flow_path, stringsAsFactors = FALSE
)
reconciliation <- .p5_event_reconciliation(
  b_event_person_period, existing_flow
)
if (any(!model_input_invariants$passed) ||
    any(!reconciliation$reconciles_with_existing_01) ||
    any(!reconciliation$period_keys_unique)) {
  stop("Current rebuilt event inputs fail locked aggregate reconciliation.",
       call. = FALSE)
}

markers <- data.frame(
  marker = c("CHG-WC", "CHG-CVAI"),
  exposure_column = c("chg_wc_twa", "chg_cvai_twa"),
  pilot_imputation_seed = analysis_constants$random_seed + c(501L, 502L),
  formal_imputation_seed = analysis_constants$random_seed + c(511L, 512L),
  pilot_bootstrap_seed = analysis_constants$random_seed + c(521L, 522L),
  formal_bootstrap_seed = analysis_constants$random_seed + c(531L, 532L),
  stringsAsFactors = FALSE
)

message(
  "Running aggregate-only B-event pilot: m=2, maxit=5, B=10; ",
  "same-seed serial vs PSOCK-4 equivalence gate; selected backend=",
  bootstrap_backend, "."
)
pilot_run <- .p5_run_phase(
  phase = "pilot", m = 2L, maxit = 5L, B = 10L,
  markers = markers,
  membership = membership,
  exposure_panel = exposure_panel,
  b_event_person_period = b_event_person_period,
  bootstrap_workers = bootstrap_workers
)
pilot_complete <- all(vapply(
  pilot_run$results,
  function(x) !is.null(x) && is.data.frame(x$pooled_beta),
  logical(1L)
))
if (pilot_complete) {
  pilot_outputs <- .p5_collect_phase(
    pilot_run, "pilot", synthetic_tests, continuous_release,
    reconciliation, model_input_invariants, build_seconds
  )
} else {
  pilot_outputs <- list(
    synthetic_tests = synthetic_tests,
    continuous_release_lock = continuous_release,
    cohort_reconciliation = reconciliation,
    model_input_invariants = model_input_invariants,
    phase_gate = pilot_run$phase_gate
  )
  diagnostic_names <- c(
    "source_qc", "mi_auxiliary_design_contract",
    "mi_auxiliary_dictionary", "original_trajectory_counts",
    "split_state_auxiliary_counts", "state_transition_counts",
    "original_trajectory_mice_diagnostic_summary",
    "original_trajectory_mice_events",
    "original_trajectory_mice_code_counts", "imputation_diagnostics",
    "imputation_logged_events", "marker_gates", "runtime"
  )
  for (name in diagnostic_names) {
    value <- .p5_bind(pilot_run$results, name)
    if (is.data.frame(value) && ncol(value)) pilot_outputs[[name]] <- value
  }
}
pilot_pass <- pilot_complete &&
  all(pilot_run$phase_gate$status == "passed") &&
  all(pilot_outputs$overall_gates$status == "passed")

if (pilot_only || !pilot_pass) {
  pilot_report <- if (pilot_complete) {
    .p5_report_lines(pilot_outputs, "pilot")
  } else {
    c(
      "# Pilot B-event model analysis",
      "",
      "Pilot failed before all aggregate event outputs were available.",
      "Formal m=30/B=500 was not started.",
      "No participant identifiers or participant rows were persisted."
    )
  }
  rm(
    exposure_sources, exposure_panel, cognition_panel, tracking_panel,
    covariate_result, covariate_panel, assessment_age_panel,
    frozen_cutoff_result, cognitive_outcome_panel, final_cohort_result,
    baseline_marker_panel, model_input_result, membership,
    b_event_person_period, existing_flow, pilot_run
  )
  invisible(gc())
  written <- .p5_write_phase(
    pilot_outputs, prefix = "05_pilot_", report_lines = pilot_report
  )
  if (!pilot_pass) {
    stop(
      "The B-event pilot failed; formal m=30/B=500 was not started. ",
      "Aggregate pilot diagnostics were written.", call. = FALSE
    )
  }
  message(
    "Pilot-only B-event gate complete. Formal m=30/B=500 was not started. ",
    "Aggregate files written: ", length(written), "."
  )
  quit(save = "no", status = 0L, runLast = FALSE)
}

rm(pilot_run, pilot_outputs)
invisible(gc())
if (bootstrap_workers != 4L) {
  stop(
    "Formal m=30/B=500 was not started: set the explicit environment ",
    "variable `CHARLS_EVENT_BOOTSTRAP_WORKERS=4` after reviewing the ",
    "pilot serial-vs-PSOCK equivalence artifacts.", call. = FALSE
  )
}
message("Pilot passed; starting formal B-event analysis m=30, B=500.")
formal_run <- .p5_run_phase(
  phase = "formal", m = 30L, maxit = 20L, B = 500L,
  markers = markers,
  membership = membership,
  exposure_panel = exposure_panel,
  b_event_person_period = b_event_person_period,
  bootstrap_workers = bootstrap_workers
)
formal_complete <- all(vapply(
  formal_run$results, function(x) !is.null(x), logical(1L)
))
if (!formal_complete || any(formal_run$phase_gate$status != "passed")) {
  stop("Formal B-event gates failed; no final 05 outputs were written.",
       call. = FALSE)
}
formal_outputs <- .p5_collect_phase(
  formal_run, "formal", synthetic_tests, continuous_release,
  reconciliation, model_input_invariants, build_seconds
)
if (any(formal_outputs$overall_gates$status != "passed")) {
  stop("Formal B-event aggregate gates failed; no final outputs were written.",
       call. = FALSE)
}
formal_report <- .p5_report_lines(formal_outputs, "formal")
rm(
  exposure_sources, exposure_panel, cognition_panel, tracking_panel,
  covariate_result, covariate_panel, assessment_age_panel,
  frozen_cutoff_result, cognitive_outcome_panel, final_cohort_result,
  baseline_marker_panel, model_input_result, membership,
  b_event_person_period, existing_flow, formal_run
)
invisible(gc())
formal_written <- .p5_write_phase(
  formal_outputs, prefix = "05_", report_lines = formal_report
)
message(
  "Formal B-event analysis complete. Aggregate files written: ",
  length(formal_written), "."
)
