# Build aggregate-only CHARLS cohorts, outcome locks, and model-input QC.
#
# The script forms final structural eligibility cohorts but stops before
# covariate imputation, complete-case restriction, or exposure-outcome models.
# It never persists participant-level records or identifiers.

options(stringsAsFactors = FALSE)

.script_path <- function() {
  arguments <- commandArgs(trailingOnly = FALSE)
  file_argument <- grep("^--file=", arguments, value = TRUE)
  if (length(file_argument)) {
    return(normalizePath(
      sub("^--file=", "", file_argument[[1L]]),
      winslash = "/",
      mustWork = TRUE
    ))
  }
  normalizePath(
    file.path(getwd(), "analysis", "01_build_cohorts.R"),
    winslash = "/",
    mustWork = TRUE
  )
}

script_path <- .script_path()
inferred_project_root <- normalizePath(
  file.path(dirname(script_path), ".."),
  winslash = "/",
  mustWork = TRUE
)
if (!nzchar(Sys.getenv("CHARLS_PROJECT_ROOT", unset = ""))) {
  Sys.setenv(CHARLS_PROJECT_ROOT = inferred_project_root)
}

source(file.path(inferred_project_root, "analysis", "config.R"))
source(file.path(analysis_dir, "R", "archive_io.R"))
source(file.path(analysis_dir, "R", "wave_maps.R"))
source(file.path(analysis_dir, "R", "exposure_scores.R"))
source(file.path(analysis_dir, "R", "cognition_scores.R"))
source(file.path(analysis_dir, "R", "cognitive_outcomes.R"))
source(file.path(analysis_dir, "R", "build_cognitive_outcomes.R"))
source(file.path(analysis_dir, "R", "followup_states.R"))
source(file.path(analysis_dir, "R", "covariate_harmonization.R"))
source(file.path(analysis_dir, "R", "build_exposure_panel.R"))
source(file.path(analysis_dir, "R", "build_cognition_panel.R"))
source(file.path(analysis_dir, "R", "build_followup_tracking.R"))
source(file.path(analysis_dir, "R", "build_covariate_panel.R"))
source(file.path(analysis_dir, "R", "cohort_helpers.R"))
source(file.path(analysis_dir, "R", "final_cohort_construction.R"))
source(file.path(analysis_dir, "R", "model_input_construction.R"))

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

elapsed_seconds <- function(start) {
  unname(proc.time()[["elapsed"]] - start)
}

run_one_test <- function(name, test) {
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
    elapsed_seconds = elapsed_seconds(started),
    message = error_message,
    stringsAsFactors = FALSE
  )
}

# Run the released formal synthetic tests without compatibility substitutions.
synthetic_tests <- do.call(rbind, list(
  run_one_test("run_exposure_score_self_tests", run_exposure_score_self_tests),
  run_one_test("self_check_cognition_scores", self_check_cognition_scores),
  run_one_test(
    "run_cognitive_outcomes_self_tests",
    run_cognitive_outcomes_self_tests
  ),
  run_one_test(
    "run_build_cognitive_outcomes_self_tests",
    run_build_cognitive_outcomes_self_tests
  ),
  run_one_test(
    "run_followup_states_self_tests",
    run_followup_states_self_tests
  ),
  run_one_test(
    "run_covariate_harmonization_self_tests",
    run_covariate_harmonization_self_tests
  ),
  run_one_test(
    "run_build_exposure_panel_self_tests",
    run_build_exposure_panel_self_tests
  ),
  run_one_test(
    "run_build_cognition_panel_self_tests",
    run_build_cognition_panel_self_tests
  ),
  run_one_test(
    "run_build_followup_tracking_self_tests",
    run_build_followup_tracking_self_tests
  ),
  run_one_test(
    "run_build_covariate_panel_self_tests",
    run_build_covariate_panel_self_tests
  ),
  run_one_test("run_cohort_helper_self_tests", run_cohort_helper_self_tests),
  run_one_test(
    "run_final_cohort_construction_self_tests",
    run_final_cohort_construction_self_tests
  ),
  run_one_test(
    "run_model_input_construction_self_tests",
    run_model_input_construction_self_tests
  )
))
rownames(synthetic_tests) <- NULL
utils::write.csv(
  synthetic_tests,
  file.path(output_dir, "01_synthetic_tests.csv"),
  row.names = FALSE,
  na = ""
)
if (any(synthetic_tests$status != "passed")) {
  stop(
    "One or more formal synthetic tests failed; cohort construction stopped. ",
    "See analysis/output/01_synthetic_tests.csv.",
    call. = FALSE
  )
}

required_archives <- unique(unname(archive_paths[c(
  "wave2011_questionnaire",
  "wave2011_blood",
  "wave2013",
  "wave2015_questionnaire",
  "wave2015_blood",
  "wave2018",
  "wave2020"
)]))
missing_archives <- required_archives[!file.exists(required_archives)]
if (length(missing_archives)) {
  stop(
    "Required CHARLS archive(s) are absent: ",
    paste(basename(missing_archives), collapse = ", "),
    call. = FALSE
  )
}

runtime_rows <- list()
overall_started <- proc.time()[["elapsed"]]

# The exposure builder uses archive_path/member/columns argument names, whereas
# the shared safe reader uses archive/member/columns.
exposure_archive_reader <- function(archive_path, member, columns) {
  charls_read_dta_columns(
    archive = archive_path,
    member = member,
    columns = columns,
    strict = TRUE,
    n_max = Inf
  )
}

exposure_started <- proc.time()[["elapsed"]]
exposure_sources <- .ep_read_exposure_sources(
  archive_paths = archive_paths,
  archive_members = archive_members,
  wave_maps = exposure_wave_maps,
  archive_reader = exposure_archive_reader,
  wave2011_interview_map = c(
    interview_year = "iyear",
    interview_month = "imonth"
  )
)
exposure_panel <- build_exposure_panel_from_frames(
  wave2011 = exposure_sources$wave2011,
  wave2015 = exposure_sources$wave2015,
  constants = analysis_constants,
  source_join_qc = exposure_sources$join_qc
)
runtime_rows[["exposure"]] <- data.frame(
  phase = "read and build exposure sources/panel in memory",
  elapsed_seconds = elapsed_seconds(exposure_started),
  stringsAsFactors = FALSE
)

cognition_started <- proc.time()[["elapsed"]]
cognition_panel <- build_cognition_panel(
  archive_paths = archive_paths,
  archive_members = archive_members,
  wave_maps = cognition_wave_maps,
  date_maps = cognition_date_maps,
  archive_reader = charls_read_dta_columns,
  scorer = score_charls_cognition,
  multiselect_encoding = "option_code"
)
runtime_rows[["cognition"]] <- data.frame(
  phase = "read and build cognition panel in memory",
  elapsed_seconds = elapsed_seconds(cognition_started),
  stringsAsFactors = FALSE
)

tracking_started <- proc.time()[["elapsed"]]
tracking_panel <- build_followup_tracking_panel(
  archive_paths = archive_paths,
  archive_members = archive_members,
  tracking_maps = followup_tracking_maps,
  archive_reader = charls_read_dta_columns
)
runtime_rows[["tracking"]] <- data.frame(
  phase = "read and build follow-up tracking panel in memory",
  elapsed_seconds = elapsed_seconds(tracking_started),
  stringsAsFactors = FALSE
)

exposure_qc <- exposure_panel_qc(exposure_panel)
cognition_qc <- cognition_panel_qc(cognition_panel)
tracking_qc <- followup_tracking_panel_qc(tracking_panel)
tracking_cognition_qc <- followup_tracking_cognition_qc(
  tracking_panel, cognition_panel
)
if (any(tracking_cognition_qc$died_with_valid_score_n > 0L)) {
  stop(
    "A valid cognitive score co-occurs with death in a tracking wave.",
    call. = FALSE
  )
}

covariate_started <- proc.time()[["elapsed"]]
covariate_result <- build_baseline_covariate_panel(
  archive_paths = archive_paths,
  archive_members = archive_members,
  covariate_maps = covariate_wave_maps,
  archive_reader = charls_read_dta_columns
)
covariate_panel <- covariate_result$panel
covariate_qc <- baseline_covariate_panel_qc(covariate_result)
runtime_rows[["covariates"]] <- data.frame(
  phase = "read and build baseline covariate panel in memory",
  elapsed_seconds = elapsed_seconds(covariate_started),
  stringsAsFactors = FALSE
)

assessment_age_started <- proc.time()[["elapsed"]]
assessment_age_panel <- build_assessment_age_panel(
  archive_paths = archive_paths,
  archive_members = archive_members,
  age_maps = assessment_age_maps,
  archive_reader = charls_read_dta_columns
)
assessment_age_qc <- assessment_age_panel_qc(assessment_age_panel)
runtime_rows[["assessment_age"]] <- data.frame(
  phase = "derive 2015/2018/2020 assessment ages in memory",
  elapsed_seconds = elapsed_seconds(assessment_age_started),
  stringsAsFactors = FALSE
)

cutoff_started <- proc.time()[["elapsed"]]
frozen_cutoff_result <- derive_frozen_2015_cutoffs_from_panels(
  cognition_panel = cognition_panel,
  age_panel = assessment_age_panel,
  covariate_panel = covariate_panel
)
frozen_cognitive_cutoffs <- frozen_cutoff_result$cutoffs
cognitive_outcome_panel <- build_cognitive_outcome_panel(
  cognition_panel = cognition_panel,
  age_panel = assessment_age_panel,
  covariate_panel = covariate_panel,
  cutoffs = frozen_cognitive_cutoffs
)
cognitive_outcome_qc <- cognitive_outcome_panel_qc(cognitive_outcome_panel)
runtime_rows[["cognitive_outcomes"]] <- data.frame(
  phase = paste(
    "freeze exposure-independent 2015 cognition cutoffs and apply them",
    "in memory"
  ),
  elapsed_seconds = elapsed_seconds(cutoff_started),
  stringsAsFactors = FALSE
)

final_cohort_started <- proc.time()[["elapsed"]]
final_cohort_result <- construct_final_cohorts(
  standardized_2011_exposure = exposure_sources$wave2011,
  exposure_panel = exposure_panel,
  cognition_panel = cognition_panel,
  tracking_panel = tracking_panel,
  covariate_panel = covariate_panel,
  cognitive_outcome_panel = cognitive_outcome_panel,
  constants = analysis_constants
)
runtime_rows[["final_structural_cohorts"]] <- data.frame(
  phase = paste(
    "construct marker-specific A, B-continuous, and B-event structural",
    "cohorts in memory"
  ),
  elapsed_seconds = elapsed_seconds(final_cohort_started),
  stringsAsFactors = FALSE
)

model_input_started <- proc.time()[["elapsed"]]
baseline_marker_panel <- derive_2011_baseline_marker_panel(
  exposure_sources$wave2011,
  analysis_constants
)
model_input_result <- construct_model_inputs(
  final_cohorts = final_cohort_result,
  baseline_marker_panel = baseline_marker_panel,
  exposure_panel = exposure_panel,
  cognition_panel = cognition_panel,
  cognitive_outcome_panel = cognitive_outcome_panel,
  tracking_panel = tracking_panel,
  covariate_panel = covariate_panel,
  covariate_columns = unique(c(
    .mi_default_covariates, "communityID", "householdID"
  ))
)
runtime_rows[["model_inputs"]] <- data.frame(
  phase = paste(
    "construct three ID-bearing model inputs in memory and retain only",
    "identifier-free QC"
  ),
  elapsed_seconds = elapsed_seconds(model_input_started),
  stringsAsFactors = FALSE
)

covariate_anchor_availability <- function(anchor_ids, anchor, variables) {
  index <- match(anchor_ids, covariate_panel$ID)
  do.call(rbind, lapply(variables, function(variable) {
    value <- covariate_panel[[variable]][index]
    data.frame(
      anchor = anchor,
      variable = variable,
      anchor_records_n = length(anchor_ids),
      covariate_source_matched_n = sum(!is.na(index)),
      observed_n = sum(!is.na(value)),
      missing_n = sum(is.na(value)),
      stringsAsFactors = FALSE
    )
  }))
}
core_covariate_variables <- c(
  "age_2011", "sex", "education_group", "urban_residence",
  "marital_status", "smoking", "alcohol", "cesd10",
  "adl_any_limitation", "hypertension", "diabetes", "heart_problems",
  "stroke", "memory_related_disease", "social_participation_any",
  "sleep_hours", "distance_vision_fair_or_poor",
  "near_vision_fair_or_poor", "hearing_fair_or_poor",
  "durable_asset_count"
)
covariate_anchor_qc <- rbind(
  covariate_anchor_availability(
    exposure_sources$wave2011$ID,
    "2011 blood-anchor source",
    core_covariate_variables
  ),
  covariate_anchor_availability(
    exposure_panel$ID,
    "2011/12-2015 two-wave blood-anchor panel",
    core_covariate_variables
  )
)
rownames(covariate_anchor_qc) <- NULL

# Cohort A is anchored at the 2011 blood sample. Its baseline exposure cannot
# be derived from the two-wave panel, because that panel already conditions on
# participation in both blood waves. Reuse the released visit derivation to
# preserve fasting and score definitions exactly.
wave2011_source <- exposure_sources$wave2011
sex_2011 <- .ep_normalize_sex(wave2011_source$sex)
age_2011_derived <- .ep_completed_age(
  wave2011_source$birth_year,
  wave2011_source$birth_month,
  wave2011_source$interview_year,
  wave2011_source$interview_month
)
age_2011_reported <- .ep_numeric(wave2011_source$age_reported)
age_2011_reported[
  !is.finite(age_2011_reported) | age_2011_reported < 0 |
    age_2011_reported > 120
] <- NA_real_
age_2011 <- .ep_first_finite(age_2011_reported, age_2011_derived)
wave2011_suffixed <- .ep_suffix_wave(wave2011_source, "2011")
derived_2011 <- .ep_derive_visit(
  panel = wave2011_suffixed,
  wave = "2011",
  analysis_sex = sex_2011,
  sex_discordant = rep(FALSE, nrow(wave2011_source)),
  age_raw = age_2011,
  age_fixed = age_2011,
  fasting_yes_code = analysis_constants$fasting_yes_code,
  fasting_no_code = analysis_constants$fasting_no_code,
  tg_top_code_mg_dl = analysis_constants$tg_2015_top_code_mg_dl
)
baseline_exposure <- data.frame(
  ID = wave2011_source$ID,
  sex_available = !is.na(sex_2011),
  age_available = is.finite(age_2011),
  fasting_yes = derived_2011$fasting_yes,
  chg_available = is.finite(derived_2011$chg),
  wc_available = is.finite(derived_2011$wc),
  cvai_available = is.finite(derived_2011$cvai),
  chg_wc_available = is.finite(derived_2011$chg_wc),
  chg_cvai_available = is.finite(derived_2011$chg_cvai),
  stringsAsFactors = FALSE
)
assert_unique_nonmissing_key(
  baseline_exposure,
  key = "ID",
  object_name = "2011 baseline exposure availability"
)

# Collapse the long cognition panel to in-memory per-ID availability flags.
cognition_ids <- unique(as.character(cognition_panel$ID))
cognition_flags <- data.frame(ID = cognition_ids, stringsAsFactors = FALSE)
for (wave in c(2011L, 2013L, 2015L, 2018L, 2020L)) {
  rows <- cognition_panel$wave == wave
  wave_ids <- as.character(cognition_panel$ID[rows])
  wave_available <- as.logical(cognition_panel$protocol_score_available[rows])
  matched <- match(cognition_flags$ID, wave_ids)
  flag <- wave_available[matched]
  flag[is.na(flag)] <- FALSE
  cognition_flags[[paste0("protocol_", wave)]] <- flag
}
cognition_flags$protocol_after_2011 <-
  cognition_flags$protocol_2013 |
  cognition_flags$protocol_2015 |
  cognition_flags$protocol_2018 |
  cognition_flags$protocol_2020
cognition_flags$protocol_after_2015 <-
  cognition_flags$protocol_2018 | cognition_flags$protocol_2020
assert_unique_nonmissing_key(
  cognition_flags,
  key = "ID",
  object_name = "cognition availability flags"
)

attach_cognition_flags <- function(anchor, flags) {
  assert_unique_nonmissing_key(anchor, "ID", "cohort anchor")
  assert_unique_nonmissing_key(flags, "ID", "cognition flags")
  index <- match(anchor$ID, flags$ID)
  columns <- setdiff(names(flags), "ID")
  for (column in columns) {
    value <- as.logical(flags[[column]][index])
    value[is.na(value)] <- FALSE
    anchor[[column]] <- value
  }
  anchor
}

cohort_a_work <- attach_cognition_flags(
  baseline_exposure,
  cognition_flags
)
cohort_b_work <- attach_cognition_flags(
  data.frame(
    ID = exposure_panel$ID,
    chg_wc_available = is.finite(exposure_panel$chg_wc_2011) &
      is.finite(exposure_panel$chg_wc_2015),
    chg_cvai_available = is.finite(exposure_panel$chg_cvai_2011) &
      is.finite(exposure_panel$chg_cvai_2015),
    stringsAsFactors = FALSE
  ),
  cognition_flags
)

as_eligibility <- function(value) {
  value <- as.logical(value)
  value[is.na(value)] <- FALSE
  value
}

availability_flow <- function(
    data, cohort, marker, marker_available, landmark_available,
    followup_available) {
  marker_available <- as_eligibility(marker_available)
  landmark_available <- as_eligibility(landmark_available)
  followup_available <- as_eligibility(followup_available)
  denominator <- nrow(data)

  if (identical(cohort, "Cohort A")) {
    stages <- c(
      "2011 blood-anchor source records",
      paste0("2011 ", marker, " available"),
      paste0("Prior criteria + 2011 protocol score available"),
      paste0(
        "Cohort A pre-exclusion availability cohort: prior criteria + ",
        ">=1 protocol score in 2013/2015/2018/2020"
      )
    )
  } else {
    stages <- c(
      "2011/12-2015 two-wave blood-anchor panel records",
      paste0("2011/12 and 2015 ", marker, " available"),
      paste0("Prior criteria + 2015 protocol score available"),
      paste0(
        "Cohort B pre-exclusion availability cohort: prior criteria + ",
        ">=1 protocol score in 2018/2020"
      )
    )
  }

  eligibility <- list(
    rep(TRUE, denominator),
    marker_available,
    marker_available & landmark_available,
    marker_available & landmark_available & followup_available
  )
  remaining <- vapply(eligibility, sum, integer(1L))
  excluded_at_stage <- c(0L, head(remaining, -1L) - tail(remaining, -1L))
  data.frame(
    cohort = cohort,
    marker = marker,
    stage_order = seq_along(stages),
    stage = stages,
    denominator_n = denominator,
    n_remaining = remaining,
    n_excluded_at_stage = excluded_at_stage,
    status = "pre-exclusion availability cohort",
    disease_covariate_exclusions_applied = FALSE,
    note = paste(
      "Availability only; this is not a final analytic sample.",
      "Disease, age, prior cognitive disease, covariate-completeness,",
      "and other final eligibility exclusions have not been applied."
    ),
    stringsAsFactors = FALSE
  )
}

cohort_flow <- do.call(rbind, list(
  availability_flow(
    cohort_a_work,
    "Cohort A",
    "CHG-WC",
    cohort_a_work$chg_wc_available,
    cohort_a_work$protocol_2011,
    cohort_a_work$protocol_after_2011
  ),
  availability_flow(
    cohort_a_work,
    "Cohort A",
    "CHG-CVAI",
    cohort_a_work$chg_cvai_available,
    cohort_a_work$protocol_2011,
    cohort_a_work$protocol_after_2011
  ),
  availability_flow(
    cohort_b_work,
    "Cohort B",
    "CHG-WC",
    cohort_b_work$chg_wc_available,
    cohort_b_work$protocol_2015,
    cohort_b_work$protocol_after_2015
  ),
  availability_flow(
    cohort_b_work,
    "Cohort B",
    "CHG-CVAI",
    cohort_b_work$chg_cvai_available,
    cohort_b_work$protocol_2015,
    cohort_b_work$protocol_after_2015
  )
))
rownames(cohort_flow) <- NULL

marker_overlap <- function(
    cohort, wc_available, cvai_available, cognition_eligible, definition) {
  wc_available <- as_eligibility(wc_available)
  cvai_available <- as_eligibility(cvai_available)
  cognition_eligible <- as_eligibility(cognition_eligible)
  category <- ifelse(
    wc_available & cvai_available,
    "both CHG-WC and CHG-CVAI available",
    ifelse(
      wc_available,
      "CHG-WC only",
      ifelse(cvai_available, "CHG-CVAI only", "neither marker")
    )
  )
  levels <- c(
    "both CHG-WC and CHG-CVAI available",
    "CHG-WC only",
    "CHG-CVAI only",
    "neither marker"
  )
  counts <- table(factor(category[cognition_eligible], levels = levels))
  data.frame(
    cohort = cohort,
    cognition_availability_definition = definition,
    marker_availability = names(counts),
    n = as.integer(counts),
    cognition_eligible_denominator_n = sum(cognition_eligible),
    status = "pre-exclusion availability cohort",
    stringsAsFactors = FALSE
  )
}

cohort_marker_overlap <- rbind(
  marker_overlap(
    "Cohort A",
    cohort_a_work$chg_wc_available,
    cohort_a_work$chg_cvai_available,
    cohort_a_work$protocol_2011 & cohort_a_work$protocol_after_2011,
    "2011 protocol score + >=1 protocol score in 2013/2015/2018/2020"
  ),
  marker_overlap(
    "Cohort B",
    cohort_b_work$chg_wc_available,
    cohort_b_work$chg_cvai_available,
    cohort_b_work$protocol_2015 & cohort_b_work$protocol_after_2015,
    "2015 protocol score + >=1 protocol score in 2018/2020"
  )
)
rownames(cohort_marker_overlap) <- NULL

baseline_fasting_status <- ifelse(
  is.na(baseline_exposure$fasting_yes),
  "missing",
  ifelse(baseline_exposure$fasting_yes == 1L, "yes", "no")
)
baseline_fasting_counts <- table(factor(
  baseline_fasting_status,
  levels = c("yes", "no", "missing")
))
baseline_exposure_qc <- rbind(
  data.frame(
    domain = "fasting",
    metric = paste0("2011 fasting status: ", names(baseline_fasting_counts)),
    n = as.integer(baseline_fasting_counts),
    denominator_n = nrow(baseline_exposure),
    stringsAsFactors = FALSE
  ),
  data.frame(
    domain = "baseline marker components",
    metric = c(
      "2011 sex available",
      "2011 age available",
      "2011 fasting-restricted CHG available",
      "2011 WC available",
      "2011 CVAI available",
      "2011 CHG-WC available",
      "2011 CHG-CVAI available"
    ),
    n = c(
      sum(baseline_exposure$sex_available),
      sum(baseline_exposure$age_available),
      sum(baseline_exposure$chg_available),
      sum(baseline_exposure$wc_available),
      sum(baseline_exposure$cvai_available),
      sum(baseline_exposure$chg_wc_available),
      sum(baseline_exposure$chg_cvai_available)
    ),
    denominator_n = nrow(baseline_exposure),
    stringsAsFactors = FALSE
  )
)
rownames(baseline_exposure_qc) <- NULL

score_proxy_qc <- do.call(rbind, lapply(
  c(2011L, 2013L, 2015L, 2018L, 2020L),
  function(wave) {
    rows <- cognition_panel$wave == wave
    records <- sum(rows)
    data.frame(
      wave = wave,
      records_n = records,
      protocol_score_available_n = sum(
        cognition_panel$protocol_score_available[rows], na.rm = TRUE
      ),
      protocol_score_unavailable_n = records - sum(
        cognition_panel$protocol_score_available[rows], na.rm = TRUE
      ),
      conventional_global_cognition_available_n = sum(
        cognition_panel$conventional_score_available[rows], na.rm = TRUE
      ),
      protocol_components_complete_n = sum(
        cognition_panel$protocol_components_complete[rows], na.rm = TRUE
      ),
      proxy_flag_available_wave_n = sum(
        cognition_panel$proxy_flag_available_wave[rows], na.rm = TRUE
      ),
      proxy_status_known_n = sum(
        cognition_panel$proxy_status_known[rows], na.rm = TRUE
      ),
      proxy_status_unknown_n = sum(
        !cognition_panel$proxy_status_known[rows], na.rm = TRUE
      ),
      proxy_excluded_n = sum(
        cognition_panel$proxy_excluded[rows] %in% TRUE
      ),
      protocol_score_out_of_range_n = sum(
        cognition_panel$protocol_score_out_of_range[rows], na.rm = TRUE
      ),
      process_issue_n = sum(
        cognition_panel$process_issue[rows], na.rm = TRUE
      ),
      stringsAsFactors = FALSE
    )
  }
))
rownames(score_proxy_qc) <- NULL

topcode_sensitivity_qc <- data.frame(
  metric = c(
    "2015 triglyceride top-code flag: yes",
    "2015 triglyceride top-code flag: missing",
    "2015 triglyceride top-code/value mismatch",
    "2015 CHG-CVAI available: primary definition",
    "2015 CHG-CVAI available: excluding top-coded or unknown flag"
  ),
  n = c(
    sum(exposure_panel$tg_top_coded_2015 == 1L, na.rm = TRUE),
    sum(is.na(exposure_panel$tg_top_coded_2015)),
    sum(exposure_panel$tg_topcode_value_mismatch_2015, na.rm = TRUE),
    sum(is.finite(exposure_panel$chg_cvai_2015)),
    sum(is.finite(exposure_panel$chg_cvai_excluding_topcode_2015))
  ),
  denominator_n = nrow(exposure_panel),
  stringsAsFactors = FALSE
)

panel_summary <- data.frame(
  object = c(
    "2011 blood-anchor exposure source",
    "2011/12-2015 two-wave exposure panel",
    "2011-2020 long cognition panel",
    "2015-2020 long follow-up tracking panel",
    "2011 baseline covariate panel",
    "2015/2018/2020 long assessment-age panel",
    "2015/2018/2020 long cognitive-outcome classification panel"
  ),
  records_n = c(
    nrow(wave2011_source),
    nrow(exposure_panel),
    nrow(cognition_panel),
    nrow(tracking_panel),
    nrow(covariate_panel),
    nrow(assessment_age_panel),
    nrow(cognitive_outcome_panel)
  ),
  unique_ids_n = c(
    length(unique(wave2011_source$ID)),
    length(unique(exposure_panel$ID)),
    length(unique(cognition_panel$ID)),
    length(unique(tracking_panel$ID)),
    length(unique(covariate_panel$ID)),
    length(unique(assessment_age_panel$ID)),
    length(unique(cognitive_outcome_panel$ID))
  ),
  status = "in-memory structural cohort input",
  stringsAsFactors = FALSE
)

runtime_rows[["overall"]] <- data.frame(
  phase = "total in-memory build and aggregate cohort/QC derivation",
  elapsed_seconds = elapsed_seconds(overall_started),
  stringsAsFactors = FALSE
)
runtime <- do.call(rbind, runtime_rows)
rownames(runtime) <- NULL

rules_to_data_frame <- function(rules, domain) {
  if (is.null(rules) || !length(rules)) {
    return(data.frame(
      domain = character(),
      rule = character(),
      value = character(),
      stringsAsFactors = FALSE
    ))
  }
  data.frame(
    domain = domain,
    rule = names(rules),
    value = vapply(
      rules,
      function(value) paste(as.character(value), collapse = "; "),
      character(1L)
    ),
    stringsAsFactors = FALSE
  )
}

outputs <- list(
  synthetic_tests = synthetic_tests,
  runtime = runtime,
  panel_summary = panel_summary,
  cohort_flow = cohort_flow,
  cohort_marker_overlap = cohort_marker_overlap,
  baseline_exposure_qc = baseline_exposure_qc,
  exposure_sample_flow = exposure_qc$sample_flow,
  exposure_source_joins = exposure_qc$source_joins,
  exposure_fasting_qc = exposure_qc$fasting,
  exposure_topcode_qc = exposure_qc$top_coding,
  topcode_sensitivity_qc = topcode_sensitivity_qc,
  exposure_missing_reasons = exposure_qc$missing_reasons,
  exposure_completeness = exposure_qc$exposure_completeness,
  exposure_pattern_counts = exposure_qc$pattern_counts,
  exposure_pattern_thresholds = exposure_qc$pattern_thresholds,
  exposure_build_rules = rules_to_data_frame(
    exposure_qc$build_rules,
    "exposure"
  ),
  cognition_integrity = cognition_qc$integrity,
  cognition_source_joins = cognition_qc$source_joins,
  cognition_wave_flow = cognition_qc$wave_flow,
  cognition_score_availability = cognition_qc$score_availability,
  cognition_range_checks = cognition_qc$range_checks,
  cognition_process_flags = cognition_qc$process_flags,
  cognition_time_qc = cognition_qc$time_qc,
  score_proxy_qc = score_proxy_qc,
  followup_tracking_qc = tracking_qc,
  tracking_cognition_qc = tracking_cognition_qc,
  covariate_source_joins = covariate_qc$source_joins,
  covariate_availability = covariate_qc$availability,
  covariate_categorical_distributions =
    covariate_qc$categorical_distributions,
  covariate_missing_reason_counts = covariate_qc$missing_reason_counts,
  covariate_treatment_status_counts =
    covariate_qc$treatment_status_counts,
  covariate_qc_flag_counts = covariate_qc$qc_flag_counts,
  covariate_provenance_dictionary = covariate_qc$provenance_dictionary,
  covariate_anchor_availability = covariate_anchor_qc,
  covariate_build_rules = covariate_qc$build_rules,
  assessment_age_qc = assessment_age_qc,
  cognitive_cutoff_reference_qc = frozen_cutoff_result$reference_qc,
  cognitive_cutoffs = frozen_cognitive_cutoffs$cutoffs,
  cognitive_cutoff_candidate_three_level =
    frozen_cognitive_cutoffs$candidate_norms$age_education_three_level,
  cognitive_cutoff_candidate_binary =
    frozen_cognitive_cutoffs$candidate_norms$age_education_binary,
  cognitive_cutoff_candidate_age_only =
    frozen_cognitive_cutoffs$candidate_norms$age_only,
  cognitive_cutoff_derivation_counts =
    frozen_cognitive_cutoffs$derivation_counts,
  cognitive_cutoff_specification = rules_to_data_frame(
    frozen_cognitive_cutoffs$specification,
    "cognitive impairment cutoff"
  ),
  cognitive_outcome_classification_qc = cognitive_outcome_qc,
  final_cohort_flow = final_cohort_result$flow,
  final_baseline_marker_qc = final_cohort_result$baseline_marker_qc,
  final_event_followup_state_qc =
    final_cohort_result$event_followup_state_qc,
  final_event_interval_qc = final_cohort_result$event_interval_qc,
  final_continuous_wave_qc = final_cohort_result$continuous_wave_qc,
  final_continuous_observation_count_qc =
    final_cohort_result$continuous_observation_count_qc,
  final_b_continuous_landmark_impairment_qc =
    final_cohort_result$b_continuous_landmark_impairment_qc,
  final_integration_assertions =
    final_cohort_result$integration_assertions,
  final_analysis_scope = final_cohort_result$analysis_scope,
  model_input_continuous_observation_qc =
    model_input_result$continuous_observation_qc,
  model_input_event_state_qc = model_input_result$event_state_qc,
  model_input_covariate_availability_qc =
    model_input_result$covariate_availability_qc,
  model_input_invariants = model_input_result$invariants,
  model_input_analysis_scope = model_input_result$analysis_scope,
  cognition_build_rules = rules_to_data_frame(
    cognition_qc$build_rules,
    "cognition"
  )
)

assert_aggregate_output <- function(data, name) {
  if (!is.data.frame(data)) {
    stop("Output `", name, "` is not a data.frame.", call. = FALSE)
  }
  forbidden <- c("id", "personid", "householdid", "communityid")
  forbidden_present <- names(data)[tolower(names(data)) %in% forbidden]
  if (length(forbidden_present)) {
    stop(
      "Aggregate output `", name, "` contains a participant-key column: ",
      paste(forbidden_present, collapse = ", "),
      call. = FALSE
    )
  }
  if (any(vapply(data, is.list, logical(1L)))) {
    stop("Aggregate output `", name, "` contains a list column.", call. = FALSE)
  }
  invisible(TRUE)
}
for (name in names(outputs)) {
  assert_aggregate_output(outputs[[name]], name)
}

output_files <- stats::setNames(
  file.path(output_dir, paste0("01_", names(outputs), ".csv")),
  names(outputs)
)

# Remove every participant-level object before any cohort/QC table is written.
rm(
  exposure_sources,
  exposure_panel,
  cognition_panel,
  tracking_panel,
  covariate_result,
  covariate_panel,
  assessment_age_panel,
  cognitive_outcome_panel,
  frozen_cutoff_result,
  frozen_cognitive_cutoffs,
  final_cohort_result,
  baseline_marker_panel,
  model_input_result,
  wave2011_source,
  wave2011_suffixed,
  derived_2011,
  baseline_exposure,
  cognition_ids,
  cognition_flags,
  cohort_a_work,
  cohort_b_work,
  sex_2011,
  age_2011,
  age_2011_derived,
  age_2011_reported,
  baseline_fasting_status,
  baseline_fasting_counts
)
invisible(gc())

for (name in names(outputs)) {
  utils::write.csv(
    outputs[[name]],
    output_files[[name]],
    row.names = FALSE,
    na = ""
  )
}

markdown_table <- function(data) {
  if (!nrow(data)) {
    return("_No rows._")
  }
  display <- data
  for (column in names(display)) {
    value <- display[[column]]
    if (is.numeric(value)) {
      value <- format(value, digits = 8L, trim = TRUE, scientific = FALSE)
    } else {
      value <- as.character(value)
    }
    value[is.na(value)] <- ""
    value <- gsub("|", "\\\\|", value, fixed = TRUE)
    display[[column]] <- value
  }
  header <- paste0("| ", paste(names(display), collapse = " | "), " |")
  separator <- paste0(
    "| ",
    paste(rep("---", ncol(display)), collapse = " | "),
    " |"
  )
  body <- apply(
    display,
    1L,
    function(row) paste0("| ", paste(row, collapse = " | "), " |")
  )
  c(header, separator, body)
}

report_path <- file.path(output_dir, "01_build_cohorts_report.md")
report_lines <- c(
  "# CHARLS structural cohorts, frozen cognitive cutoffs, and QC",
  "",
  "> **Boundary:** The final structural cohort tables apply the locked age, baseline memory-history, marker, cognition, landmark, and event-risk-set rules. They precede covariate imputation, complete-case restriction, IPCW estimation, and all exposure-outcome models.",
  "> The earlier availability tables remain labelled pre-exclusion upper bounds and must not be reported as final sample sizes.",
  "> No participant identifier, participant record, or individual score/exposure value was persisted.",
  "",
  paste(
    "This stage constructs the real exposure, cognition, tracking, covariate,",
    "and assessment-age panels in memory; freezes the exposure-independent",
    "2015 research-defined cognitive-impairment cutoffs; constructs final",
    "structural cohorts and model-input shapes; and persists only aggregate",
    "quality-control and availability counts. It stops before imputation and",
    "exposure-outcome modeling."
  ),
  "",
  "## Formal synthetic tests",
  "",
  markdown_table(outputs$synthetic_tests),
  "",
  "## Runtime",
  "",
  markdown_table(outputs$runtime),
  "",
  "## In-memory panel inputs",
  "",
  markdown_table(outputs$panel_summary),
  "",
  "## Availability cohort flow",
  "",
  markdown_table(outputs$cohort_flow),
  "",
  "This section is the pre-exclusion availability audit retained for reconciliation. It is not the final flow.",
  "",
  "## Marker overlap within cognition-available anchors",
  "",
  markdown_table(outputs$cohort_marker_overlap),
  "",
  "## Baseline exposure and fasting QC",
  "",
  markdown_table(outputs$baseline_exposure_qc),
  "",
  "## Two-wave fasting QC",
  "",
  markdown_table(outputs$exposure_fasting_qc),
  "",
  "## Triglyceride top-code QC and sensitivity availability",
  "",
  markdown_table(outputs$exposure_topcode_qc),
  "",
  markdown_table(outputs$topcode_sensitivity_qc),
  "",
  "## Score and proxy QC",
  "",
  markdown_table(outputs$score_proxy_qc),
  "",
  "The protocol score is the primary harmonized score used for cohort availability. Conventional global cognition availability is retained as QC only. Proxy status is reported separately because some waves have no released proxy flag in the locked map.",
  "",
  "## Follow-up tracking and competing-death QC",
  "",
  markdown_table(outputs$followup_tracking_qc),
  "",
  markdown_table(outputs$tracking_cognition_qc),
  "",
  "Wave tracking separates death from alive cognitive nonresponse. A valid protocol score and `died=1` must never coexist at the same wave.",
  "",
  "## Baseline covariate harmonization QC",
  "",
  markdown_table(outputs$covariate_source_joins),
  "",
  markdown_table(outputs$covariate_anchor_availability),
  "",
  "The primary adjustment candidates use 2011/12 timing. Extended variables with unresolved routing remain sensitivity-only or deferred under the locked covariate audit.",
  "",
  "## Assessment-age and frozen cognitive-cutoff QC",
  "",
  markdown_table(outputs$assessment_age_qc),
  "",
  markdown_table(outputs$cognitive_cutoff_reference_qc),
  "",
  markdown_table(outputs$cognitive_cutoffs),
  "",
  markdown_table(outputs$cognitive_outcome_classification_qc),
  "",
  paste(
    "Cutoffs are unweighted 2015 mean minus one sample SD within the locked",
    "age-by-education strata. The reference sample is linked to the 2011",
    "baseline demographic roster and is independent of blood collection and",
    "marker availability. The comparison operator is `<=`."
  ),
  "",
  "## Final marker-specific structural cohort flow",
  "",
  markdown_table(outputs$final_cohort_flow),
  "",
  markdown_table(outputs$final_integration_assertions),
  "",
  paste(
    "Cohort B-continuous retains participants classified as impaired in 2015.",
    "Only B-event excludes baseline impairment, and its risk set is formed",
    "without requiring a future cognitive score. Every final flow reconciles",
    "to the full 2011 blood-anchor denominator."
  ),
  "",
  "## Final continuous-cohort observation QC",
  "",
  markdown_table(outputs$final_continuous_wave_qc),
  "",
  markdown_table(outputs$final_continuous_observation_count_qc),
  "",
  markdown_table(outputs$final_b_continuous_landmark_impairment_qc),
  "",
  "## B-event competing-death and interval QC",
  "",
  markdown_table(outputs$final_event_followup_state_qc),
  "",
  markdown_table(outputs$final_event_interval_qc),
  "",
  "Death is retained as a competing event. Alive cognitive nonresponse and unknown/lost status remain distinct. A first observed 2020 impairment after missing 2018 cognition retains the wider interval from the last confirmed nonimpaired assessment.",
  "",
  "## Model-input construction QC",
  "",
  markdown_table(outputs$model_input_continuous_observation_qc),
  "",
  markdown_table(outputs$model_input_event_state_qc),
  "",
  markdown_table(outputs$model_input_covariate_availability_qc),
  "",
  markdown_table(outputs$model_input_invariants),
  "",
  paste(
    "The three ID-bearing model inputs exist only in memory. Continuous times",
    "are strictly increasing within participant; cognition after death is a",
    "hard failure; and visit-state event rows preserve wider first-detection",
    "intervals without assigning exact or midpoint event times."
  ),
  "",
  "## Aggregate output inventory",
  "",
  paste0("- `", basename(unname(output_files)), "`"),
  "",
  "All CSV files are aggregate-only. The real in-memory panels and all ID-bearing working objects were removed before these files were written."
)
writeLines(report_lines, report_path, useBytes = TRUE)

message(
  "Completed aggregate-only structural cohort build. Report: ",
  normalizePath(report_path, winslash = "/", mustWork = TRUE)
)
