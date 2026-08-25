# Public, path-sanitized configuration for the CHARLS analysis.
#
# The analytic constants and archive-member names are unchanged from the
# frozen analysis. Local source-archive locations were replaced by portable
# project-relative defaults. Environment variables always take precedence.

env_or <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (nzchar(value)) value else default
}

project_root <- normalizePath(
  env_or("CHARLS_PROJECT_ROOT", getwd()),
  winslash = "/",
  mustWork = TRUE
)

analysis_dir <- file.path(project_root, "analysis")
output_dir <- file.path(analysis_dir, "output")
data_dir <- file.path(project_root, "data", "charls")

archive_paths <- c(
  wave2011_questionnaire = env_or(
    "CHARLS_2011_QUESTIONNAIRE",
    file.path(data_dir, "household_and_community_questionnaire_data.rar")
  ),
  wave2011_blood = env_or(
    "CHARLS_2011_BLOOD",
    file.path(data_dir, "Blood_2011.zip")
  ),
  wave2013 = env_or(
    "CHARLS_2013_ARCHIVE",
    file.path(data_dir, "CHARLS2013_Dataset.zip")
  ),
  wave2015_questionnaire = env_or(
    "CHARLS_2015_ARCHIVE",
    file.path(data_dir, "CHARLS2015r.zip")
  ),
  wave2015_blood = env_or(
    "CHARLS_2015_BLOOD",
    file.path(data_dir, "Blood-2015.zip")
  ),
  wave2018 = env_or(
    "CHARLS_2018_ARCHIVE",
    file.path(data_dir, "CHARLS2018r.zip")
  ),
  wave2020 = env_or(
    "CHARLS_2020_ARCHIVE",
    file.path(data_dir, "CHARLS2020r.zip")
  )
)

archive_members <- list(
  wave2011 = c(
    biomarker = "biomarkers.dta",
    demographic = "demographic_background.dta",
    health = "health_status_and_functioning.dta",
    household_income = "household_income.dta",
    psu = "psu.dta",
    weight = "weight.dta",
    blood = "Blood_20140429.dta"
  ),
  wave2013 = c(
    demographic = "Demographic_Background.dta",
    health = "Health_Status_and_Functioning.dta",
    biomarker = "Biomarker.dta",
    exit = "Exit_Interview.dta",
    weight = "Weights.dta"
  ),
  wave2015 = c(
    biomarker = "Biomarker.dta",
    demographic = "Demographic_Background.dta",
    health = "Health_Status_and_Functioning.dta",
    sample = "Sample_Infor.dta",
    weight = "Weights.dta",
    blood = "Blood.dta"
  ),
  wave2018 = c(
    cognition = "Cognition.dta",
    demographic = "Demographic_Background.dta",
    health = "Health_Status_and_Functioning.dta",
    sample = "Sample_Infor.dta",
    weight = "Weights.dta"
  ),
  wave2020 = c(
    demographic = "Demographic_Background.dta",
    exit = "Exit_Module.dta",
    health = "Health_Status_and_Functioning.dta",
    sample = "Sample_Infor.dta",
    weight = "Weights.dta"
  )
)

analysis_constants <- list(
  landmark_year = 2015L,
  primary_exposure = "chg_wc_twa",
  key_secondary_exposure = "chg_cvai_twa",
  primary_cognition_immediate_trial = 1L,
  fasting_yes_code = 1,
  fasting_no_code = 2,
  anthropometric_invalid_codes = c(993, 999),
  height_min_cm = 100,
  height_max_cm = 210,
  weight_max_kg = 150,
  tg_2015_top_code_mg_dl = 500,
  minimum_age = 45,
  impairment_sd_cutoff = -1,
  impairment_sparse_stratum_n = 100L,
  ipcw_lower_quantile = 0.01,
  ipcw_upper_quantile = 0.99,
  spline_probabilities = c(0.05, 0.35, 0.65, 0.95),
  winsor_probabilities = c(0.005, 0.995),
  imputation_count = 30L,
  bootstrap_repetitions = 500L,
  random_seed = 20260817L
)

required_r_packages <- c(
  "haven", "data.table", "dplyr", "tidyr", "lme4", "nlme",
  "clubSandwich", "nnet", "survival", "mice", "survey", "splines",
  "ggplot2", "broom"
)
