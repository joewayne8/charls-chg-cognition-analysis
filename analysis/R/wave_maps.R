# Locked archive-member and variable mappings for the analysis.

exposure_wave_maps <- list(
  wave2011 = list(
    id = "ID",
    blood = c(
      tc_mg_dl = "newcho",
      hdl_mg_dl = "newhdl",
      glucose_mg_dl = "newglu",
      tg_mg_dl = "newtg",
      fasting = "qc1_va003",
      blood_weight = "bloodweight"
    ),
    biomarker = c(
      waist_cm = "qm002",
      height_cm = "qi002",
      weight_kg = "ql002",
      sbp_1 = "qa003",
      sbp_2 = "qa007",
      sbp_3 = "qa011",
      dbp_1 = "qa004",
      dbp_2 = "qa008",
      dbp_3 = "qa012"
    ),
    demographic = c(
      sex = "rgender",
      birth_year = "ba002_1",
      birth_month = "ba002_2",
      birth_day = "ba002_3",
      age_reported = "ba004",
      education = "bd001"
    )
  ),
  wave2015 = list(
    id = "ID",
    blood = c(
      tc_mg_dl = "bl_cho",
      hdl_mg_dl = "bl_hdl",
      glucose_mg_dl = "bl_glu",
      tg_mg_dl = "bl_tg",
      fasting = "bl_fasting",
      tg_top_coded = "bl_top_coding_tg",
      blood_weight = "Blood_weight"
    ),
    biomarker = c(
      waist_cm = "qm002",
      height_cm = "qi002",
      weight_kg = "ql002",
      sbp_1 = "qa003",
      sbp_2 = "qa007",
      sbp_3 = "qa011",
      dbp_1 = "qa004",
      dbp_2 = "qa008",
      dbp_3 = "qa012"
    ),
    demographic = c(
      sex = "ba000_w2_3",
      birth_year = "ba004_w3_1",
      birth_month = "ba004_w3_2",
      birth_day = "ba004_w3_3",
      birth_year_fallback = "ba002_1",
      birth_month_fallback = "ba002_2",
      birth_day_fallback = "ba002_3",
      education_update = "bd001_w2_4"
    ),
    sample = c(
      interview_year = "iyear",
      interview_month = "imonth"
    )
  )
)

covariate_wave_maps <- list(
  wave2011 = list(
    demographic = c(
      id = "ID", household_id = "householdID", community_id = "communityID",
      age_reported = "ba004", birth_year = "ba002_1",
      birth_month = "ba002_2", sex = "rgender", education = "bd001",
      hukou = "bc001", marital = "be001"
    ),
    interview = c(
      id = "ID", interview_year = "iyear", interview_month = "imonth"
    ),
    health_simple = c(
      id = "ID", ever_smoked = "da059", still_smoking = "da061",
      alcohol_current = "da067", alcohol_prior = "da069",
      sleep_hours = "da049", distance_vision = "da033",
      near_vision = "da034", hearing_aid = "da038", hearing = "da039"
    ),
    cesd10 = sprintf("dc%03d", 9:18),
    adl = sprintf("db%03d", 10:15),
    diagnoses = c(
      hypertension = "da007_1_", diabetes = "da007_3_",
      heart_problems = "da007_7_", stroke = "da007_8_",
      memory_related_disease = "da007_12_"
    ),
    medications = list(
      hypertension = c("da011s1", "da011s2", "da011s3"),
      diabetes = c("da014s1", "da014s2", "da014s3", "da014s4"),
      heart_problems = paste0("da010_7_s", 1:4),
      stroke = paste0("da019s", 1:6),
      memory_related_disease = paste0("da010_12_s", 1:4)
    ),
    social_participation = paste0("da056s", 1:12),
    area = c(community_id = "communityID", urban_nbs = "urban_nbs",
             area_type = "areatype"),
    household = list(
      household_id = "householdID",
      durable_assets = paste0("ha065s", 1:18)
    )
  )
)

cognition_wave_maps <- list(
  wave2011 = list(
    id = "ID",
    immediate_trials = list(sprintf("dc006s%d", 1:11)),
    delayed = sprintf("dc027s%d", 1:11),
    orientation = c("dc001s1", "dc001s2", "dc001s3", "dc002", "dc003"),
    serial_status = character(),
    serial_answers = sprintf("dc%03d", 19:23),
    drawing = "dc025",
    proxy = "proxy"
  ),
  wave2013 = list(
    id = "ID",
    immediate_trials = lapply(1:3, function(trial) {
      sprintf("dc006_%d_s%d", trial, 1:11)
    }),
    delayed = sprintf("dc027s%d", 1:11),
    orientation = c("dc001s1", "dc001s2", "dc001s3", "dc002", "dc003"),
    serial_status = character(),
    serial_answers = sprintf("dc%03d", 19:23),
    drawing = "dc025",
    proxy = character()
  ),
  wave2015 = list(
    id = "ID",
    immediate_trials = list(sprintf("dc006s%d", 1:12)),
    delayed = sprintf("dc027s%d", 1:12),
    orientation = c("dc001s1", "dc001s2", "dc001s3", "dc002", "dc003"),
    serial_status = character(),
    serial_answers = sprintf("dc%03d", 19:23),
    drawing = "dc025",
    proxy = "proxy"
  ),
  wave2018 = list(
    id = "ID",
    immediate_trials = lapply(c("dc028", "dc029", "dc030"), function(prefix) {
      sprintf("%s_w4_s%d", prefix, 1:12)
    }),
    delayed = sprintf("dc047_w4_s%d", 1:12),
    orientation = c("dc001_w4", "dc002_w4", "dc003_w4", "dc005_w4", "dc006_w4"),
    serial_status = sprintf("dc014_w4_%d", 1:5),
    serial_answers = sprintf("dc014_w4_%d_1", 1:5),
    drawing = "dc024_w4",
    proxy = character()
  ),
  wave2020 = list(
    id = "ID",
    immediate_trials = list(
      c(sprintf("dc012_s%d", 1:12), "dc012_s13"),
      sprintf("dc013_s%d", 1:12),
      sprintf("dc014_s%d", 1:12)
    ),
    delayed = sprintf("dc028_s%d", 1:12),
    orientation = sprintf("dc%03d", 1:5),
    serial_status = sprintf("dc007_%d", 1:5),
    serial_answers = sprintf("dc007_%d_1", 1:5),
    drawing = "dc009",
    proxy = "proxy_5"
  )
)

expected_serial_7_answers <- c(93, 86, 79, 72, 65)

cognition_date_maps <- list(
  wave2011 = list(member_role = "weight", year = "iyear", month = "imonth"),
  wave2013 = list(member_role = "weight", year = "iyear", month = "imonth"),
  wave2015 = list(member_role = "sample", year = "iyear", month = "imonth"),
  wave2018 = list(member_role = "sample", year = "iyear", month = "imonth"),
  wave2020 = list(member_role = "sample", year = "iyear", month = "imonth")
)

# Wave-level tracking fields used to distinguish a competing death from an
# alive participant whose cognition was not observed. The attached `died`
# labels are 0 = Alive and 1 = Died in all three Sample_Infor releases.
followup_tracking_maps <- list(
  wave2015 = c(
    id = "ID", died = "died", interview_year = "iyear",
    interview_month = "imonth"
  ),
  wave2018 = c(
    id = "ID", died = "died", interview_year = "iyear",
    interview_month = "imonth"
  ),
  wave2020 = c(
    id = "ID", died = "died", interview_year = "iyear",
    interview_month = "imonth"
  )
)

# Supplemental death dates have heterogeneous precision and are not used to
# manufacture exact day-level event times in the primary interval analysis.
exit_date_maps <- list(
  wave2013 = c(
    id = "ID", death_year = "exb001_1", death_month = "exb001_2"
  ),
  wave2020 = c(
    id = "ID", death_year = "exb001_1", death_month = "exb001_2",
    death_day = "exb001_3"
  )
)

assessment_age_maps <- list(
  wave2015 = list(
    demographic = c(
      id = "ID", birth_year = "ba004_w3_1", birth_month = "ba004_w3_2",
      birth_year_fallback = "ba002_1", birth_month_fallback = "ba002_2",
      route_status = "ba002", calendar_type = "ba003"
    ),
    sample = c(
      id = "ID", interview_year = "iyear", interview_month = "imonth"
    )
  ),
  wave2018 = list(
    demographic = c(
      id = "ID", birth_year = "ba004_w3_1", birth_month = "ba004_w3_2",
      birth_year_fallback = "ba002_1", birth_month_fallback = "ba002_2",
      route_status = "ba005_w4", calendar_type = "ba003"
    ),
    sample = c(
      id = "ID", interview_year = "iyear", interview_month = "imonth"
    )
  ),
  wave2020 = list(
    demographic = c(
      id = "ID", age_reported = "xrage", birth_year = "ba003_1",
      birth_month = "ba003_2", birth_year_fallback = "zrbirthyear"
    ),
    sample = c(
      id = "ID", interview_year = "iyear", interview_month = "imonth"
    )
  )
)

valid_word_option_numbers <- 1:10

nonword_option_numbers <- list(
  wave2011 = c(none = 11),
  wave2013 = c(none = 11),
  wave2015 = c(none = 11, refused = 12),
  wave2018 = c(none = 11, refused = 12),
  wave2020 = c(none = 11, refused = 12, unable = 13)
)
