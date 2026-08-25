# Pure exposure-construction functions. These functions do not perform file I/O.

as_plain_numeric <- function(x) {
  if (inherits(x, "haven_labelled") || inherits(x, "haven_labelled_spss")) {
    x <- haven::zap_labels(haven::zap_missing(x))
  }
  as.numeric(x)
}

replace_codes_with_na <- function(x, codes = numeric()) {
  x <- as_plain_numeric(x)
  x[x %in% codes] <- NA_real_
  x
}

positive_or_na <- function(x) {
  x <- as_plain_numeric(x)
  x[!is.finite(x) | x <= 0] <- NA_real_
  x
}

canonical_charls_id <- function(id) {
  id <- trimws(as.character(id))
  id[id %in% c("", ".", "NA")] <- NA_character_
  old <- !is.na(id) & nchar(id) == 11L
  id[old] <- paste0(
    substr(id[old], 1L, 9L),
    "0",
    substr(id[old], 10L, 11L)
  )
  id
}

compute_bmi <- function(weight_kg, height_cm) {
  weight_kg <- positive_or_na(weight_kg)
  height_cm <- positive_or_na(height_cm)
  bmi <- weight_kg / (height_cm / 100)^2
  bmi[!is.finite(bmi)] <- NA_real_
  bmi
}

compute_chg <- function(tc_mg_dl, glucose_mg_dl, hdl_mg_dl) {
  tc_mg_dl <- positive_or_na(tc_mg_dl)
  glucose_mg_dl <- positive_or_na(glucose_mg_dl)
  hdl_mg_dl <- positive_or_na(hdl_mg_dl)
  ratio <- (tc_mg_dl * glucose_mg_dl) / (2 * hdl_mg_dl)
  out <- log(ratio)
  out[!is.finite(out)] <- NA_real_
  out
}

compute_cvai <- function(
    sex,
    age_years,
    bmi_kg_m2,
    waist_cm,
    tg_mg_dl,
    hdl_mg_dl) {
  sex <- tolower(trimws(as.character(sex)))
  male <- sex %in% c("1", "m", "male", "man")
  female <- sex %in% c("2", "f", "female", "woman")
  age_years <- as_plain_numeric(age_years)
  bmi_kg_m2 <- positive_or_na(bmi_kg_m2)
  waist_cm <- positive_or_na(waist_cm)
  tg_mmol_l <- positive_or_na(tg_mg_dl) / 88.57
  hdl_mmol_l <- positive_or_na(hdl_mg_dl) / 38.67

  out <- rep(NA_real_, length(age_years))
  complete <- is.finite(age_years) & is.finite(bmi_kg_m2) &
    is.finite(waist_cm) & is.finite(tg_mmol_l) &
    is.finite(hdl_mmol_l)
  use_male <- complete & male
  use_female <- complete & female

  out[use_male] <- -267.93 +
    0.68 * age_years[use_male] +
    0.03 * bmi_kg_m2[use_male] +
    4.00 * waist_cm[use_male] +
    22.00 * log10(tg_mmol_l[use_male]) -
    16.32 * hdl_mmol_l[use_male]

  out[use_female] <- -187.32 +
    1.71 * age_years[use_female] +
    4.23 * bmi_kg_m2[use_female] +
    1.12 * waist_cm[use_female] +
    39.76 * log10(tg_mmol_l[use_female]) -
    11.66 * hdl_mmol_l[use_female]
  out
}

compute_visit_exposures <- function(
    tc_mg_dl,
    glucose_mg_dl,
    hdl_mg_dl,
    tg_mg_dl,
    waist_cm,
    weight_kg,
    height_cm,
    sex,
    age_years,
    cvai_age_years = age_years) {
  bmi <- compute_bmi(weight_kg, height_cm)
  chg <- compute_chg(tc_mg_dl, glucose_mg_dl, hdl_mg_dl)
  cvai <- compute_cvai(
    sex = sex,
    age_years = cvai_age_years,
    bmi_kg_m2 = bmi,
    waist_cm = waist_cm,
    tg_mg_dl = tg_mg_dl,
    hdl_mg_dl = hdl_mg_dl
  )
  data.frame(
    bmi = bmi,
    chg = chg,
    wc = positive_or_na(waist_cm),
    cvai = cvai,
    chg_wc = chg * positive_or_na(waist_cm),
    chg_cvai = chg * cvai
  )
}

elapsed_years <- function(date_early, date_late) {
  as.numeric(as.Date(date_late) - as.Date(date_early)) / 365.25
}

elapsed_years_from_year_month <- function(
    year_early, month_early, year_late, month_late) {
  year_early <- as_plain_numeric(year_early)
  month_early <- as_plain_numeric(month_early)
  year_late <- as_plain_numeric(year_late)
  month_late <- as_plain_numeric(month_late)
  valid <- is.finite(year_early) & is.finite(year_late) &
    month_early %in% 1:12 & month_late %in% 1:12
  out <- rep(NA_real_, length(year_early))
  out[valid] <- (
    (year_late[valid] * 12 + month_late[valid]) -
      (year_early[valid] * 12 + month_early[valid])
  ) / 12
  out[out <= 0] <- NA_real_
  out
}

two_point_metrics <- function(x_early, x_late, date_early, date_late) {
  x_early <- as_plain_numeric(x_early)
  x_late <- as_plain_numeric(x_late)
  years <- elapsed_years(date_early, date_late)
  valid <- is.finite(x_early) & is.finite(x_late) &
    is.finite(years) & years > 0
  twa <- cumulative <- annual_change <- rep(NA_real_, length(x_early))
  twa[valid] <- (x_early[valid] + x_late[valid]) / 2
  cumulative[valid] <- twa[valid] * years[valid]
  annual_change[valid] <- (x_late[valid] - x_early[valid]) / years[valid]
  data.frame(
    exposure_interval_years = ifelse(valid, years, NA_real_),
    twa = twa,
    cumulative = cumulative,
    annual_change = annual_change
  )
}

baseline_sex_specific_thresholds <- function(x, sex) {
  x <- as_plain_numeric(x)
  sex <- as.character(sex)
  groups <- unique(sex[!is.na(sex)])
  stats::setNames(
    vapply(groups, function(g) stats::median(x[sex == g], na.rm = TRUE), numeric(1)),
    groups
  )
}

classify_two_point_pattern <- function(x_early, x_late, sex, thresholds) {
  x_early <- as_plain_numeric(x_early)
  x_late <- as_plain_numeric(x_late)
  sex <- as.character(sex)
  cutpoint <- unname(thresholds[sex])
  valid <- is.finite(x_early) & is.finite(x_late) & is.finite(cutpoint)
  early_high <- x_early >= cutpoint
  late_high <- x_late >= cutpoint
  out <- rep(NA_character_, length(x_early))
  out[valid & !early_high & !late_high] <- "low-low"
  out[valid & !early_high & late_high] <- "low-high"
  out[valid & early_high & !late_high] <- "high-low"
  out[valid & early_high & late_high] <- "high-high"
  factor(out, levels = c("low-low", "low-high", "high-low", "high-high"))
}

z_score_from_reference <- function(x, reference = x) {
  reference <- as_plain_numeric(reference)
  center <- mean(reference, na.rm = TRUE)
  spread <- stats::sd(reference, na.rm = TRUE)
  if (!is.finite(spread) || spread <= 0) {
    stop("Reference standard deviation must be finite and positive.")
  }
  (as_plain_numeric(x) - center) / spread
}

run_exposure_score_self_tests <- function() {
  stopifnot(
    identical(canonical_charls_id("12345678901"), "123456789001"),
    identical(canonical_charls_id("123456789012"), "123456789012")
  )
  expected_chg <- log((200 * 100) / (2 * 50))
  stopifnot(isTRUE(all.equal(compute_chg(200, 100, 50), expected_chg)))
  stopifnot(isTRUE(all.equal(compute_bmi(70, 175), 70 / 1.75^2)))
  metrics <- two_point_metrics(
    1,
    3,
    as.Date("2011-07-01"),
    as.Date("2015-07-01")
  )
  expected_years <- as.numeric(
    as.Date("2015-07-01") - as.Date("2011-07-01")
  ) / 365.25
  stopifnot(
    isTRUE(all.equal(metrics$twa, 2)),
    isTRUE(all.equal(metrics$cumulative, 2 * expected_years)),
    isTRUE(all.equal(metrics$annual_change, 2 / expected_years))
  )
  invisible(TRUE)
}
