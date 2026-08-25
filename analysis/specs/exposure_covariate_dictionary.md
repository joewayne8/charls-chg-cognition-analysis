# Locked Exposure and Covariate Dictionary

**Status:** Locked for implementation (version 1.0)  
**Landmark:** 2015  
**Primary exposure:** CHG-WC  
**Key secondary exposure:** CHG-CVAI  
**Evidence boundary:** This specification was prepared from archive/file names, Stata storage types, variable labels, attached value labels, and official CHARLS release documentation. No participant-level values were read or displayed during the metadata audit.

Any departure from this document requires a dated amendment made before outcome modelling. A source-variable conflict, unverified unit, or failed identifier check is a hard stop; it must not be resolved by inspecting associations with an outcome.

## 1. Source files and analysis keys

| Wave | Domain | Locked source/member | Join key |
|---|---|---|---|
| 2011/12 | Questionnaire | `household_and_community_questionnaire_data.rar`: `demographic_background.dta`, `health_status_and_functioning.dta`, `biomarkers.dta`, `weight.dta`, and `psu.dta` | converted 12-character `ID` |
| 2011/12 | Blood | `Blood_2011.zip`: `Blood_20140429.dta` | converted 12-character `ID` |
| 2015 | Questionnaire | `CHARLS2015r.zip`: `Demographic_Background.dta`, `Health_Status_and_Functioning.dta`, `Biomarker.dta`, `Weights.dta`, and `Sample_Infor.dta` | released 12-character `ID` |
| 2015 | Blood | `Blood-2015.zip`: `Blood.dta` | released 12-character `ID` |

The canonical person key is the harmonized 12-character `ID`. `householdID` and `communityID` are retained as string design/linkage fields and are never treated as numeric quantities.

## 2. Identifier harmonization

### 2.1 Immutable string rules

- Read `ID`, `householdID`, and `communityID` as strings. Preserve leading zeroes, character case, and fixed widths.
- Do not convert identifiers to floating point, trim internal characters, or use a numeric display format.
- Expected released widths are: 2011 `ID` = 11 characters, 2011 `householdID` = 9, 2015 `ID` = 12, 2015 `householdID` = 10, and `communityID` = 7 in both waves.
- Unexpected widths, duplicated person keys, or inconsistent person-to-household nesting are merge failures, not missing-data problems.

### 2.2 Official 2011-to-new-ID conversion

The Wave 2 release note specifies that a zero be appended as the tenth household character and that the two-character within-household person suffix then be appended to the adjusted household identifier:

```text
householdID_new = householdID_2011 + "0"
ID_new          = householdID_new + substr(ID_2011, -2, 2)
```

For the 2011 blood file, which contains `ID` but not `householdID`, the equivalent locked construction is:

```text
householdID_2011 = substr(ID_2011, 1, 9)
householdID_new  = substr(ID_2011, 1, 9) + "0"
ID_new           = substr(ID_2011, 1, 9) + "0" + substr(ID_2011, -2, 2)
```

The inserted zero is therefore the tenth household character; it is **not** appended to the end of the 11-character person ID. `communityID` is unchanged across these releases.

Before any analytic merge, assert all of the following:

1. The original 2011 questionnaire `householdID` equals the first nine characters of its original `ID`.
2. Converted household and person identifiers have lengths 10 and 12, respectively.
3. Each within-file person key is unique, or every duplicate is reconciled from documented release metadata before proceeding.
4. Questionnaire-to-blood linkage within each wave is one-to-one on person `ID` after restricting to the intended file populations.
5. Cross-wave linkage uses converted 2011 `ID` to released 2015 `ID`; it never uses names, birth dates, or row order.

## 3. Raw exposure-component dictionary

| Construct | 2011/12 variable | 2015 variable | Locked analytic unit | Rule |
|---|---|---|---|---|
| Fasting status | `qc1_va003` | `bl_fasting` | binary Yes/No | See Section 5; this is a status flag, not fasting duration. |
| Glucose | `newglu` | `bl_glu` | mg/dL | Call it fasting blood glucose (FBG) only when fasting status is Yes. |
| Total cholesterol (TC) | `newcho` | `bl_cho` | mg/dL | Use the released laboratory value without unit conversion in CHG. |
| HDL cholesterol (HDL-C) | `newhdl` | `bl_hdl` | mg/dL for CHG; mmol/L for CVAI | Derive the mmol/L copy as `HDL-C_mg_dL / 38.67`. |
| Triglycerides (TG) | `newtg` | `bl_tg` | mg/dL source; mmol/L for CVAI | Derive `TG_mmol_L = TG_mg_dL / 88.57`; see 2015 top-code rules below. |
| 2015 TG top-code flag | not released | `bl_top_coding_tg` | binary | `1 = Yes`, `0 = No`; the released top-coded value is 500 mg/dL. |
| Waist circumference (WC) | `qm002` | `qm002` | cm | Use participant waist measurement, not a questionnaire proxy. |
| Height | `qi002` | `qi002` | cm | `qh006`/`qh006_1` belongs to the chair-stand module and is prohibited as participant height. |
| Weight | `ql002` | `ql002` | kg | Use measured weight. |
| Sex | `rgender` | `ba000_w2_3` | Male/Female | Baseline sex selects the sex-specific CVAI equation; any cross-wave disagreement is flagged and not silently switched. The audited 2015 demographic file does not contain `xrgender`, so it is not a required QC field. |
| Age | `ba004`; DOB components `ba002_1`, `ba002_2`, `ba002_3` for QC | DOB components `ba004_w3_1`, `ba004_w3_2`, `ba004_w3_3`; interview year/month `iyear`, `imonth` | years | Primary longitudinal CVAI uses age fixed at the 2011/12 value; visit-specific age is a sensitivity exposure. |

The blood-file labels explicitly identify mg/dL for glucose, TC, HDL-C, and TG. The official 2011 Physical Examination Questionnaire and 2015 Biomarker Questionnaire confirm centimetres for height and waist circumference, kilograms for weight, and special codes `993` (unable to measure) and `999` (refusal). They also document entry maxima of 210 cm for height and 150 kg for weight. These codes and out-of-range height/weight values are converted to missing with source-specific flags; no distribution-derived waist cutoff is imposed.

## 4. Derived exposure rules

### 4.1 Component calculations

Use full stored precision; round only for presentation. All logarithms and products are calculated after the unit, fasting, missingness, and positivity checks in Sections 5-7.

```text
BMI_kg_m2 = weight_kg / (height_cm / 100)^2

CHG = ln[(TC_mg_dL * FBG_mg_dL) / (2 * HDL_C_mg_dL)]

CHG_WC = CHG * WC_cm
```

`ln` denotes the natural logarithm. TC, FBG, and HDL-C must all be in mg/dL in the CHG formula. The primary marker is `CHG_WC`.

CVAI is calculated after converting TG and HDL-C to mmol/L:

```text
TG_mmol_L    = TG_mg_dL / 88.57
HDL_C_mmol_L = HDL_C_mg_dL / 38.67

CVAI_male = -267.93
            + 0.68 * age_years
            + 0.03 * BMI_kg_m2
            + 4.00 * WC_cm
            + 22.00 * log10(TG_mmol_L)
            - 16.32 * HDL_C_mmol_L

CVAI_female = -187.32
              + 1.71 * age_years
              + 4.23 * BMI_kg_m2
              + 1.12 * WC_cm
              + 39.76 * log10(TG_mmol_L)
              - 11.66 * HDL_C_mmol_L

CHG_CVAI = CHG * CVAI
```

`log10` denotes the base-10 logarithm. Do not truncate a negative CVAI to zero. `CHG_CVAI` is the key secondary marker.

### 4.2 Age-fixed and visit-age CVAI

- **Primary longitudinal construction:** calculate both `CVAI_2011_agefixed` and `CVAI_2015_agefixed` using the same valid 2011/12 age term. All other components remain wave specific. This prevents change in CVAI from being mechanically generated by four years of aging.
- **Risk-marker sensitivity:** calculate raw visit-specific CVAI using age at each visit. For 2015, derive completed years only when birth year/month and interview year/month are documented: `iyear - birth_year - I(imonth < birth_month)`. Do not impute a missing birth month merely to manufacture visit-specific CVAI.
- Preserve both versions with explicit suffixes. Never overwrite raw visit-age CVAI with age-fixed CVAI.

### 4.3 Time-indexed exposure summaries

For each `X` in CHG, WC, CVAI, CHG-WC, and CHG-CVAI, preserve `X_2011`, `X_2015`, and the actual elapsed time `dt_years` between measurements.

```text
TWA_X               = {[(X_2011 + X_2015) / 2] * dt_years} / dt_years
cumulative_burden_X = [(X_2011 + X_2015) / 2] * dt_years
annual_change_X     = (X_2015 - X_2011) / dt_years
```

- With two complete measurements, the time-weighted average (TWA) is algebraically their mean, while cumulative burden retains the actual exposure-window duration.
- `dt_years` must come from documented assessment dates (days/365.25 when days are available; months/12 when only months are available). It must be positive. Do not substitute a universal four-year interval.
- The primary longitudinal exposure is TWA CHG-WC. TWA CHG-CVAI is key secondary. Baseline, cumulative burden, and annual rate of change are prespecified secondary parameterizations.
- For secondary **two-point longitudinal patterns**, define high versus low by the sex-specific median of the 2011/12 exposure among participants eligible for the exposure window, freeze that threshold, and apply it to both waves. The four labels are low-low, low-high, high-low, and high-high. A sensitivity analysis uses the corresponding overall (not sex-specific) baseline median. These categories are not called trajectories and are not fitted as latent classes.
- Continuous values, scaled per one landmark-cohort standard deviation, remain the inferential default. Quartiles and two-point longitudinal patterns do not replace the continuous analysis.

## 5. Fasting-status lock

The released sources provide a binary fasting response, not a measured number of fasting hours.

- Harmonize to `fasting_yes = 1` for the source response **Yes**, `0` for **No**, and missing otherwise.
- In 2015, the attached value label is `bl_fasting: 1 = Yes, 2 = No`.
- In 2011, `qc1_va003` is labelled “Fasting” but has no attached value-label table in the audited file. The locked mapping is `1 = Yes`, `2 = No`, treated explicitly as a documented inference: code 1 accounts for 91.7% of the full blood file and 92.2% of the linked panel, matching the official blood guide's statement that more than 92% reported fasting, and it is continuous with the attached 2015 mapping. This is not represented as a direct 2011 value-label verification; the all-sample fasting-status-adjusted sensitivity is mandatory.
- Primary CHG-based exposure construction requires fasting status Yes at both blood waves. There is no `>=8 h` criterion because fasting duration is not released in these audited fields.
- A prespecified sensitivity analysis may include all otherwise eligible glucose samples and adjust for wave-specific fasting status (Yes/No/unknown). In that analysis, name the component `glucose`, not FBG, and label the resulting index an all-sample glucose-based CHG sensitivity.
- Never create, impute, or adjust for fasting hours from the binary response.

## 6. Covariate dictionary and harmonization

Covariate timing must be stated in every model table. Baseline attributes are taken from 2011/12 unless a landmark value is explicitly prespecified. Post-landmark values must not be used as baseline confounders.

| Covariate | 2011/12 source | 2015 source | Locked rule |
|---|---|---|---|
| Sex | `rgender` (`1 Male`, `2 Female`) | `ba000_w2_3` | Use baseline value as a factor and as the CVAI equation selector. Resolve a discrepancy from documentation; otherwise set the derived sex-dependent exposure missing. The current archive contains no `xrgender` field in the 2015 demographic module. |
| Age | `ba004`; `ba002_1/2/3` for QC | `ba004_w3_1/2/3`; `iyear`, `imonth` | Keep continuous years. Use baseline age for age-fixed CVAI; visit age only in the named sensitivity. |
| Education | `bd001` (ordered levels 1-11) | `bd001_w2_4` (levels 1-11; `12 No Change`) | Treat 2015 code 12 as carry-forward from the preceding valid education value, never as a twelfth attainment level. Preserve the ordered categories; any collapse must be specified before modelling and based on labels, not outcome associations. |
| Smoking | `da059`, `da061` | `da061`, with `da059`, `zda059`, and `da061_w3` for routing/QC | Harmonize never/former/current. In 2011: never if never smoked; current if ever smoked and still smoking; former if ever smoked and quit. In 2015 use the labelled still/quit/never response, reconciling preload fields only for QC. |
| Alcohol | `da067`, `da069` | `da067`, `da069` | Use `da067` for current frequency: more than monthly, less than monthly, none. Use `da069` only to distinguish former from never among current non-drinkers, following its attached labels. Do not invent drink counts. |
| Physical activity | `da051_1_`-`da051_3_`, `da052_1_`-`da052_3_`, `da053`-`da055` | same stems | Primary ordinal covariate: inactive (no domain on any day), low (some walking or fewer than 3 days/week of moderate/vigorous activity), or moderate/high (moderate or vigorous activity on at least 3 days/week). Treat duration responses as intervals; do not claim exact MET-minutes without a separately validated scoring algorithm. |
| Hypertension diagnosis | `da007_1_` | routed 2015 disease fields for condition 1: `zda007_1_`, `da007_w2_1_1_`, `da007_w2_2_1_`, and current `da007_1_` | Derive current doctor-diagnosed status from the official routing sequence. A preload is prior-wave information, not automatically current status. Preserve each routed component for QC. |
| Diabetes/high blood sugar diagnosis | `da007_3_` | corresponding condition-3 routed fields | Apply the same routed-status rule. Keep diagnosis distinct from glucose- or HbA1c-defined diabetes. |
| Stroke diagnosis | `da007_8_` | corresponding condition-8 routed fields | Apply the same routed-status rule; this remains self-reported doctor diagnosis. |
| Blood pressure (supplementary) | `qa003`, `qa007`, `qa011` (SBP); `qa004`, `qa008`, `qa012` (DBP) | same stems | Average all available valid readings within visit; retain number of readings. Do not replace diagnosis with measured blood pressure in the primary covariate without a named sensitivity definition. |
| Antihypertensive treatment (supplementary) | `da011s1`, `da011s2` | same stems/routed equivalents | Any labelled current treatment = Yes; retain missing/skip separately until routing is resolved. |
| Diabetes treatment (supplementary) | `da014s1`, `da014s2`, `da014s3` | same stems/routed equivalents | Any labelled current Chinese medicine, Western medicine, or insulin treatment = Yes. |

For 2015 chronic disease, the preloaded `zda007_*`, verification `da007_w2_1_*`, newly reported `da007_w2_2_*`, and current `da007_*` layers must be reconciled through the official questionnaire routing. They must not be coalesced by “first nonmissing” or treated as interchangeable fields.

## 7. Missingness, units, and abnormal-value rules

### 7.1 Missing values and provenance

- Convert Stata system and extended missing values (`.`, `.a`-`.z`) to a common analytic missing value while retaining a source-missingness flag when feasible.
- Apply labelled refusal, do-not-know, not-applicable, and not-interviewed codes as missing only after checking the relevant value labels and skip pattern.
- Do not encode a skip as absence of disease, inactivity, nondrinking, or nonsmoking unless the questionnaire routing logically establishes that state.
- Keep a component-level reason code for every unavailable derived exposure: missing source, nonfasting exclusion, nonpositive log input, unverified unit, identifier failure, or top-code sensitivity exclusion.
- Compute a composite only when every required component is valid at that wave. Do not substitute a component from the other wave and do not carry biomarkers or anthropometry forward.

### 7.2 Positivity and measurement validity

- TC, glucose, HDL-C, TG, height, weight, and waist circumference must be finite. TC, glucose, HDL-C, TG, height, and weight must be strictly positive before logarithms or ratios; waist circumference must be positive before the product is formed.
- Apply only impossible or assay/instrument-invalid ranges documented in the official CHARLS codebook, questionnaire, or laboratory release note. Values outside a documented valid range become missing with a reason flag.
- Do not delete a value merely because it is statistically extreme, changes the estimate, or lies beyond an internally chosen “physiologic” threshold.
- Primary analyses use valid released values without distribution-based trimming or winsorization. A robustness analysis may winsorize continuous, non-top-coded inputs within wave at the prespecified 0.5th and 99.5th percentiles; it must be labelled as such and must not replace the primary analysis.
- No outcome-informed cutoff, outlier rule, transformation, or subgroup threshold is permitted.

### 7.3 2015 triglyceride top-coding

The top-code flag affects CVAI and CHG-CVAI because they contain TG; it does not affect CHG or CHG-WC.

1. **Primary CVAI/CHG-CVAI analysis:** retain the released `bl_tg` value, including 500 mg/dL when `bl_top_coding_tg == 1`, and carry the flag into QC summaries.
2. **Top-code sensitivity A:** exclude observations with `bl_top_coding_tg == 1` from analyses requiring 2015 CVAI or CHG-CVAI.
3. **Top-code sensitivity B:** impose the same 500 mg/dL cap on 2011 `newtg` before conversion to mmol/L, while retaining the released 2015 cap. This tests whether asymmetric wave-specific censoring drives longitudinal change.
4. Do not replace a top-coded value with an invented value above 500 mg/dL and do not infer its latent value from the outcome.

## 8. Sampling, biomarker, blood, and attrition weights

Available weights are domain- and wave-specific:

| Scope | Locked weight |
|---|---|
| 2011 blood analysis | `bloodweight` from the 2011 blood file |
| 2011 nonblood biomarker analysis | `bio_weight2` from `weight.dta` |
| 2011 individual questionnaire analysis | `ind_weight_ad2` from `weight.dta` |
| 2015 blood analysis | `Blood_weight` from the 2015 blood file |
| 2015 nonblood biomarker analysis | `Biomarker_weight` from `Weights.dta` |
| 2015 individual questionnaire analysis | `INDV_weight_ad2` from `Weights.dta` |

There is no audited, dedicated longitudinal weight for being observed with usable blood data in both 2011/12 and 2015. Therefore:

- **Primary association analysis:** fit the prespecified covariate-adjusted model without a released cross-sectional sampling weight, with standard errors clustered by `communityID`. Interpret the estimand as conditional on the 2015 landmark cohort with a complete exposure window; do not claim population prevalence or full-cohort representativeness.
- **Primary design/generalizability sensitivity:** for blood-based landmark analyses, use 2015 `Blood_weight`, normalized to mean 1 in the eligible weighted sample, with community-level clustering. `Biomarker_weight` is not a substitute because CHG requires blood analytes.
- **Baseline-only sensitivity:** use 2011 `bloodweight` for analyses whose exposure is the 2011 blood measure. Use `bio_weight2` only for a genuinely nonblood biomarker estimand.
- **Attrition/selection sensitivity:** estimate a stabilized inverse-probability-of-observation/retention weight (IPCW) from variables measured before each selection step. Normalize to mean 1 and truncate at the prespecified 1st and 99th percentiles. Report IPCW-only and combined `2015 Blood_weight * IPCW` analyses separately.
- Never multiply the 2011 and 2015 released weights. Never average them. Never substitute an individual or nonblood biomarker weight for a blood weight merely to increase completeness.
- A missing, zero, or negative released weight excludes that observation only from the corresponding weighted sensitivity analysis, not from an otherwise eligible unweighted primary analysis.
- `communityID` is the available clustering key. The 2011 `psu.dta` fields (`province`, `city`, `urban_nbs`, `areatype`) may be used for descriptive design checks, but no unverified stratum variable is to be invented. If a full variance-design variable is later obtained from official documentation, add it by dated amendment.
- Present unweighted, released-weight, IPCW, and combined-weight estimates side by side. Differences are interpreted as evidence about selection/generalizability, not as a search for the most favorable estimate.

## 9. Mandatory pre-analysis validation

The exposure build is released to modelling only after an automated audit confirms:

- exact source archive/member and variable names;
- string-preserving ID conversion, valid widths, uniqueness, and cross-wave linkage assertions;
- semantic fasting mapping in both waves, with no fasting-hour variable asserted or derived;
- documented mg/dL laboratory units and documented cm/kg anthropometry units;
- explicit conversion of TG and HDL-C to mmol/L only for CVAI;
- use of natural log for CHG and base-10 log for TG within CVAI;
- separate raw visit-age and age-fixed CVAI fields;
- no premature rounding and no truncation of negative CVAI;
- complete component provenance and reason-coded missingness;
- retained `bl_top_coding_tg` flag and completion of both top-code sensitivities;
- actual elapsed time used for cumulative burden and annual rate of change;
- two-point longitudinal patterns labelled as patterns, not trajectories;
- correct weight for the data domain, no cross-wave multiplication of released weights, and community-clustered variance estimation; and
- a frozen checksum or version record for the source archives and the analytic derivation code.

## 10. Source notes

- The baseline-ID conversion follows the official [CHARLS Wave 2 Release Note](https://charls.pku.edu.cn/sj/fabushuoming2013.pdf). The Wave 3 documentation instructs users to apply that baseline adjustment before cross-wave matching.
- The fasting design is also consistent with the official 2011 blood guide, which states that participants were asked to fast overnight but that blood was still collected and fasting status recorded when they had not fasted. The released audited fields do not provide fasting duration, so an `>=8 h` definition is not supportable.
- Official anthropometry source documents: [2011 Physical Examination Questionnaire](https://charls.pku.edu.cn/en/data/Physical2011.doc) and [2015 Biomarker Questionnaire](https://charls.pku.edu.cn/en/data/Biomarker2015.pdf).
