# Final Eligibility, Risk-Set, and Time-Zero Rules

**Status:** Frozen for implementation (version 1.0)  
**Decision date:** 2026-08-17  
**Primary continuous cohort:** Cohort B-continuous  
**Secondary continuous cohort:** Cohort A  
**Incident-event population:** Cohort B-event risk set  
**Evidence boundary:** This specification was prepared from the English protocol manuscript, the locked exposure and cognition dictionaries, the exposure and cognition audits, aggregate-only cohort outputs, Stata metadata and attached value labels, and the current R builders/helpers. No participant record was printed or written, and no exposure-outcome model was fitted.

This document supersedes ambiguous cohort language in the current protocol manuscript and the availability-only labels in `analysis/01_build_cohorts.R`. Any departure requires a dated amendment made before an exposure-outcome result is inspected.

## Material Passport

- **Origin workflow:** experiment-agent, plan mode
- **Artifact:** final eligibility and time-origin decision lock
- **Verification status:** ANALYZED; rules reviewed against metadata, aggregate audits, and executable helper behavior
- **Version label:** `final_eligibility_rules_v1.0`
- **Raw-data boundary:** no raw participant data or identifiers are included in this artifact

## 1. Core decisions

The term **Cohort B** must no longer denote one population for both continuous cognitive decline and incident research-defined cognitive impairment. It is split as follows:

| Population | Exposure | Time zero | Required cognitive observations | 2015 research-defined impairment | Primary use |
|---|---|---|---|---|---|
| Cohort A | Valid 2011/12 CHG-WC or CHG-CVAI | Participant-specific 2011/12 cognition interview month | Valid direct protocol-harmonized cognition at time zero and at least one valid direct score in 2013, 2015, 2018, or 2020 | Not applicable as an exclusion | Association of a single baseline exposure with cognitive decline from 2011/12 to 2020 |
| Cohort B-continuous | Valid two-wave marker and positive 2011/12-2015 exposure window; TWA is primary | Participant-specific 2015 cognition interview month | Valid direct 2015 score and at least one valid direct 2018 or 2020 score | **Retained, not excluded** | Association of TWA, cumulative burden, annual rate of change, and two-point longitudinal patterns with cognitive decline from 2015 to 2020 |
| Cohort B-event risk set | Same two-wave exposure and 2015 landmark spine as Cohort B-continuous | Participant-specific 2015 cognition interview month | Valid direct 2015 score, age, and education to assign the 2015 cutoff; **no future cognition requirement at entry** | **Excluded from this incident risk set only** | Incident research-defined cognitive impairment, with death as a competing event |

The B-event risk set is a subset of the **B landmark base**, not a subset formed after the B-continuous follow-up-score requirement. A participant who is eligible and nonimpaired in 2015 but dies before a later cognitive assessment remains in the B-event risk set as a competing death.

### 1.1 Resolution of the manuscript ambiguity

The manuscript's statement that all Cohort B participants must remain free of research-defined cognitive impairment in 2015 is rejected for the continuous analysis. Applying that rule to the linear mixed-effects analysis would:

- truncate the 2015 cognitive-score distribution;
- condition on a noisy baseline outcome that may share causes with the exposure;
- create selection/collider bias;
- make low selected scores prone to regression toward the mean; and
- change the estimand from cognitive decline across the landmark cohort to change among an artificially high-functioning subset.

Absence of 2015 research-defined cognitive impairment is therefore restricted to the incident-event risk set. The primary research question, Section 2.2, the timeline figure, and the participant-flow Results template in the current manuscript must be amended accordingly before analysis results are inserted.

## 2. Shared operational definitions

### 2.1 Marker-specific eligibility

CHG-WC and CHG-CVAI cohorts are constructed separately.

- Primary CHG-WC eligibility never requires CVAI components.
- Key-secondary CHG-CVAI eligibility requires its additional valid age, sex, height, weight, triglyceride, and HDL-C inputs under the locked dictionary.
- Missingness in the secondary marker must not remove an otherwise eligible primary-marker participant.
- The primary CHG-based cohorts require reported fasting at the required blood draw(s). The all-sample glucose-based CHG sensitivity forms a separate population and does not redefine primary eligibility.
- Exposure components, marker values, TWA, cumulative burden, and annual rate of change are not imputed in the primary analyses.

### 2.2 Age threshold

Both Cohort A and Cohort B require completed age **at least 45 years at the 2011/12 baseline interview**. This follows the study population at the start of the exposure window and excludes younger spouses who turn 45 only later.

The age rule uses the locked 2011 age derivation: a valid reported `ba004`, otherwise completed age from `ba002_1`, `ba002_2`, `iyear`, and `imonth`. A missing or invalid baseline age is an eligibility failure; it is not imputed to cross the threshold. Cohort B does not apply a second age threshold at the 2015 landmark. A landmark-only age threshold would define a different population and requires an amendment.

### 2.3 Valid direct cognition

A valid cognitive observation is a finite protocol-harmonized cognition score in 0-21, constructed from first-trial immediate recall plus mental intactness under `cognition_outcome_dictionary.md`, with a valid interview month and direct-test evidence.

- Verified proxy interviews do not contribute cognitive scores.
- Refusal, inability, don't-know, deaf/no-aid reason, not-assessed, and structurally absent cognitive blocks are missing, not zero.
- Lack of a valid score operationalizes the manuscript phrase "unable to complete the cognitive tests"; no second exclusion based on an unverified inability flag is added.
- A proxy or invalid score at one follow-up wave does not permanently exclude a participant from a continuous cohort if another required direct follow-up score is valid.
- In 2013 and 2018, no unrelated module is used to manufacture a cognition-level proxy flag. Valid direct administration evidence is required.

### 2.4 Proxy rules by wave

| Wave | Locked direct-interview rule |
|---|---|
| 2011/12 | `proxy=1` is proxy and excluded; `proxy=0` is direct. Unknown proxy status cannot yield a valid score. |
| 2013 | No verified cognition-level proxy field; use direct cognitive-item administration and a valid protocol score. |
| 2015 | Observed release coding is `proxy=1` for Yes and `proxy=0` for No; proxy records are excluded from scoring. |
| 2018 | No verified cognition-level proxy field; use item/status administration evidence and a valid protocol score. |
| 2020 | `proxy_5=1` is proxy and excluded. `proxy_5=2`, or a structural blank accompanied by direct cognitive-item evidence, is nonproxy. A blank alone cannot create a score. |

### 2.5 Baseline memory-related disease

The primary cohorts exclude an **explicitly reported 2011 doctor-diagnosed memory-related disease**, operationalized from the released 2011 health field `da007_12_`, whose variable label is `Memory-Related Disease` and whose attached values are `1=Yes`, `2=No`.

- Explicit Yes is excluded.
- Explicit or questionnaire-routed No is retained.
- Indeterminate/missing status is not silently recoded as No. For the continuous cohorts it remains eligible with an indeterminate-history flag and is excluded in a named sensitivity analysis; for a strictly diagnosis-free event sensitivity it must be excluded.
- The primary B-continuous cohort does not exclude a new memory-related diagnosis during 2011-2015. Such a diagnosis can be downstream of earlier metabolic status, so conditioning on it would change the estimand and may induce selection.
- The primary B-event risk set is defined by the research score in 2015, not by an unverified 2015 disease-routing shortcut. The 2015 condition-12 fields may be used only after their condition identity and routing are verified from the official questionnaire, and only in a separately named diagnosis-free sensitivity analysis.

### 2.6 Ruling on "severe brain injury"

No verified field matching **severe brain injury** was found in the audited 2011 or 2015 health modules. The available candidates are not equivalent:

- `da005_2_` is labelled `Brain Damage/Mental Retardation` and combines distinct conditions; it does not establish traumatic etiology or severity.
- `da021` is labelled `Traffic Accident or Major Accidental Injury` and does not identify a brain injury.
- `da022` indicates whether an injury limits daily activities and still does not identify the injured organ or traumatic brain injury severity.

Therefore, **no severe-brain-injury exclusion is applied in the primary cohorts**. These fields must not be combined or relabelled as severe traumatic brain injury. A sensitivity analysis may exclude `da005_2_=1`, but it must be named exactly as a restriction for reported `Brain Damage/Mental Retardation` disability and must acknowledge the conflation. The current manuscript phrase "severe brain injury" must be removed unless a directly verified source field is added by amendment.

### 2.7 Research-defined cognitive impairment

The impairment definition is used only for the B-event risk set and event outcome.

1. Build the 2015 reference sample independently of exposure eligibility: directly assessed 2015 participants linked to the 2011 baseline demographic roster, aged at least 45 years at the 2015 assessment, with valid protocol-harmonized cognition, routed survey-year age, and valid 2011 education. This restriction is based on auditable education provenance, not blood collection or marker availability.
2. Use age groups 45-59, 60-69, and 70+ and education groups no formal education, primary school, and middle school or above.
3. The cutoff is `mean - 1 SD` within the applicable 2015 reference stratum. Define impairment as `score <= cutoff` and freeze the cutoff table before exposure-outcome modelling.
4. At the 2018 and 2020 assessments, select the applicable frozen 2015 norm using age at that assessment and the participant's fixed harmonized 2011 education group. Reusing the participant's 2015 age stratum at later waves is a named sensitivity only.
5. If an initial cell has fewer than 100 reference participants, pool the full age-specific reference population into no formal education versus any schooling; if a resulting group remains below 100, pool the full age-specific reference population to an age-only cutoff. Log every fallback.
6. Do not derive a cutoff within an exposure group, marker-specific eligible cohort, bootstrap test fold used for association estimation, or outcome wave.

**Locked implementation:** derive and apply the cutoffs only through `analysis/R/cognitive_outcomes.R::derive_2015_cognitive_cutoffs()` and its paired application function. The current implementation recomputes each fallback from the complete intended binary-education or age-only reference population, and its formal self-tests include sparse-cell pooling. Those tests are wired into `analysis/01_build_cohorts.R` and pass. The retired `analysis/R/cohort_helpers.R::derive_impairment_cutoffs()` now stops with an error and must not be restored or used as an alternative entry point.

The cognition-only `define_landmark_incident_impairment()` helper is not the
primary event builder because it has no death or tracking input. Primary
B-event state construction must use
`analysis/R/followup_states.R::construct_landmark_competing_followup()`. The
continuous/event membership fork must use `fork_b_landmark_populations()`,
whose synthetic test retains an impaired participant in B-continuous and a
nonimpaired participant without future cognition in B-event.

## 3. Cohort A: baseline exposure and long-term continuous cognition

### 3.1 Baseline and time zero

- Exposure: marker measured at the 2011/12 blood/anthropometric visit.
- Time zero: the participant-specific 2011/12 cognition interview month from `weight.dta::iyear/imonth`.
- Cognitive time: `(interview_month_index - baseline_month_index) / 12`.
- Outcome observations: valid direct protocol-harmonized cognition at 2011/12, 2013, 2015, 2018, and 2020 as available.

The 2011/12 exposure and baseline cognition are treated as same-wave baseline information; no claim is made that the blood measurement strictly preceded the baseline cognitive test within that wave.

### 3.2 Locked eligibility

A participant enters a marker-specific Cohort A continuous analysis only if all of the following hold:

1. valid harmonized person linkage and a 2011 blood-anchor record;
2. completed 2011/12 age at least 45 years;
3. no explicit 2011 report of doctor-diagnosed memory-related disease;
4. valid 2011/12 CHG-WC or CHG-CVAI under the marker-specific primary fasting/component rules;
5. valid direct 2011/12 protocol-harmonized cognition and interview month; and
6. at least one valid direct protocol-harmonized score with a valid interview month in 2013, 2015, 2018, or 2020.

No exclusion is applied for a research-defined impairment classification at baseline. Stroke, malignant neoplasm, BMI below 18.5 kg/m2, and subsequent weight loss are sensitivity restrictions, not primary eligibility rules.

### 3.3 Death and attrition

At least one postbaseline score is required because the target is an individual cognitive slope. Participants who die or are lost before any repeat score remain in the source/selection denominator but cannot enter the two-observation slope cohort. Participants who contribute one or more repeat scores and later die retain all pre-death observations. Cognition after death is never imputed.

Death, alive nonresponse, proxy assessment, and unknown/lost status are reported separately. Cohort A attrition may use 2013 `Exit_Interview.dta::exb001_1/exb001_2` and later `Sample_Infor.dta::died` fields for classification, but precise day-level survival is not an outcome in the Cohort A continuous analysis.

## 4. Cohort B: cumulative/change exposure landmark analyses

### 4.1 Common B landmark spine

The common B landmark base requires:

1. the 2011 baseline linkage, age, and baseline memory-disease rules in Sections 2.2 and 2.5;
2. linked 2011/12 and 2015 blood-anchor records;
3. a finite positive exposure-window duration based on the two interview year/month fields;
4. valid marker-specific exposure at both visits, yielding valid TWA, cumulative burden, and annual rate of change;
5. a valid direct 2015 protocol-harmonized cognition score and 2015 interview month; and
6. alive status at the 2015 landmark (`Sample_Infor.dta::died=0`), with any score/death inconsistency treated as a data-integrity failure.

The landmark is the participant-specific 2015 cognition interview month. No person-time from 2011/12 through the landmark contributes to a postlandmark outcome model. Survival and repeat blood participation through 2015 define a selected-survivor estimand; they are not immortal person-time when follow-up begins at the landmark.

### 4.2 Cohort B-continuous

B-continuous adds only one follow-up requirement to the common landmark spine: at least one valid direct protocol-harmonized cognition score with a valid interview month in 2018 or 2020.

- The 2015 score is the time-zero outcome and remains in the mixed model.
- A 2015 research-defined impairment classification is retained and reported, not excluded.
- Both 2018 and 2020 are not required.
- A participant with valid 2015 and 2018 scores who subsequently dies remains eligible and contributes those observed scores.
- A participant who dies before any postlandmark cognitive score has no postlandmark slope information and is not in the final B-continuous slope set, but remains in the landmark selection denominator and IPCW model.

### 4.3 Cohort B-event risk set

The B-event risk set is formed at the 2015 landmark from the common B spine and additionally requires:

1. valid 2015 age and harmonized education sufficient to assign the frozen cutoff; and
2. protocol-harmonized cognition above the applicable impairment cutoff in 2015.

There is **no requirement for a 2018 or 2020 cognitive score at entry**. Requiring a future score first would preferentially remove deaths and other nonresponders, destroy the competing-risk structure, and select on future observation.

### 4.4 Postlandmark event-state algorithm

At each 2018 and 2020 wave, classify status in the following priority order:

1. **Incident research-defined cognitive impairment:** a valid direct score at or below the frozen cutoff selected using age at that assessment and fixed 2011 education, with no earlier event.
2. **Observed nonimpaired:** a valid direct score above the cutoff.
3. **Observed direct score but outcome unclassifiable:** a valid direct score exists, but assessment age or another locked cutoff input is unavailable; keep this distinct from cognitive nonresponse.
4. **Competing death:** `Sample_Infor.dta::died=1` with no valid score at that wave.
5. **Alive but cognitively unobserved:** `died=0` and no valid direct score, including proxy, refusal, inability, and not-assessed states.
6. **Unknown/lost:** no valid cognition and no resolved alive/death status.

The audited 2018 and 2020 data support this separation: `died=1` and a valid protocol score were mutually exclusive in both waves, while many `died=0` records lacked a valid score. Consequently, all missing cognition must not be collapsed into a single censoring reason.

### 4.5 First-observed event interval rule

Event occurrence is interval ascertained; it is not assigned an invented exact date.

- Valid nonimpaired 2015 followed by impaired 2018: event interval is `(2015 interview, 2018 interview]`.
- Valid nonimpaired 2018 followed by impaired 2020: event interval is `(2018 interview, 2020 interview]`.
- Missing 2018 cognition while alive, followed by impaired 2020: the first-observed event interval is **`(2015 interview, 2020 interview]`**, not `(2018, 2020]`.
- Missing 2018 cognition while alive, followed by nonimpaired 2020: retain a non-event observation across the wider 2015-2020 observed interval; do not impute the unobserved 2018 state.
- Death in a later wave is placed in the interval from the last confirmed alive/contact time to the death wave. A prior observed cognitive event takes precedence over a later death.

The primary event implementation must support variable-width/interval-censored visit intervals or an equivalent prespecified likelihood. It must not force an intermittently observed 2020 event into the 2018-2020 interval. Visit-midpoint Cox or Fine-Gray times are sensitivities only.

### 4.6 Death and censoring time

- Use `Sample_Infor.dta::died`, with attached labels `0=Alive`, `1=Died`, for the 2015, 2018, and 2020 wave-state classification.
- The 2013 exit module supplies death year/month (`exb001_1`, `exb001_2`); the 2020 exit module additionally supplies day (`exb001_3`). No separate 2018 exit file is available.
- Because death-date precision is inconsistent across waves, the primary event analysis uses visit intervals. It does not claim exact day-level survival times.
- A participant alive but without a valid score is censored/observation-weighted according to the last known alive/contact month unless a later observed state creates a valid wider interval under Section 4.5.
- Death is a competing event for absolute risk. Treating death as ordinary nondifferential dropout is not permitted.

## 5. Locked exclusion order for the cohort flow

Exclusions must be applied in the order below so that stage-specific counts are mutually exclusive and reproducible. Counts are reported separately for CHG-WC and CHG-CVAI.

### 5.1 Cohort A

| Order | Stage | Disposition |
|---:|---|---|
| A0 | Source archive, ID conversion, one-to-one linkage, and required-module integrity | Any structural failure is a build stop, not an analytic missing value. |
| A1 | 2011 blood-anchor population | Flow denominator. |
| A2 | Valid completed baseline age and age >=45 | Exclude missing/invalid age and age <45 separately. |
| A3 | Explicit 2011 memory-related disease | Exclude `da007_12_=1`; retain and flag indeterminate status in primary continuous analysis. |
| A4 | Valid marker-specific 2011 exposure | Apply CHG-WC and CHG-CVAI rules separately. |
| A5 | Valid direct 2011 protocol score and interview month | Exclude invalid/proxy/unavailable baseline cognition. |
| A6 | At least one valid direct later score and date | This is the final Cohort A slope-availability step. |

### 5.2 Common B spine and fork

| Order | Stage | Disposition |
|---:|---|---|
| B0 | Source archive, ID conversion, one-to-one linkage, and required-module integrity | Build stop on failure. |
| B1 | 2011 blood-anchor population, baseline age >=45, and baseline memory-disease rule | Preserve separate exclusion counts. |
| B2 | Linked 2015 blood anchor, alive at landmark, and positive exposure interval | Makes landmark survivor/returnee selection explicit. |
| B3 | Valid marker at both exposure visits | Marker-specific branch; no cross-marker completeness requirement. |
| B4 | Valid direct 2015 protocol score and interview month | Defines the common B landmark base. |
| B-C1 | **Continuous fork:** at least one valid 2018/2020 direct score and date | Do not exclude 2015 research-defined impairment. |
| B-E1 | **Event fork:** valid 2015 age/education and nonimpairment by frozen cutoff | Do not require future cognition. |
| B-E2 | Event follow-up classification | Retain incident events, competing deaths, alive nonresponse, and unknown loss as distinct states. |

The current `analysis/01_build_cohorts.R` stops at availability. Its Cohort B counts requiring a later score are an upper bound for **B-continuous only** and must not be reused as the B-event risk-set denominator.

## 6. Complete-case, multiple imputation, and IPCW populations

Eligibility, covariate missingness, and observation weighting are distinct layers.

| Population | Membership | Variables that may be imputed | Variables never imputed for primary membership | Purpose |
|---|---|---|---|---|
| Structural/eligibility population | Meets the applicable rules above before optional covariate completeness | None | ID/linkage, age threshold, marker components, exposure window, proxy/direct status, required cognition scores, death state, 2015 impairment status for B-event | Defines the estimand and cohort flow |
| MI association population | Eligible participants retained despite missing adjustment covariates | Prespecified baseline covariates and auxiliary predictors; 30 datasets | Eligibility variables, primary exposures, observed cognition outcomes, death/competing-event state | Primary missing-covariate analysis if diagnostics are acceptable |
| Complete-case population | Eligible participants with every covariate in the specific fitted adjustment set observed | None | All | Named sensitivity; not the default population merely because it is easier |
| IPCW source population for A | Meets A0-A5 before the future-score requirement | Covariates in the MI layer as prespecified | Exposure, baseline score, direct/proxy state, death | Models observation of at least one later score and wave-specific retention |
| IPCW source population for B-continuous | Meets B0-B4 before B-C1 | Covariates in the MI layer as prespecified | Exposure window, 2015 score, direct/proxy state, death | Addresses selection into observed postlandmark cognition |
| IPCW population for B-event | Full B-event risk set at 2015; no future-score entry restriction | Covariates in the MI layer as prespecified | Baseline risk-set status, observed event, death | Weights alive cognitive observation/censoring; death remains competing |
| Released-weight sensitivity | Corresponding eligible unweighted cohort with a valid domain-specific released weight | As in the named MI analysis | Released weights are not imputed | Generalizability sensitivity, not eligibility |

IPCW models use predictors measured before each observation/selection step. Stabilized weights are normalized to mean 1 and truncated at the prespecified 1st and 99th percentiles; numerator/denominator models, effective sample size, and extreme weights are reported. A person who dies is not assigned the same censoring mechanism as an alive nonrespondent.

For blood-based B analyses, report unweighted, 2015 `Blood_weight`, IPCW, and `2015 Blood_weight x IPCW` estimates separately. For baseline-only Cohort A sensitivity, use 2011 `bloodweight`. Never multiply or average the 2011 and 2015 released weights. Missing/nonpositive released weight affects only that weighted sensitivity.

## 7. Required variables by eligibility rule

| Rule/domain | Required source variables or derived fields | Verification status |
|---|---|---|
| Harmonized person key | 2011 `ID` converted by the official rule; released 12-character `ID` in later waves | Locked and tested |
| 2011 age >=45 | `ba004`; `ba002_1`, `ba002_2`; `weight.dta::iyear`, `imonth` | Locked; no age imputation for eligibility |
| 2011 memory-related disease | `Health_Status_and_Functioning.dta::da007_12_` | Label and attached `1=Yes, 2=No` verified |
| Candidate brain/injury fields | `da005_2_`, `da021`, `da022` | Verified labels; explicitly **not** a severe-brain-injury construct |
| 2011 CHG-WC | `newcho`, `newglu`, `newhdl`, `qc1_va003`, `qm002` plus validity flags | Locked in exposure dictionary/builder |
| 2011 CHG-CVAI | CHG fields plus `newtg`, `qi002`, `ql002`, `rgender`, baseline age | Locked in exposure dictionary/builder |
| 2015 CHG-WC | `bl_cho`, `bl_glu`, `bl_hdl`, `bl_fasting`, `qm002` plus validity flags | Locked in exposure dictionary/builder |
| 2015 CHG-CVAI | CHG fields plus `bl_tg`, `bl_top_coding_tg`, `qi002`, `ql002`, sex and age-fixed inputs | Locked; top-code sensitivities remain separate |
| Exposure interval | 2011 `weight.dta::iyear/imonth`; 2015 `Sample_Infor.dta::iyear/imonth` | Locked; interval must be finite and positive |
| 2011 cognition/direct status | Locked 2011 cognition items, `proxy`, and `weight.dta::iyear/imonth` | Locked and aggregate-audited |
| 2013 cognition/direct status | Locked 2013 cognition items and `Weights.dta::iyear/imonth`; no cognition-level proxy field | Locked and aggregate-audited |
| 2015 cognition/direct status | Locked 2015 cognition items, `proxy`, and `Sample_Infor.dta::iyear/imonth` | Locked and aggregate-audited |
| 2018 cognition/direct status | Locked 2018 cognition items/status fields and `Sample_Infor.dta::iyear/imonth`; no cognition-level proxy field | Locked and aggregate-audited |
| 2020 cognition/direct status | Locked 2020 cognition items/status fields, `proxy_5`, and `Sample_Infor.dta::iyear/imonth` | Locked and aggregate-audited |
| Impairment cutoff reference age/education | 2015 survey-year age from `iyear` minus the routed birth year: `ba002=1` uses recorded `ba004_w3_1`, `ba002=2` uses actual `ba002_1`, with the other valid year as fallback; reference restricted to 2011 baseline demographic members with valid 2011 `bd001` | Route/calendar amendment locked before modeling; reference is independent of blood/exposure eligibility |
| Follow-up cutoff assignment | 2018 uses the analogous `ba005_w4` route and survey-year age; 2020 uses valid `xrage` first; fixed 2011 education is carried across follow-up | Month subtraction is prohibited without lunar-calendar conversion; route/source/QC flags retained in aggregate audit |
| Wave death state | 2015/2018/2020 `Sample_Infor.dta::died` (`0=Alive`, `1=Died`) | Labels verified; score/death mutual exclusivity aggregate-verified for 2018/2020 |
| Supplemental death timing | 2013 `Exit_Interview.dta::exb001_1/exb001_2`; 2020 `Exit_Module.dta::exb001_1/exb001_2/exb001_3` | Metadata verified; heterogeneous precision precludes day-level primary analysis |
| Released blood weights | 2011 `bloodweight`; 2015 `Blood_weight` | Sensitivity only |

The 2015 condition-12 routing fields (`zda007_12_`, `da007_w2_1_12_`, `da007_w2_2_12_`, `da007_12_`) have generic release labels in the audited DTA. They are not used to create a primary landmark memory-disease exclusion until condition identity and routing are verified against the official 2015 questionnaire.

## 8. Covariate availability does not define primary eligibility

The following variables belong to model adjustment or prediction, not to the structural cohort definition: sex, education, residence, marital status, household economic status, smoking, alcohol, physical activity, social participation, sleep, CESD-10 depressive symptoms, hearing, vision, activities of daily living, blood pressure, diabetes, hypertension, heart disease, stroke, and medications.

- Missing adjustment covariates do not remove an otherwise eligible participant from the MI population.
- Covariates must use the time specified in the analysis plan, generally the 2011/12 start of the exposure window for the total-association model.
- Postbaseline 2015 diabetes, hypertension, or medication values are not primary confounders for the total association. They may be used in prediction or an explicitly labelled overadjustment sensitivity.
- In the continuous mixed model, the 2015 score is already the time-zero response. It must not also be inserted mechanically as a duplicate fixed baseline-cognition covariate without an explicit change-score estimand. Baseline cognition is appropriate as a predictor in the B-event and prediction models.
- Exposure constituents are not placed simultaneously in the primary composite-index association model; they belong to construct-validity component models.

Several manuscript covariates remain unmapped in the locked dictionary, including residence, marital/economic status, social participation, sleep, CESD-10, hearing/vision, ADL, heart disease, and parts of the medication set. Their source variables and routing must be frozen before a complete-case table or MI model is generated, but they do not delay structural cohort construction.

## 9. Bias and estimand safeguards

| Decision/rule | Main risk | Locked safeguard |
|---|---|---|
| Survive and return for the 2015 blood draw | Survivor/selection collider | Interpret B conditionally on the landmark cohort; show every pre-landmark loss and use selection-weight sensitivities. |
| Use 2011 as time zero for the B outcome | Immortal-time bias | Prohibited. B follow-up begins only at the 2015 landmark. |
| Require future cognition before forming B-event | Removes deaths and conditions on future response | Prohibited. Form the risk set at the landmark, then classify cognition, death, and censoring. |
| Exclude 2015 research-defined impairment from B-continuous | Outcome-dependent selection and regression to the mean | Prohibited. Restrict this exclusion to B-event. |
| Require at least one later score for continuous slopes | Selection on survival/response | Keep as the estimand-defining minimum, preserve the pre-follow-up denominator, compare included/excluded participants, and apply IPCW. |
| Strict direct cognitive score | Selection related to health, hearing, education, or cognition | Report component/process missingness; do not score nonassessment as zero; use MI/IPCW sensitivity where supportable. |
| Exclude a 2011 memory-related diagnosis | Restricts target population and may select on prior disease causes | State the conditional target explicitly and report an inclusive sensitivity if feasible. Do not extend the exclusion through 2015 in the total-association continuous analysis. |
| Use `Brain Damage/Mental Retardation` as severe brain injury | Construct misclassification and unjustified exclusion | Prohibited; no primary severe-brain-injury exclusion. |
| Exclude stroke, cancer, low BMI, weight loss, or early impairment in the primary flow | Conditioning on health/prodromal variables; survivor selection | Keep these as named sensitivities only. Lagged analyses change the estimand and must not replace the primary cohort. |
| Adjust for 2015 diabetes, hypertension, or treatment | Potential mediator/overadjustment | Prediction or labelled overadjustment sensitivity only. |
| Adjust twice for the same baseline cognition in the LMM | Baseline-outcome conditioning and regression-to-mean distortion | Treat the 2015 score as the time-zero response; do not duplicate it without an amended estimand. |
| Treat death as ordinary dropout | Informative truncation and biased absolute risk | Preserve death as a competing event; use cause-specific association and competing-risk absolute-risk summaries. |
| Force a 2020 first-observed event after missing 2018 into `(2018,2020]` | Event-interval misclassification | Use the interval since the last observed nonimpaired score, usually `(2015,2020]`. |
| Derive impairment cutoffs after exposure restriction | Exposure-dependent outcome definition | Freeze cutoffs in the independent 2015 reference sample. |
| Bypass `derive_2015_cognitive_cutoffs()` or revive the retired sparse-cell helper | Incorrect reference mean/SD and risk-set classification | Prohibited. Use the tested full-population fallback implementation; keep the retired helper's hard stop. |
| Categorize two noisy exposure measurements | Regression to the mean and threshold misclassification | Continuous TWA/change remain inferential defaults; call categories two-point longitudinal patterns and perform continuous sensitivity analyses. |
| Require both CHG-WC and CHG-CVAI | Unnecessary secondary-marker selection | Construct marker-specific cohorts; primary marker does not require the secondary marker. |

## 10. Required amendments and remaining verification items

The eligibility decisions above are frozen. The following implementation/documentation gates remain:

The former sparse-cutoff implementation gate is **resolved**: `derive_2015_cognitive_cutoffs()` implements complete hierarchical regrouping, the old helper hard-stops, and the formal tests pass. It remains an acceptance check, not an unresolved blocker.

1. **Manuscript cohort split:** revise the primary research question, Section 2.2, the timeline annotation, and Section 3.1 so that B-continuous retains all valid 2015 scores and only B-event excludes 2015 impairment.
2. **Event entry denominator:** remove the future-cognition requirement from the B-event risk set and add competing deaths, alive cognitive nonresponse, and unknown loss to the flow.
3. **Intermittent observation:** amend the fixed two-interval event-model text to support a first-observed `(2015,2020]` interval when 2018 cognition is missing. Freeze the exact likelihood/offset implementation before model fitting.
4. **2015 condition 12:** verify from the official questionnaire that the condition is memory-related disease and implement the routed history only if a diagnosis-free landmark sensitivity is retained.
5. **Severe brain injury:** remove the unsupported phrase from the manuscript. If a new directly labelled traumatic brain injury field is found, add it only through a dated amendment.
6. **Covariate mapping:** complete the source/routing dictionary for every primary adjustment and IPCW predictor before generating complete-case or imputed datasets.
7. **Death-state audit:** retain the verified `died` value labels and rerun aggregate checks that score and death are mutually exclusive; reconcile unknown/lost states without treating all absent cognition as alive censoring.
8. **Timing audit:** require valid month-level time zero and positive exposure/follow-up intervals; report any same-month or chronologically inconsistent records as hard failures.
9. **Flow reconciliation:** regenerate sequential, marker-specific flows for A, B-continuous, and B-event. The pre-exclusion availability counts in `01_build_cohorts.R` are not final sample sizes.

## 11. Acceptance checks before outcome modelling

No exposure-outcome model is released until aggregate tests verify all of the following:

- Cohort A and B use baseline age >=45 from 2011/12, with no younger-spouse rescue at the landmark.
- CHG-WC and CHG-CVAI flow counts are marker specific.
- Every numeric cognitive score has direct administration evidence, a valid date, and the locked 0-21 range.
- B-continuous contains both impaired and nonimpaired 2015 score distributions, with their counts reported.
- B-event is formed before looking for a future score and retains `died=1` participants as competing events.
- A synthetic death-before-cognition case remains in B-event but not in a two-observation continuous slope set.
- A synthetic missing-2018/impaired-2020 case receives the `(2015,2020]` first-observed event interval.
- A synthetic sparse cutoff cell uses all members of its intended pooled reference group.
- No unsupported severe-brain-injury variable is used.
- Exposure components, primary scores, death states, proxy states, and structural eligibility variables are not imputed.
- MI, complete-case, IPCW, released-weight, and combined-weight populations are labelled separately and reconcile to the structural eligibility denominator.
- All exclusion counts are mutually exclusive within the locked order and sum back to the source denominator.
- Only aggregate QC and cohort counts are written; no identifier or participant record is persisted.

## 12. Frozen interpretation boundary

Cohort A estimates associations among baseline blood participants aged at least 45 years with a valid baseline marker, direct baseline cognition, and at least one repeat score. Cohort B-continuous estimates associations among selected survivors/returnees with a complete two-wave exposure window, direct 2015 cognition, and at least one later direct score. Cohort B-event estimates incident research-defined cognitive impairment among nonimpaired 2015 landmark participants while preserving death as a competing event.

These are association estimands conditional on the observed CHARLS data structure. The rules do not eliminate survivor selection, nonrandom repeat blood collection, direct-test missingness, or residual confounding, and they do not authorize causal language.
