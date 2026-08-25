# Locked Statistical Analysis Plan

**Decision date:** 2026-08-17  
**Status:** Locked before exposure-outcome modelling; B-event PSU correction
dated 2026-08-18  
**Scope:** CHARLS CHG-WC/CHG-CVAI and protocol-harmonized cognition analyses

**Active scope amendment:** `2026-08-18_focused_b_landmark_scope_amendment.md`.
That dated amendment was finalized after the formal continuous results were
available but before any formal event result. It restricts the current
manuscript to Cohort B TWA analyses and retains B-event retention-IPOW as a
sensitivity. The broader Cohort A, alternative-exposure, spline, domain,
subgroup, and prediction text below is preserved as the original planning
record but is not active for the current manuscript. The sole confirmatory test
and fixed three-member Holm family are unchanged.

This study estimates **associations, not causal effects**. All estimands are
conditional on the applicable marker-specific eligible cohort, its exposure
window, survival/participation requirements, and the stated missing-data
assumptions. Any change after this date requires a dated amendment made before
the affected result is inspected.

### Dated correction: 2026-08-18 B-event community PSU

This correction was made before the formal B-event analysis and without
inspecting formal B-event coefficients, standard errors, p-values, or bootstrap
intervals. CHARLS village/community is the sampling primary sampling unit (PSU),
and multiple study participants can belong to the same PSU. To align event-model
inference and resampling with that design, the following replaces only the
participant-primary variance and bootstrap-unit wording in Section 4.2:

- The primary within-imputation variance for `beta_I` is a one-way
  `communityID`-cluster sandwich HC1 covariance with the finite-cluster
  adjustment enabled. One community cluster permits arbitrary dependence among
  all participants and repeated visit rows within that community. Complete-data
  inference uses a Student t reference with `G_community - 1` degrees of
  freedom; across multiple imputations, the conservative complete-data df is
  the minimum `G_community - 1` before Barnard-Rubin pooling.
- Participant-cluster HC1 inference may be retained only as an explicitly
  labelled sensitivity. It is not the primary `beta_I` p-value and does not
  enter the locked Holm family.
- Standardized-risk uncertainty uses 500 whole-community pairs-bootstrap
  replicates. Each draw samples community positions with replacement, retains
  every participant and every available period row from each selected
  community, and is reused across all supplied imputations. Repeated copies of
  a sampled community receive distinct internal community and participant keys.
- `communityID` must be nonmissing and nonblank; each participant must map to
  exactly one community; at least two fitted communities are required; and the
  participant-to-community mapping and community spine must be identical across
  imputations. Persistent output is limited to aggregate community counts and
  cluster-size ranges, never community labels, participant keys, draws, or
  replicate estimates.

The likelihood, estimands, covariate-only MI, exposure scaling, state/history
definitions, and Section 6 multiplicity family are unchanged. The planned
retention-IPOW sensitivity is not part of this correction.

## 1. Populations, outcomes, exposures, and covariates

- **Cohort B-continuous (confirmatory population):** the marker-specific 2015
  landmark cohort with a valid two-wave exposure window, a valid direct 2015
  cognition score, and at least one valid direct score in 2018 or 2020.
  Participants classified as impaired in 2015 remain eligible.
- **Cohort B-event:** the marker-specific risk set formed at the 2015 landmark,
  with valid cutoff inputs and cognition above the frozen 2015 impairment
  cutoff. No future cognition score is required at entry; deaths remain in the
  risk set.
- **Cohort A:** the marker-specific baseline-exposure cohort with valid direct
  cognition in 2011/12 and at least one later valid direct score. It is
  supportive, not confirmatory.
- **Continuous outcome:** the repeated protocol-harmonized global cognition
  score (0-21). A valid score is not manufactured for proxy, refusal,
  inability, or nonassessment records.
- **Primary exposure:** CHG-WC time-weighted average (TWA) across 2011/12 and
  2015. The key secondary marker is CHG-CVAI TWA. Each is centered and divided
  by its SD in its marker-specific common B landmark spine after B4 and before
  the B-continuous future-score requirement; those constants are reused in
  B-continuous and B-event.
- **Adjustment covariates:** 2011/12 age (continuous), sex, three-level
  education, NBS urban residence, partnered status, smoking, alcohol, CESD-10,
  any ADL limitation, hypertension, diabetes/high blood sugar, heart problems,
  and stroke. These are baseline covariates, not updated 2015 values.
- Explicit 2011 memory-related disease is a structural exclusion and is not
  added again as a covariate. Unreleased physical activity, 2015 routed disease
  and smoking variables, nap duration, and unverified medication constructs do
  not enter a locked primary model.

## 2. Single confirmatory estimand and model

### 2.1 Estimand

Among CHG-WC Cohort B-continuous participants, the confirmatory estimand is the
adjusted mean difference in annual change in the 0-21 cognition score associated
with a one-SD higher CHG-WC TWA. It is the coefficient
`beta_Zt` in points/year per SD. A negative value denotes faster mean decline.

### 2.2 Model

Let `Y_ij` be participant `i`'s score at assessment `j`, `t_ij` the actual
month-level years since that participant's 2015 assessment (`t=0` in 2015),
`Z_i` the standardized CHG-WC TWA, and `C_iq` the baseline covariates. Fit by
REML:

```text
Y_ij = beta_0 + b_0i + beta_t t_ij + beta_Z Z_i + beta_Zt Z_i*t_ij
       + sum_q [gamma_q C_iq + delta_q C_iq*t_ij] + epsilon_ij
```

- The locked covariance model has a participant random intercept `b_0i`.
  Fixed-effect inference uses two-sided 95% CIs and communityID-clustered CR2
  uncertainty, pooled across imputations as specified below.
- Every adjustment covariate enters both as a main effect and as a
  covariate-by-time interaction. Factor interactions include all nonreference
  indicators. This prevents the exposure-by-time coefficient from relying on
  an unstated common covariate trajectory.
- The 2015 cognition score is already the time-zero response and is **not**
  duplicated as a baseline covariate. The same rule applies to the 2011/12
  score in Cohort A.
- The confirmatory null is `H0: beta_Zt = 0`, tested two-sided at alpha 0.05.
  No data-dependent switch to a random-slope model is allowed.
- Mandatory sensitivities retain the same estimand and adjustment set but use
  (a) a correlated participant random intercept and time slope, and (b) visit
  as a categorical time variable with all exposure-by-visit and
  covariate-by-visit interactions. Singularity or convergence failures are
  reported; they do not redefine the primary model.
- ML may be used only for a prespecified nested-model diagnostic. Reported
  primary coefficients and CIs come from the REML fit.

The CHG-CVAI B-continuous model and the Cohort A models use the same architecture.
For Cohort A, time is actual years since 2011/12 and the exposure is the
standardized 2011/12 marker rather than TWA.

## 3. Missing covariates, incomplete cognition, and weighting

### 3.1 Multiple imputation and complete cases

- The primary adjusted analyses use **30 multiply imputed datasets** for
  missing baseline adjustment covariates. Imputation is participant-wide and
  precedes creation of long rows and interaction terms.
- Exposure values, structural eligibility variables, death, impairment/event
  states, and missing cognition outcomes are not imputed. Observed exposures,
  all observed cognition scores, visit indicators and dates, follow-up/death
  states, proxy/nonassessment indicators, and prespecified auxiliary predictors
  inform covariate imputation but are not overwritten. Person, household, and
  community identifiers are never imputed or treated as numeric predictors;
  `communityID` is retained as the clustering field.
- Derived terms and interactions are passively recomputed within each imputed
  dataset. Coefficients and valid variance estimates are pooled with Rubin's
  rules. The number of imputations, fraction of missing information,
  convergence, and observed-versus-imputed distributions are reported.
- To preserve the visit-date information while avoiding ill-conditioned
  imputation equations, continuous protected auxiliary predictors are centered
  and scaled inside the MICE engine; their original observed values and
  missingness are restored before any analysis. This is a numerical
  transformation only and does not change the imputation targets.
- Chain mean/variance diagnostics are formally assessed for a target when at
  least five participant values are missing. Targets with fewer than five
  missing values are retained in the chained equations but explicitly marked
  as too sparse for a meaningful chain diagnostic rather than treated as a
  convergence failure.
- A model using participants complete for the exact adjustment set is a named
  sensitivity, never a replacement primary analysis.
- The mixed model uses all observed eligible scores under a likelihood-based
  MAR assumption conditional on its model variables. Cognition after death is
  impossible rather than missing and is never imputed.

### 3.2 Inverse-probability-of-observation weighting (IPOW) and released weights

- IPOW is a sensitivity for selection into and retention of alive cognitive
  observation. Its source denominator is B0-B4 for B-continuous and the full
  2015 B-event risk set for the event analysis. A death process is kept
  separate from alive cognitive nonobservation.
- Denominator models use only information available before the visit. The 2018
  model includes exposure, exact 2015 cognition, and the locked 13 baseline
  covariates. The 2020 model additionally includes the nonredundant prior-visit
  state components, filled prior cognition plus its missingness indicator,
  prior visit month, and the prespecified source-response and proxy-exclusion
  indicators. The process-issue composite remains captured for audit but is
  excluded from the denominator only after a zero-mismatch assertion verifies
  that it is exactly reconstructible from prior cognition missingness and
  source-response status; any departure from that relation stops the analysis.
  Wave-specific numerator models are intercept-only.
  Stabilized weights are normalized to mean 1 within wave and truncated at the
  1st and 99th percentiles. Positivity, extreme weights, truncation counts, and
  effective sample size are reported.
- **Dated pre-formal clarification (2026-08-18):** because a participant may
  miss cognition in 2018 and return in 2020, the 2018 and 2020 outcome
  contributions use visit-specific conditional observation weights. The
  realised 2018 response/nonresponse ratio is never multiplied into the 2020
  contribution. Baseline has weight 1. The intercept-only numerator is a
  wave-specific scalar and therefore cancels under within-wave normalization.
  This clarification was locked after an aggregate pilot exposed the ambiguity
  and before any formal `m=30` IPOW result was generated; the earlier cumulative
  pilot is superseded and cannot be used as a manuscript result.
- A continuous-outcome IPOW sensitivity is fitted as a marginal weighted GEE.
  Its primary robust uncertainty is clustered at the `communityID` PSU, which
  permits arbitrary within-community dependence across participants and their
  repeated visits; participant-cluster robust uncertainty is reported only as
  a sensitivity. `lmer(..., weights=...)` is **not** interpreted as an IPOW or
  survey-weighted estimator.
- For B analyses, unweighted, 2015 `Blood_weight`, IPOW, and
  `Blood_weight * IPOW` results are presented separately. Cohort A uses the
  2011 blood weight only in its released-weight sensitivity. The 2011 and 2015
  released weights are never multiplied or averaged.

## 4. Key secondary B-event analysis

### 4.1 Estimand and state process

The event estimand is the adjusted probability of **first detected**
research-defined cognitive impairment by the 2020 visit, with death as a
competing state, under the observed visit process. It is not the hazard or date
of latent biological onset. Research-defined impairment means a valid direct
score at or below the frozen exposure-independent cutoff selected by age at
assessment and fixed 2011 education.

Preserve these six visit states in the analytic data and flow:

- `I`: first detected impairment;
- `D`: competing death before a detected impairment;
- `N`: observed and nonimpaired;
- `C`: directly scored but impairment unclassifiable because a locked cutoff
  input is unavailable;
- `M`: known alive but no valid direct cognitive classification; and
- `U`: alive/death status unresolved or lost.

`I` and `D` are absorbing. A later death never overwrites an earlier `I`.
`C`, `M`, and `U` do not establish impairment and may be followed by a later
observed state. The multinomial likelihood combines `C` and `M` as the
alive-unclassified state `M*`; their separate counts remain reported. A `U`
visit contributes no primary transition likelihood, but a participant who
returns may contribute a later transition.

The history strata are locked as:

1. 2015 observed nonimpaired to the 2018 visit;
2. 2018 observed nonimpaired to the 2020 visit; and
3. 2015 observed nonimpaired to the 2020 visit after `C`, `M`, or `U` in 2018.

Thus, impairment first detected in 2020 after unobserved 2018 cognition has
the detection interval `(2015, 2020]`, never `(2018, 2020]`. Actual interview
months define interval boundaries and follow-up summaries; no midpoint is
created.

### 4.2 Primary visit-state model

For each participant still free of prior `I` or `D`, fit a pooled multinomial
logit model to the 2018 and 2020 visit rows, with `N` as reference:

```text
log{Pr(S_ij=s | H_ij) / Pr(S_ij=N | H_ij)}
    = alpha_s,H(ij) + beta_s Z_i + gamma_s' C_i,
      s in {I, D, M*}
```

- `H_ij` is the three-level history above. The primary model uses a common
  exposure coefficient across visits and no exposure-by-visit or
  covariate-by-visit terms. Exposure-by-visit is a named sensitivity.
- `C_i` is the locked 2011/12 adjustment set plus the exact 2015 cognition
  score. Including that score makes this a conditional/prognostic association,
  not a total or causal exposure association.
- The targeted coefficient is `beta_I`: a multinomial odds ratio for detected
  impairment versus observed nonimpairment at a visit, **not a hazard ratio**.
  Death and alive-unclassified coefficients describe the competing visit
  process and are not additional confirmatory tests.
- Primary `beta_I` inference uses one-way community-cluster HC1 covariance and
  a t reference with `G_community - 1` complete-data degrees of freedom, as
  specified in the dated 2026-08-18 correction. Participant-cluster HC1 and the
  multinomial observed-Hessian covariance are sensitivities only.
- Also report model-standardized 2020 first-detection probabilities at `Z=0`
  and `Z=1`, averaged over the analysis covariate distribution, with risk
  difference and risk ratio. Use 500 bootstrap replicates that resample whole
  communities, retaining all participants and all available visit rows within
  every selected community; never bootstrap participants or rows independently.
- A retention-IPOW sensitivity excludes unresolved alive-unclassified visit
  outcomes from the impairment contrast and weights alive cognitive
  observation. Death remains a modeled competing state.

This multinomial visit-state model is the robust primary event implementation
available with only the 2015, 2018, and 2020 assessment visits. A genuine
interval-censored competing-risk model may be added only as a sensitivity if
its R package/version is pinned, variable-width left/right intervals are used,
and convergence and identifiability diagnostics pass. For that sensitivity,
an impairment interval begins at the last observed nonimpaired assessment; a
death interval begins at the last confirmed alive/contact assessment. The right
endpoint is the first impairment-detection or death visit, respectively. Final
alive-unobserved participants are right-censored for impairment at the last
observed nonimpaired assessment, not at a later visit with no cognition.

## 5. Exposure shape and other secondary parameterizations

- The locked primary exposure relation is linear per SD.
- Restricted cubic splines use four knots at the 5th, 35th, 65th, and 95th
  percentiles of the marker-specific structural reference distribution. Knots
  are frozen before future-outcome selection and reused in all relevant fits.
- In continuous models, all spline bases enter as main effects and as
  basis-by-time interactions. Report a joint overall trajectory test and a
  joint nonlinear interaction test. In the event model, spline analyses target
  impairment only and are exploratory; sparse death counts do not support a
  death-specific spline claim.
- Baseline value, cumulative burden, annual change, and four two-point pattern
  categories are fitted in separate models, never jointly with their algebraic
  relatives. Two measurements define **patterns**, not latent trajectories.
- Cognitive domains, subgroup interactions, alternative cutoffs, visit-age
  CVAI, fasting/top-code rules, and exclusions for stroke, cancer, low BMI, or
  possible prodromal weight loss are supportive or exploratory sensitivities.

## 6. Multiplicity lock

- There is one confirmatory test: CHG-WC TWA-by-time in Cohort B-continuous,
  two-sided alpha 0.05.
- The key-secondary family contains exactly three tests and uses Holm adjustment
  regardless of the confirmatory result: (1) CHG-CVAI TWA-by-time in
  B-continuous, (2) `beta_I` for CHG-WC in B-event, and (3) `beta_I` for
  CHG-CVAI in B-event.
- Cohort A, other exposure summaries, spline/nonlinearity tests, cognitive
  domains, and subgroup interactions are explicitly supportive/exploratory.
  Within each separately named exploratory family, report Benjamini-Hochberg
  adjusted q-values as well as unadjusted estimates and CIs. Do not combine
  unrelated families to obtain a favorable adjustment.
- Prediction metrics are not hypothesis tests and do not inherit confirmatory
  language.

## 7. Incremental prediction boundary

Prediction is exploratory and limited to the fixed 2020 horizon using the same
visit-state/competing-death framework. Compare, separately for WC and CVAI:

- `P0`: locked clinical covariates plus exact 2015 cognition;
- `P1`: `P0` plus CHG TWA and WC TWA, or CHG TWA and CVAI TWA;
- `P2`: `P1` plus the centered component interaction; and
- `P3`: `P0` plus CHG-WC TWA or CHG-CVAI TWA alone.

The product marker must be compared with `P1` and `P2`, not only with `P0`.
Use 500 participant-level bootstrap replicates for optimism correction; all
imputation, scaling, interaction construction, and model fitting occur inside
the resample. Do not split this sample into development and test subsets.
Report optimism-corrected competing-state Brier score, calibration intercept
and slope with a calibration plot, and fixed-horizon observation-weighted AUC
as secondary, with bootstrap differences between models. Do not report NRI or
IDI. Decision-curve analysis is prohibited unless a real clinical action and
threshold range are specified by amendment. AUC improvement alone is not
clinical utility.

## 8. Prohibited event-time analyses

**Midpoint Cox claims are invalid for these data and are forbidden.** The same
applies to right-endpoint Cox, ordinary Fine-Gray/`cmprsk` analyses using an
invented event date, standard time-dependent AUC or concordance based on those
dates, and any statement that the visit-state odds ratio is an approximate
hazard ratio. These methods are not permitted even as inferential
sensitivities. `survival::coxph()` does not solve interval-censored competing
risk by assigning a midpoint. This section supersedes any earlier wording that
allowed a midpoint or endpoint survival model as a sensitivity.

## 9. Current aggregate feasibility snapshot

The aggregate build available on 2026-08-17, before imputation or any
exposure-outcome fit, is:

| Marker | Cohort A | B-continuous (2/3 scores) | B-event | First detected impairment | Death | Alive cognition unobserved | Unclassifiable | Event-free observed | Unknown/lost |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CHG-WC | 4,366 | 1,995 (923/1,072) | 2,377 | 452 | 117 | 802 | 1 | 975 | 30 |
| CHG-CVAI | 4,336 | 1,966 (909/1,057) | 2,339 | 445 | 113 | 789 | 1 | 963 | 28 |

These counts support the prespecified linear mixed models and a parsimonious
common-exposure visit-state model. They do not support high-dimensional
death-specific splines, many exposure-by-visit terms, or fine subgroup claims.
The large alive-unobserved state makes process reporting and IPOW sensitivity
essential. No model result may be described as population incidence or a
causal effect.

The CHG-CVAI row was regenerated after the dated, outcome-blind adult-height
plausibility amendment in `anthropometric_tail_amendment.md`. The CHG-WC row is
unchanged. The cleaned B-landmark CHG-CVAI TWA has mean 520.7400 and SD
242.8528 (n=2,843), so the earlier extreme-tail release gate is closed.

## 10. Diagnostics, reporting, and privacy

- Mixed-model reporting includes convergence/singularity, residual and
  influence checks, floor/ceiling summaries, time-category sensitivity, effect
  estimates, 95% CIs, and exact p-values.
- Event-model reporting includes state counts by visit/history, predicted
  probabilities that sum to one, separation/convergence checks, bootstrap
  failures, and IPOW positivity/effective-sample-size diagnostics.
- Report all prespecified models, including null, imprecise, or directionally
  discordant results. Association language is mandatory throughout.
- Participant IDs, rows, individual scores/exposures, and small record excerpts
  are never printed or persisted. Persistent outputs are aggregate flow/QC,
  model estimates, tables, figures, and metadata only.
