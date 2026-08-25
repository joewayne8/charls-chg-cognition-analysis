# Dated scope amendment: focused Cohort B landmark manuscript

**Date finalized:** 2026-08-18 (Asia/Shanghai)

## Timing and governance

This amendment was finalized after the formal Cohort B continuous mixed-model result and the initial continuous observation-weighting results were available, but before any formal Cohort B event coefficient, standard error, P value, standardized risk, or bootstrap interval was produced or inspected. The initial weighting results were later superseded by the community/PSU-clustered formal rerun. The original analysis plan dated 2026-08-17 remains archived in the project record. This amendment does not alter the sole confirmatory test or the fixed three-test Holm family.

The analysis plan was internally locked for reproducible execution; it was not prospectively registered in a public registry. All manuscript statements must distinguish this internal lock from prospective registration and must disclose the timing above.

## Active inferential scope

The current manuscript is restricted to CHG-WC and CHG-CVAI time-weighted averages in Cohort B-continuous and Cohort B-event. Cohort A remains a constructed aggregate-QC population, but its baseline-marker outcome models and its 2011 released-weight sensitivity are outside the current manuscript.

Baseline-only, cumulative-burden, annual-change, two-point high/low pattern, spline, cognitive-domain, subgroup, and prediction analyses are also outside the active scope. They will not be used to modify the confirmatory or key-secondary conclusions. Any later execution of these analyses must be labelled post hoc or reported separately.

This narrowing reflects the focused pre-landmark question, the inability of two exposure measurements to identify latent trajectories, and the multiplicity and implementation burden of several highly correlated exploratory families. It is not justified as an outcome-blind amendment because the formal continuous results were already known; however, no formal event result had been generated or inspected.

## Confirmatory and key-secondary multiplicity

The sole unadjusted confirmatory test remains the Cohort B-continuous CHG-WC time-by-exposure interaction.

The fixed three-member Holm family remains, in this exact order:

1. Cohort B-continuous CHG-CVAI time-by-exposure interaction;
2. Cohort B-event CHG-WC impairment-versus-nonimpairment exposure coefficient;
3. Cohort B-event CHG-CVAI impairment-versus-nonimpairment exposure coefficient.

No analysis added or removed by this amendment changes that family.

## Active B-event retention sensitivity

The B-event retention sensitivity remains active because alive cognitive nonclassification is common. It is a sensitivity analysis and does not enter the Holm family.

Visit-specific stabilized inverse-probability-of-observation weights will be estimated on the full marker-specific B-event risk set. At each eligible follow-up visit:

- classifiable direct cognition (`I` or `N`) is coded as cognitively observed;
- `C`, `M`, and `U` are coded as cognitively unobserved while the participant is not known dead;
- known death (`D`) is excluded from the observation model.

Numerator models are intercept-only. Denominator models use temporally ordered baseline and prior-visit information consistent with the continuous observation-weight models. Ratios are visit-specific: a 2020 contribution must not inherit or multiply a realized 2018 response ratio. Weights are normalized and truncated within visit, with positivity, truncation, and effective-sample-size diagnostics reported.

The weighted sensitivity likelihood includes `I`, `N`, and the modeled competing-death state `D`. Cognitively unclassified states are excluded from this sensitivity likelihood; `I` and `N` rows receive observation weights and `D` rows receive weight 1. Primary uncertainty for the weighted impairment-versus-nonimpairment exposure coefficient uses the prespecified community/PSU-cluster robust variance, followed by Rubin/Barnard-Rubin pooling across imputations. This sensitivity does not require a second standardized-risk bootstrap.

The four released-weight/observation-weight specifications in the continuous weighting section apply only to Cohort B-continuous and must not be described as event-model specifications.

## Manuscript reporting constraints

The manuscript must:

- describe the current analysis as a focused Cohort B landmark study;
- state that the plan was internally locked but not prospectively registered;
- disclose that this scope amendment followed availability of the continuous results but preceded all formal event results;
- describe the reference article as motivating the temporal principle, not as a protocol whose full exposure-parameterization suite was reproduced;
- avoid calling two observed exposure measurements a latent trajectory;
- report the retention-weighted event analysis as a sensitivity analysis outside the Holm family.
