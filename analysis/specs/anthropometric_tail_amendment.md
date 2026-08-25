# Prespecified Anthropometric Tail Amendment

**Decision date:** 2026-08-17  
**Timing:** before any exposure-outcome model was fitted  
**Scope:** height input to BMI, CVAI, and CHG-CVAI only

## Reason for the amendment

The official CHARLS physical-examination instruments record adult height in
centimetres. The released two-wave data nevertheless contain a small group of
positive height values below 100 cm. Under the earlier positivity-only lower
bound these observations generated extremely large BMI, CVAI, and CHG-CVAI
values and made the raw CHG-CVAI SD unusable.

An aggregate-only audit, performed without inspecting any exposure-outcome
association, found 29 linked records with height below 100 cm in at least one
wave. Fifteen occurred in an otherwise complete two-wave CHG-CVAI window.
Cross-wave ratios were heterogeneous, so the observations could not all be
defensibly repaired by multiplying the recorded value by 100.

## Locked rule

- Retain the documented missing codes 993 and 999 and the documented upper
  instrument limit of 210 cm.
- In this cohort of adults aged 45 years or older, set recorded height below
  100 cm to missing before computing BMI or CVAI.
- Preserve the raw value in memory and add the component-specific provenance
  flag `below_prespecified_minimum_height`.
- Do not convert any value from metres to centimetres and do not use the
  cognitive outcome or fitted model to decide which observation is retained.
- Do not impose a new empirical lower or upper bound on waist circumference or
  weight in this amendment. CHG-WC is therefore unchanged.

The 100-cm boundary is a conservative adult biological-plausibility screen,
not a claim that the questionnaire's electronic entry control imposed that
minimum. All cohort counts, exposure constants, descriptive tables, and
secondary CHG-CVAI models must be regenerated after this amendment.

## Sensitivity boundary

The cleaned, non-winsorized CHG-CVAI value is the key-secondary exposure. A
prespecified 0.5th/99.5th percentile winsorized analysis may be reported as a
robustness sensitivity using cutpoints frozen in the same structural landmark
population. The original unit-incompatible records are a data-quality
diagnostic and are not an inferential alternative analysis.
