# Primary continuous-results release

**Release date:** 2026-08-18  
**Status:** GO after independent aggregate-only review  
**Scope:** B-continuous CHG-WC confirmatory model and continuous-model
sensitivities only; IPCW and B-event results are not included.

## Locked primary estimates

The estimand is the adjusted difference in protocol-harmonized cognition
change, in points/year, per 1-SD higher marker TWA. Models used 30 covariate
imputations, a participant random intercept, actual assessment time, REML, and
community-clustered CR2 inference with Barnard-Rubin pooling.

| Marker | Participants / observations / communities | Estimate | 95% CI | p |
|---|---:|---:|---:|---:|
| CHG-WC | 1,995 / 5,062 / 350 | 0.00243 | -0.03126 to 0.03611 | 0.8870 |
| CHG-CVAI | 1,966 / 4,989 / 349 | -0.000083 | -0.03398 to 0.03381 | 0.9961 |

The five-year CHG-WC contrast was 0.0121 points (95% CI -0.1563 to 0.1806).
The estimates are compatible with small differences in either direction and
must not be described as proof of no effect, equivalence, or a causal null.

## Mandatory model-form sensitivities

- Random-slope results were effectively identical to the primary estimates.
  The fitted participant slope SD ranged from 0.000132 to 0.000246; this is
  reported as no material random-slope variation detected, not proof that
  individual slopes are identical.
- CHG-WC categorical-wave change contrasts per SD were 0.0278 points at 2018
  (95% CI -0.1345 to 0.1900; p=0.7355) and -0.0065 at 2020
  (95% CI -0.1776 to 0.1645; p=0.9400).
- CHG-CVAI categorical-wave change contrasts per SD were 0.0240 points at 2018
  (95% CI -0.1369 to 0.1848; p=0.7687) and -0.0184 at 2020
  (95% CI -0.1912 to 0.1545; p=0.8341).

## Release checks

- All 16 formal synthetic tests passed.
- MICE used 30 imputations and 20 iterations, with zero logged events.
- All assessable chain statistics were finite; the single missing alcohol
  value was correctly marked too sparse for chain assessment and suppressed.
- All 180 primary/sensitivity fits converged with zero warnings.
- The maximum pooled Monte Carlo error/SE ratio was 0.0084.
- Aggregate privacy review found no identifier column, exact 12-digit field,
  participant row output, or serialized/raw data file.

## Remaining release gates

The manuscript is not submission-ready until the B4-source IPCW marginal-GEE
sensitivity and the B-event multinomial/standardized-risk analyses (including
participant-level bootstrap uncertainty and multiplicity handling) are run and
independently audited.
