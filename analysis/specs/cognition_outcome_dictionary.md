# Locked Cognition and Outcome Dictionary

**Status:** Locked for implementation (version 1.0)  
**Landmark:** 2015  
**Primary cross-wave continuous outcome:** protocol-harmonized cognition,
0-21 points  
**Secondary conventional score:** CHARLS global cognition, 0-21 points

This specification was finalized before fitting exposure-outcome models. It is
based on Stata metadata, value-label dictionaries, aggregate encoding audits,
and the released questionnaire structure. No participant row is written or
displayed by the scoring pipeline.

## 1. Why two 0-21 scores are retained

The cognitive protocol is not identical across the outcome waves. In 2015,
delayed recall follows one immediate word-list exposure. In 2018 and 2020,
delayed recall follows three learning trials. Selecting only the first immediate
trial harmonizes immediate recall, but it cannot undo the additional learning
before delayed recall. A change in the conventional memory score could therefore
partly reflect protocol rather than cognition.

The locked primary cross-wave score is consequently:

```text
protocol-harmonized cognition (0-21)
  = first-trial immediate recall (0-10)
  + mental intactness (0-11)
```

The conventional score is retained as a prespecified sensitivity outcome:

```text
episodic memory (0-10)
  = [first-trial immediate recall + delayed recall] / 2

conventional global cognition (0-21)
  = episodic memory + mental intactness
```

Neither score is a clinical diagnosis of mild cognitive impairment or dementia.

## 2. Wave-specific source fields

| Wave | Immediate recall used in primary score | Delayed recall | Orientation | Serial 7 | Drawing | Direct-interview control |
|---|---|---|---|---|---|---|
| 2011/12 | `dc006s1`-`dc006s11` | `dc027s1`-`dc027s11` | `dc001s1`-`dc001s3`, `dc002`, `dc003` | `dc019`-`dc023` | `dc025` | `proxy` (`1=Yes`, `0=No`) |
| 2013 | first administration `dc006_1_s1`-`dc006_1_s11` | `dc027s1`-`dc027s11` | same stems as 2011 | `dc019`-`dc023` | `dc025` | no cognition-level proxy flag identified; rely on direct test administration evidence |
| 2015 | `dc006s1`-`dc006s12` | `dc027s1`-`dc027s12` | same stems as 2011 | `dc019`-`dc023` | `dc025` | `proxy` (observed release coding `1=Yes`, `0=No`) |
| 2018 | first trial `dc028_w4_s1`-`dc028_w4_s12` | `dc047_w4_s1`-`dc047_w4_s12` | `dc001_w4`, `dc002_w4`, `dc003_w4`, `dc005_w4`, `dc006_w4` | status `dc014_w4_1`-`dc014_w4_5`; answers `dc014_w4_1_1`-`dc014_w4_5_1` | `dc024_w4` | no verified cognition-level proxy flag |
| 2020 | first trial `dc012_s1`-`dc012_s13` | `dc028_s1`-`dc028_s12` | `dc001`-`dc005` | status `dc007_1`-`dc007_5`; answers `dc007_1_1`-`dc007_5_1` | `dc009` | routed `proxy_5` (`1=Yes`, occasional `2=No`, structural blank for most direct interviews) plus word-test administration fields |

Interview time is obtained from `iyear` and `imonth`: 2011 `weight.dta`,
2013 `Weights.dta`, and 2015/2018/2020 `Sample_Infor.dta`. Time is represented
as calendar months divided by 12 because no day field is used.

## 3. Word-recall encoding

The released recall variables are multi-select option columns, not quantities to
sum. For word option `j`, selected responses are encoded as `j` (2018/2020
exports also use explicit zero for unselected); options 1-10 are valid words.
Count selected valid word options and never sum their stored codes.

- `11=None` is a valid score of zero only when no word option is selected.
- `12=Refused` makes the recall score missing, not zero.
- 2020 option `13=Cannot understand/incapable` makes the score missing.
- A simultaneous `None` and recalled word is an invalid combination and is set
  to missing with a QC flag.
- An entirely absent recall block is missing; it is not interpreted as zero.
- Repeated option codes in a reshaped response-slot representation count once.

The primary score uses the first immediate administration at every wave.
Three-trial learning measures in 2018 and 2020 are descriptive/sensitivity
outcomes for those waves and are not substituted into the primary cross-wave
score. The small, selectively repeated second/third administrations in 2013 are
not treated as a comparable three-trial learning protocol.

## 4. Mental-intactness scoring

### 4.1 Orientation, 0-5

In 2011, 2013, and 2015, `dc001s1`-`dc001s3` are a multi-select date block:
the expected selected codes are 1 for year, 2 for month, and 3 for day. An
unselected option receives zero points when the surrounding orientation block
was administered. `dc002` and `dc003` receive one point for code 1 and zero for
the documented incorrect code 2.

In 2018, each orientation item receives one point for code 1 and zero for code
5; code 97 is not assessed and yields missing. In 2020, code 1 is correct and
code 2 is incorrect; 997/999 are don't-know/refused and yield missing.

### 4.2 Serial subtraction, 0-5

The five expected numeric answers are 93, 86, 79, 72, and 65. In 2018 and
2020, the non-suffixed variables are administration/status fields and the
`*_1` variables hold the numeric answers. A refusal, don't-know, or absent
answer makes the serial-7 component missing under the strict primary score.

### 4.3 Figure drawing, 0-1

The documented correct code receives one point and the documented failed/error
code receives zero. Not assessed, don't-know, and refused codes yield missing.
The paper-and-pencil assistance variable is never substituted for drawing.

Mental intactness is the sum of orientation, serial subtraction, and drawing.
The strict primary score requires all three components.

## 5. Administration and missingness

- Cognition recorded during a verified proxy health interview in 2011, 2015,
  or 2020 is excluded from direct-test scoring.
- The 2015 records use `proxy=0` for No and `proxy=1` for Yes even though an
  attached value label also lists code 2 as No. The observed release encoding
  is used and the discrepancy remains documented in aggregate QC.
- In 2020, `proxy_5=1` is excluded. Code 2 or a structural blank accompanied by
  direct cognitive-item administration is treated as nonproxy; a blank cannot
  manufacture a score when the cognitive items themselves are absent.
- In 2018, no cognition-level proxy flag is inferred from an unrelated module.
  Explicit word-test refusal/reason fields and item administration codes are
  used instead.
- Refusal, don't-know, incapable, deaf/no-aid reason, and not-assessed are
  process missingness, not evidence of an incorrect cognitive response.
- Primary scoring is strict: no within-domain prorating. Component and process
  missingness are reported by wave. A named sensitivity analysis may use
  multiple imputation or inverse-probability weighting, but it may not recode
  nonassessment as zero.
- Ceiling/floor frequencies, valid-score rates, and component distributions are
  checked before modeling. These aggregate checks do not use exposure values.

## 6. Research-defined cognitive impairment

Incident research-defined cognitive impairment is based on the locked primary
protocol-harmonized score, not a clinical diagnosis. The 2015 reference sample
comprises directly assessed participants aged at least 45 years who can be
linked to the 2011 baseline demographic roster and have a valid primary score,
age, and 2011 education. This baseline-member restriction was frozen because
recursive 2015 education remained unresolved for 1,669 of 12,825 valid 2015
cognitive assessments, whereas 8,511 of 8,525 valid assessments linked to
baseline members had valid 2011 education. The reference restriction does not
depend on blood collection, marker availability, or any exposure value.

The primary cutoff is at least 1 SD below the 2015 mean within age group
(45-59, 60-69, or 70+) and education group (no formal education, primary, or
middle school and above). If a cell contains fewer than 100 participants, pool
the full reference population in that age group as no formal education versus
any education; if the applicable binary-education group remains below 100, use
the full age-specific reference population. This deterministic fallback is
logged.

Assessment age for cutoff selection uses a frozen survey-year convention.
For 2015, `ba002=1` routes to the recorded Hukou/ID birth year
`ba004_w3_1`, while `ba002=2` routes first to the reported actual birth year
`ba002_1`; 2018 applies the analogous `ba005_w4` route. If the routed year is
invalid, the other valid year is the documented fallback. If the route value
itself is absent, the directly reported actual birth year is used first and
the recorded Hukou/ID year second. Age is then
`interview year - routed birth year`. The month is not subtracted because
`ba003` identifies many birth dates as lunar-calendar dates and no validated
lunar-to-Gregorian conversion is available in the release. In 2020, the
released `xrage` is primary; it equals `2020 - zrbirthyear` in every record
where both are observed in the aggregate audit. If `xrage` is unavailable in
a future release, valid `zrbirthyear` is the first fallback and the sparse
actual-DOB year `ba003_1` is second. This rule was amended before
any exposure-outcome model was fitted after the route/calendar metadata audit
showed that an unconditional `ba004_w3`-first completed-age rule changed age
strata. Source, route, calendar, fallback, and invalidity flags are retained in
memory and reported only in aggregate.

The comparison operator is `<=`: a score exactly equal to the frozen mean-minus-
1-SD cutoff is classified as research-defined cognitive impairment. At each
follow-up, the participant's age at that assessment selects the applicable
frozen 2015 norm. Reusing the participant's 2015 age stratum at later waves is
permitted only as a named sensitivity analysis.

If the selected detailed, binary-education, or age-only norm has an undefined
or zero standard deviation, no cutoff is assigned and classification remains
missing. The algorithm does not search for a broader norm after selecting a
level by the prespecified sample-size rule. Ages outside 0-120 years, including
unrecode sentinels such as 999, are invalid and cannot select a norm.

Participants below their applicable cutoff in 2015 do not enter the landmark
incident-outcome risk set. First impairment at 2018 or 2020 is interval
ascertained. A decline of at least three points and impairment based on the
conventional score are sensitivity outcomes.

Absence of impairment in 2015 restricts only the incident-impairment risk set.
It must not be used to exclude participants from the primary continuous-score
mixed model, because doing so would truncate the baseline score distribution
and add avoidable selection and regression-to-the-mean concerns.

## 7. Mandatory automated checks

Before cohort construction is released to modeling, tests must verify:

1. all expected wave-specific fields exist;
2. multi-select words are counted, not summed;
3. the pre-2018 date block uses expected codes 1/2/3 rather than a universal
   `1=correct` rule;
4. 2018/2020 status fields are not mistaken for serial-7 answers;
5. proxy/refusal/not-assessed codes cannot produce a numeric primary score;
6. the primary score lies in 0-21 and its components in their stated ranges;
7. every row with a primary score has a documented interview month and direct
   test evidence; and
8. the conventional score is labeled as a sensitivity outcome in cross-wave
   models because of the learning-protocol change.
