# Formal B-event model analysis

Generated: 2026-08-22 17:05:25 CST

## Status

Formal analysis (m=30, maxit=20, whole-community pairs bootstrap B=500).
- Overall gates: 48/48 passed.
- Gate verdict: PASSED.
- Synthetic tests: 19/19 passed.

## Community-cluster robust beta_I primary

- CHG-WC: log-OR 0.0284, OR 1.0289 (95% CI 0.9089 to 1.1647; p=0.6522; MI MC error/SE=0.0082).
- CHG-CVAI: log-OR 0.0655, OR 1.0677 (95% CI 0.9434 to 1.2085; p=0.2984; MI MC error/SE=0.0077).

Community-cluster HC1 variance is primary with cadjust=TRUE and complete-data t df equal to G_community minus 1.
Participant-cluster HC1 and multinom observed-Hessian variances are sensitivities only and do not enter Holm.
Participant-cluster/Hessian sensitivity rows available: 2/2.

## Standardized 2020 modeled non-U risks

- CHG-WC: I risk at Z=0 0.1986, at Z=1 0.2031, RD 0.0044, RR 1.0222.
- CHG-CVAI: I risk at Z=0 0.1987, at Z=1 0.2103, RD 0.0116, RR 1.0584.

These are standardized risks under the modeled four-state non-U process;
they are not unconditional six-state cumulative incidence estimates.

## Whole-community pairs bootstrap

- CHG-WC: 500/500 successful (rate 1.000).
- CHG-CVAI: 500/500 successful (rate 1.000).
- CHG-WC: backend psock, workers 4; community-position draw SHA-256 0f8fc827269739fa4455afdc7830f4ded2edd505df96dcf661032b10b56ad5e8.
- CHG-CVAI: backend psock, workers 4; community-position draw SHA-256 a029efc8675a84223aff0fdea0688ff6c6a03278937ac5f0da5f940df825a364.
- Formal execution uses PSOCK-4; the same-process pilot equivalence gate passed before launch.
- CHG-WC I_risk_difference: percentile 95% CI -0.0131 to 0.0237.
- CHG-WC I_risk_ratio: percentile 95% CI 0.9316 to 1.1196.
- CHG-CVAI I_risk_difference: percentile 95% CI -0.0071 to 0.0293.
- CHG-CVAI I_risk_ratio: percentile 95% CI 0.9631 to 1.1493.

## Single confirmatory result (outside Holm family)

- CHG-WC B-continuous exposure-by-time: n=1995 participants / 5062 observations / 350 communities; estimate 0.002427, SE 0.017045, df 147.098, 95% CI [-0.031258 to 0.036111], raw p=0.886979.
This is the single two-sided confirmatory test at alpha 0.05 and is not
a member of, or a gate for, the key-secondary Holm family.

## Fixed unconditional key-secondary Holm family

- 1. CHG-CVAI B-continuous exposure-by-time: raw p=0.9961, Holm p=1.0000.
- 2. CHG-WC B-event robust beta_I: raw p=0.6522, Holm p=1.0000.
- 3. CHG-CVAI B-event robust beta_I: raw p=0.2984, Holm p=0.8952.

The family is fixed at three tests, is never shrunk, and runs regardless
of the confirmatory result. CHG-CVAI continuous is member 1; the CHG-WC
confirmatory continuous p-value is excluded.

## Interpretation and privacy

Results describe adjusted associations and must not be interpreted causally.
Only aggregate QC, diagnostics, estimates, and interval summaries were
persisted. No community labels, participant identifiers, participant
rows, community draws, score contributions, or bootstrap replicate
matrices were written.
