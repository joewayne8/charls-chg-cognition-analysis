# Release validation record

Validation date: 2026-08-29 (Asia/Shanghai)

The following checks were completed while assembling this package:

- All 25 original Formal05 code/input files matched the SHA-256 values in the frozen completed-release manifest before packaging.
- Package comparison: 24 files remain exact frozen byte matches; the only difference is the expected path-sanitized `analysis/config.R`.
- R parser: 31/31 included `.R` files parsed successfully.
- PowerShell parser: 2/2 release-tool scripts parsed successfully.
- Runtime check: R and 16 R package versions matched `environment/package_versions.csv` (17/17 components).
- Formal05 data-free synthetic mode: all synthetic gates passed; no CHARLS data were read and no analysis outputs were written.
- Formal06 data-free synthetic preflight: the retention helper self-test and all 102 classified adversarial tests passed; no CHARLS data were read.
- Package verifier was rerun after adding the MIT license and version 1.0.0 citation metadata. Exact inventory/hash checks passed; forbidden data/archive and cache files, local paths, email addresses, likely embedded credentials, and aggregate identifier-field findings were all zero. Formal05 and Formal06 privacy-contract checks passed.
- Repository byte preservation: `.gitattributes` disables automatic text conversion so checked-out files retain the exact bytes recorded by the release manifest and SHA-256 list.
- Final repository-tree audit: all 84 release files matched the curated package by path and byte content, the working tree was clean, and the remote `main` commit matched the local commit before the final metadata update.

The full real-data pipeline was not rerun from this curated package because CHARLS source data are intentionally excluded and must be obtained separately by an authorized user. The selected aggregate reference results and frozen provenance records document the previously completed real-data runs.
