# CHARLS CHG-WC/CHG-CVAI and cognitive outcomes: analysis code

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22162967.svg)](https://doi.org/10.5281/zenodo.22162967)

This is the privacy-safe analysis-code release for the manuscript **“Time-Weighted Composite Glycolipid-Adiposity Indices and Subsequent Cognitive Change and First-Detected Research-Defined Cognitive Impairment: A Longitudinal CHARLS Study.”** It contains the R analysis drivers, reusable functions, locked specifications, selected aggregate reference results, and provenance records needed to understand and reproduce the reported analyses.

## Privacy and data boundary

No CHARLS source archive, unpacked source file, participant-level row, participant identifier, community label, model object, bootstrap replicate matrix, credential, or author contact detail is included. The included CSV files are aggregate flow counts, diagnostics, estimates, or provenance records.

CHARLS data must be requested and downloaded separately by an authorized user. See [DATA_ACCESS.md](DATA_ACCESS.md). Do not add source archives or extracted participant-level data to this directory or to a public repository.

## Contents

- `analysis/00_preflight.R` through `analysis/06_event_retention_ipow_formal.R`: executable analysis stages.
- `analysis/06_event_retention_ipow_sensitivity.R`: retained only because the formal retention-IPOW driver parses a small audited set of pure utility functions from it; it is not the manuscript release driver.
- `analysis/R/`: reusable import, harmonization, cohort, imputation, and modeling functions.
- `analysis/config.R`: path-sanitized public configuration. Analytic constants and archive-member names are unchanged from the frozen analysis.
- `analysis/specs/`: locked analysis plan, amendments, eligibility rules, and variable dictionaries.
- `analysis/output/`: four aggregate prerequisites used by downstream locked checks. Running stages 01–03 regenerates these files.
- `reference_results/`: a deliberately limited set of aggregate outputs for comparison; these are not analysis inputs.
- `provenance/`: the original Formal05 frozen manifest and a package-to-frozen-source comparison.
- `environment/package_versions.csv`: software versions used for the reported analyses.
- `tools/`: local manifest builder and privacy/integrity verifier.

Development scripts, stale or superseded outputs, pilot outputs, caches, manuscript files, figures, tables, and raw or derived row-level data are intentionally excluded.

## Software environment

The reported analyses used R 4.6.0. Exact package versions are recorded in `environment/package_versions.csv`. Install those versions in an isolated R library before attempting an exact reproduction. The scripts do not install packages or make network calls.

The most computationally intensive stage is Formal05: the recorded m=30, B=500, four-worker run took approximately 42 hours on the original Windows host. Runtime will vary by hardware.

## Data configuration

From the package root, either place the seven separately obtained archives under `data/charls/` using the filenames below, or set the corresponding environment variables:

| Environment variable | Default project-relative filename |
|---|---|
| `CHARLS_2011_QUESTIONNAIRE` | `data/charls/household_and_community_questionnaire_data.rar` |
| `CHARLS_2011_BLOOD` | `data/charls/Blood_2011.zip` |
| `CHARLS_2013_ARCHIVE` | `data/charls/CHARLS2013_Dataset.zip` |
| `CHARLS_2015_ARCHIVE` | `data/charls/CHARLS2015r.zip` |
| `CHARLS_2015_BLOOD` | `data/charls/Blood-2015.zip` |
| `CHARLS_2018_ARCHIVE` | `data/charls/CHARLS2018r.zip` |
| `CHARLS_2020_ARCHIVE` | `data/charls/CHARLS2020r.zip` |

Archive names can differ across authorized CHARLS downloads; environment variables take precedence over the defaults. The scripts read selected columns directly from the archives and persist only aggregate outputs.

## Reproduction order

Run commands from the package root. `Rscript` must resolve to the intended R 4.6.0 installation.

```powershell
Rscript analysis/00_preflight.R
Rscript analysis/01_build_cohorts.R
Rscript analysis/02_descriptive_analysis.R
Rscript analysis/03_primary_continuous_models.R
Rscript analysis/04_ipcw_continuous_sensitivity.R
```

Formal05 has a data-free synthetic mode:

```powershell
$env:CHARLS_EVENT_SYNTHETIC_ONLY = '1'
Rscript analysis/05_event_models.R
Remove-Item Env:CHARLS_EVENT_SYNTHETIC_ONLY
```

The full Formal05 event analysis requires an explicit four-worker selection after review of the synthetic and pilot gates:

```powershell
$env:CHARLS_EVENT_SYNTHETIC_ONLY = '0'
$env:CHARLS_EVENT_PILOT_ONLY = '0'
$env:CHARLS_EVENT_BOOTSTRAP_WORKERS = '4'
Rscript analysis/05_event_models.R
```

The formal retention-IPOW sensitivity defaults to a data-free synthetic preflight. Its real-data branch requires two explicit opt-in flags:

```powershell
Rscript analysis/06_event_retention_ipow_formal.R
$env:CHARLS_EVENT_RETENTION_FORMAL = '1'
$env:CHARLS_EVENT_RETENTION_FORMAL_SYNTHETIC_ONLY = '0'
Rscript analysis/06_event_retention_ipow_formal.R
```

Unset task-specific environment variables after the run if the shell will be reused.

## Frozen Formal05 provenance

The original frozen Formal05 manifest records 21 directly executed code files plus four locked stage-03 inputs. Every original source and locked input still matched its frozen SHA-256 when this package was assembled. The public `analysis/config.R` intentionally has a different hash because seven user-specific absolute archive paths were replaced with project-relative defaults; analytic constants and archive-member mappings were retained. See `provenance/formal05_release_comparison.csv`.

The Formal05 driver pins the stage-03 model code, two aggregate stage-03 files, and the continuous-results release record by SHA-256. A rerun therefore fails closed if those locked inputs do not reproduce byte-for-byte under the specified environment.

## Verify the package

After extraction, run:

```powershell
pwsh -File tools/verify_release.ps1
```

The verifier checks the manifest and SHA-256 list, unexpected files, forbidden data/archive formats, local absolute paths, likely credentials, exact identifier-like CSV headers, 12-digit standalone fields in included aggregate artifacts, and the Formal05/Formal06 aggregate privacy flags. It does not prove that an authorized local CHARLS dataset is nonidentifying; raw data remain outside this package by design.

The repository-level `.gitattributes` disables automatic text conversion so that Git checkouts and source archives preserve the byte-exact files recorded in `SHA256SUMS.txt`.

## Version and license

This package is version 1.0.0 and is released under the [MIT License](LICENSE). Citation metadata are provided in [CITATION.cff](CITATION.cff).

## Citation and archival record

The public source repository is [joewayne8/charls-chg-cognition-analysis](https://github.com/joewayne8/charls-chg-cognition-analysis). The exact `v1.0.0` release is archived in Zenodo at [https://doi.org/10.5281/zenodo.22162967](https://doi.org/10.5281/zenodo.22162967). The concept DOI for all versions is [https://doi.org/10.5281/zenodo.22162966](https://doi.org/10.5281/zenodo.22162966).

Suggested citation:

Wei Z, Wu B, Wang Z. *Analysis code for time-weighted composite glycolipid-adiposity indices and cognitive outcomes in CHARLS*. Version 1.0.0. Zenodo; 2026. https://doi.org/10.5281/zenodo.22162967
