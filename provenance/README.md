# Provenance records

`formal05_frozen_manifest.csv` is an unmodified copy of the completed Formal05 release manifest. It describes the original 49 aggregate payloads, the manifest itself, the 21 executed code files, and the four locked stage-03 inputs. Many payloads named in that historical manifest are intentionally not duplicated in this curated package; selected comparison outputs are under `reference_results/formal05/`.

`formal05_release_comparison.csv` compares each frozen code/input hash with the corresponding file in this package. The expected single nonmatch is `analysis/config.R`, whose local absolute archive paths were replaced with portable project-relative defaults. This is a packaging-only path sanitization; the analytic constants and archive member map remain unchanged.

The package-level `MANIFEST.csv` and `SHA256SUMS.txt` are separate integrity records for the curated release itself.

