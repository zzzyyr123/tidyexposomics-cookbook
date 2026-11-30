# Reproducibility audit

## Input and seed

All model inputs are from `data/synthetic_v0.1/analysis/synthetic_cohort.rds`. Simulation truth is not read by the showcase builder, model fits, or CV. Seed: 9042026. The builder verifies source-object serialization remains unchanged.

## R package environment

Project library entries: 348 | lockfile package entries: 230 | installed but absent from lock: 132 | version mismatches: 0
No `renv::snapshot()` was run. `renv::status()` reports the pre-existing out-of-sync state and may warn that the user-cache lock is inaccessible; see `../installation/renv_status.txt`. The 14 lockfile packages missing from the project library are base/recommended packages available in the R installation. No lock-version mismatches were found among installed project packages present in the lock. One repository label differs for BiocManager (lock URL versus installed `RSPM` label) while versions match. See [package-level lock audit](../installation/renv_lock_audit.csv) and [proposed direct dependencies](../installation/proposed_renv_dependencies.md).

The core showcase depends on tidyexposomics, MultiAssayExperiment, SummarizedExperiment, ggplot2, mixOmics, MOFA2, RGCCA, nipalsMCIA, limma, and the tidyexposomics visualization dependencies. MOFA additionally uses reticulate and the project-local mofapy2 environment; exact versions are documented in the manifests and MOFA environment diagnostic. The complete project library manifest and versions are in `../installation/project_library_manifest.csv`.

## Python and MOFA

The isolated `.venv/mofa` environment and direct/resolved pins are documented in `MOFA_environment_diagnostic.md` and `../installation/requirements-mofa.lock`.

## Reproduction

Run `scripts/build_tidyexposomics_full_showcase_run3.R` from the project root when the run3 output folder does not exist. The builder refuses to overwrite the destination. Run each `tests/test_*.R` suite from the root for regression checks.
