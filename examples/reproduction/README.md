# Synthetic reproduction bundle

This directory is a curated set of synthetic inputs and source files used by the original run3 demonstration. It is separate from the `functions/` educational reference pages and from the public website rendering.

- `data/synthetic_v0.1/analysis/` contains the synthetic source MAE and participant-level analysis CSVs.
- `data/synthetic_v0.1/truth/simulation_truth.csv` is separate post hoc simulation truth; never use it for fitting, tuning, or feature selection.
- `R/` and `scripts/` contain the synthetic generator, project adapter helpers, and run3 analysis builder.
- `reports/tidyexposomics_explorer_run7/function_inventory.csv` and `reports/tidyexposomics_full_showcase_run1/function_execution_status.csv` are small source prerequisites for the builder.

The builder expects a compatible R 4.6/Bioconductor 3.23 environment and tidyexposomics 1.0.0 plus its analysis dependencies. MOFA requires a separate compatible Python/mofapy2 environment; no Python environment or R package library is bundled. No lockfile restore was verified for this release. The run3 builder refuses to overwrite an existing output folder.
