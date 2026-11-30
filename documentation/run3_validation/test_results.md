# Project test results

## Execution

All five existing project test scripts completed successfully:

- `tests/test_data_ingestion.R` — passed.
- `tests/test_qc_diagnostics.R` — passed.
- `tests/test_simulation_generator.R` — passed.
- `tests/test_tidyexposomics_analysis.R` — passed.
- `tests/test_workbench_pipeline.R` — passed.

These are project-level R scripts using explicit assertions; they do not report a testthat assertion count. No test files or implementation modules were changed for this showcase task.

## Warnings and environment

Renv reported the project out of sync and could not acquire its user-cache sandbox lock because the sandbox denied creating the lock directory. The activation message also noted delayed sandbox setup. `mixOmics` reported an overwritten `print.rgcca` S3 method. None of these warnings caused a test failure. The installed library/lockfile discrepancy is detailed in `../installation/renv_lock_audit.csv`.

## Source preservation

The run3 builder compared serialized source and analysis MAE objects before and after the workflow and completed its preservation checks. The tests also passed their source/input integrity assertions. No project test edited or regenerated the analysis-facing cohort.
