# Researcher workflow: controlled cohort intake and exploration

This guide uses existing functions only. It does not create a general CSV importer or prescribe a study’s statistical plan. Run commands from the project root in the active project R environment. Keep identifiable source files in an approved secure location; never commit cohort data or unreviewed reports.

## 1. Place and inventory the cohort

Use the study’s approved storage location (for example, a protected `private_data/<study>/` directory if that path is authorized locally). Record a source inventory, data dictionary/codebook, extraction date, assay platform, units, and a pseudonymous ID map under the project’s controlled-access policy. Do not place direct identifiers in Git or ordinary reports. Review [`real_cohort_input_contract.md`](real_cohort_input_contract.md) and the synthetic templates before mapping fields.

## 2. Inspect and validate structure

First verify file names, dimensions, identifiers, missingness codes, units, and sample relationships using the source system’s approved tooling. Resolve participant versus specimen identifiers explicitly. Confirm each matrix orientation and every sample-to-participant mapping. Do not use row order as an ID join and do not silently discard unmatched IDs.

The existing CSV reader is restricted to the six synthetic files in `data/synthetic_v0.1/analysis/`. For a new study, prepare a study-specific MAE using documented mappings and approvals; do not point `ingest_synthetic_csv()` at arbitrary cohort tables.

## 3. Create and validate a MultiAssayExperiment

Construct one named `SummarizedExperiment` per assay, with feature rows and assay-observation columns. Include participant metadata in `colData`; represent phenotype/covariate roles with documented column names and classes. Build `sampleMap` from exact experiment column names to primary participant row names. Validate and serialize a new, non-overwriting RDS path:

```r
stopifnot(methods::is(mae, "MultiAssayExperiment"))
methods::validObject(mae)
out <- "private_data/STUDY_ID/derived/study_mae_v01.rds"
if (file.exists(out)) stop("Refusing to overwrite an existing RDS")
saveRDS(mae, out)
```

`mae` is a placeholder for the object produced by the approved study preparation code; this project does not currently provide an arbitrary CSV-to-MAE constructor. Keep raw inputs immutable and record checksums/provenance as required by the study.

## 4. Run structural landscape and QC

Use a fresh output directory that does not already exist or contain files. Source the implemented stages and run the RDS route:

```r
source("R/ingestion/data_ingestion.R")
source("R/landscape/data_landscape.R")
source("R/qc/qc_diagnostics.R")
source("R/reporting/workbench_report.R")
source("R/workflow/workbench_workflow.R")

result <- run_workbench(
  "private_data/STUDY_ID/derived/study_mae_v01.rds",
  input_type = "rds",
  output_dir = "private_data/STUDY_ID/reports/landscape_qc_v01"
)
```

Review experiment dimensions, feature/participant missingness, actual ID overlap, metadata types, structural warnings, and report figures. QC is descriptive and read-only. It does not filter or impute. Its Shapiro-Wilk and robust-z checks apply only to eligible numeric metadata, not all assay features. No warnings does not mean no quality issues. Confirm output disclosure safety before sharing reports.

## 5. Choose methods against the research question

Predefine outcome, exposure, time point, covariates, contrast, missing-data policy, multiplicity family, and assumptions. Review measurement scales and confounding. Use tidyexposomics only when the required inputs and package assumptions match; the project adapter requires explicit exposure feature names and explicit outcomes/covariates. The synthetic demo shows the invocation pattern:

```r
source("R/analysis/tidyexposomics_analysis.R")
view <- prepare_tidyexposomics_view(
  result$mae,
  exposure_experiment = "environmental_exposures",
  exposure_features = c("exposure_air_01", "exposure_air_02",
                        "exposure_metal_01", "exposure_pesticide_01"),
  outcomes = "health_inflammation_score",
  covariates = c("age", "sex", "bmi", "smoking"),
  missing_data = "complete_case"
)
fit <- run_tidyexposomics_analysis(
  view,
  family = "gaussian",
  correction_method = "BH"
)
```

This is the actual invocation pattern and field naming used by `scripts/run_tidyexposomics_demo.R` on the synthetic cohort. For a real cohort, first inspect its experiment and `colData` names, then substitute the study’s verified names. The project wrapper supports `missing_data = "error"` or `"complete_case"` on `prepare_tidyexposomics_view()`; it does not take a missing-data argument in `run_tidyexposomics_analysis()`.

These names are illustrative; check actual MAE experiment and metadata names first. For binary outcomes use a justified binomial model and appropriately coded two-level outcome. The adapter’s complete-case option changes the analyzed cohort; report the retained IDs/count and compare characteristics with excluded participants. Do not interpret an association as causal without a causal design and assumptions.

For multivariate integration or prediction, select methods based on design, class balance, sample size, feature count, repeated measures, and validation needs. Prevent leakage by nesting preprocessing, feature selection, and tuning within resampling. Run3 is a software demonstration only: DIABLO did not improve on its majority baseline; MOFA’s formal convergence was not independently verified; generic feature IDs limited enrichment.

## 6. Generate and interpret outputs

Use `scripts/run_workbench_demo.R` or `scripts/demo_data_ingestion.R` only for the synthetic cohort; those scripts create demo artifacts under synthetic data paths. The tidyexposomics demo is `scripts/run_tidyexposomics_demo.R`. Before any real-data run, inspect the script’s output destinations and ensure they are approved and unused. Review analysis tables, missingness and sample-selection summaries, code, package versions, figures, uncertainty intervals, and limitations together. Clearly label exploratory and unvalidated results. Preserve the MAE and use new versioned output directories rather than replacing earlier results.

For repeatability, record the source MAE version/checksum, seed where relevant, R and Bioconductor versions, lockfile state, Python/MOFA environment if used, parameters, exclusions, and session information. Do not use simulation truth in real-cohort fitting.
