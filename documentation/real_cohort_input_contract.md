# Real-cohort input contract (preparation guide)

This contract describes the information needed to prepare an analysis-ready `MultiAssayExperiment` (MAE). It does **not** describe a general-purpose CSV importer: the only CSV ingestion function currently implemented is `ingest_synthetic_csv()` for the fixed synthetic six-file export. For a new cohort, use the study-approved ingestion/preparation process to build an MAE, validate it, save an RDS, then use `ingest_mae_rds()`.

## Required concepts and templates

The small templates in [`real_cohort_templates/`](real_cohort_templates/) contain invented values only. They are not a real cohort schema and do not imply that real cohort uses these field names.

| Input concept | Suggested tabular shape | Required review before MAE construction |
|---|---|---|
| Participant metadata | One row per primary participant ID; demographics and study-level variables. | Unique, nonblank pseudonymous primary ID; coding, units, collection timing, missingness, and allowable values documented. Keep direct identifiers outside analysis files. |
| Covariates | One row per participant for participant-level covariates, or a documented repeated-measures key if time-varying. | Pre-specify covariate roles and coding; distinguish continuous from numeric-coded categories; record reference levels and time point. |
| Clinical phenotypes | One row per participant/outcome time point, or a separate assay table if repeated. | Outcome definitions, units, ascertainment, time windows, binary/event coding, censoring, and missing-value semantics. |
| Exposure measurements | Long or wide table with participant/specimen ID, exposure code, value, unit, time, and qualifiers. | Preserve raw values; define nondetect/censoring codes and LOD/LOQ; record units, transformations already applied, sample matrix, and lab batch. Never merge only by row position. |
| Exposure codebook | One row per exposure code. | Unique stable code, display name, definition, matrix, units, method, detection limits, and any harmonization mapping. Review all recodes. |
| Omics matrix | Feature-by-sample for MAE assays (template uses feature rows and sample columns). | Stable unique sample IDs, explicit orientation, feature identifiers, assay units/scale, platform, preprocessing, batch, and QC status. Store each assay as its own named experiment; unequal sample sets are allowed. |
| Feature annotations | One row per feature ID, keyed to assay/platform. | Stable ID namespace/version, annotation source/date, duplicate mapping policy, and whether identifiers support pathway analysis. Do not infer biological labels from generic IDs. |
| Sample-to-participant map | One row per assay observation: experiment/assay name, assay column (`colname`), primary participant ID (`primary`). | Every assay column is intentionally mapped or documented as unmapped; all identifiers match exact object names; repeated specimens remain distinct sample columns even if they map to one participant. |

## MAE construction invariants

- Assay matrices are feature by assay-sample, not participant by feature.
- `colnames()` of every experiment must correspond to `sampleMap$colname`; `sampleMap$assay` must identify its experiment; `sampleMap$primary` must refer to the intended `colData` row name.
- Do not equate specimen/sample identifiers with participant IDs. Repeated biospecimens should have distinct assay column names and explicit mappings to the same primary ID where the design calls for this.
- Experiment sample counts may differ. Do not drop unmatched samples/participants silently. Report mapped and unmapped columns and any exclusions explicitly.
- Preserve original feature names and values where object APIs support them. Resolve missing/duplicate names only under a documented policy; record any changes in a separate annotation/manifest, not by silently rewriting scientific source values.
- Keep exposure codebook, feature annotations, provenance, and analysis-facing MAE separate. Ingestion never reads simulation truth; no truth file belongs in a real-cohort workflow.
- Use controlled storage and a disclosure-reviewed ID strategy before creating a derived MAE or report. Reports and plots can disclose small cells or unusual values even when IDs are absent.

## Current v0.1 boundary

`ingest_mae_rds(path)` checks that an RDS contains a valid MAE and returns it unchanged. `ingest_synthetic_csv(directory)` accepts only the documented synthetic directory and requires exact participant-set matching across its six files. It does not accept the templates as a generic manifest, validate exposure codebooks, infer arbitrary orientation, or harmonize cohorts. A study-specific CSV-to-MAE script must therefore be reviewed and tested before use; it is not supplied by the accepted ingestion module.
