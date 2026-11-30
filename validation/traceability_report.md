# Validation and traceability report

Generated report: `reports/tidyexposomics_scientific_cookbook_v1/index.html`.
Run3 PNG figures copied: 28; run3 CSV tables copied: 44.
Exported functions indexed: 52.
Local HTML references checked: 277; missing at build: 0.

## Data and analysis integrity

Figure and run3 result-table assets were copied from `reports/tidyexposomics_full_showcase_run3/`; no analysis was refit and no source dataset or RDS was written. The separate derived association CSV was extracted from the saved run3 result-summary RDS by a base-R helper.
The original simulation code and separate `simulation_truth.csv` were inspected. Truth was used only for the post hoc recovery table; no truth variable was included in fitting, selection or tuning.
The exposure–health coefficient summary was recovered from the existing run3 extraction RDS without refitting. The report labels confidence limits as normal approximations; no direct exposure-to-inflammation truth metric was specified.
The Spearman correlation output is threshold-filtered and therefore cannot support a complete false-negative count.
MOFA training was labeled trained, but formal convergence was not verified; six features per view is insufficient for strong biological interpretation.
DIABLO CV errors equal the majority baseline; the negative classification result is retained.

## Validation limits

The builder validates expected artifact counts and local file references; a separate static audit also checked internal HTML anchors. No browser executable or browser automation package was available for interaction/screenshot testing. Exported figures were preserved in the run3 dimensions and supplied as PNG/PDF.
Ground-truth testing is limited to exported tests and thresholds. Null features have no planted direct edge but can show indirect association through shared covariates.

## Changed files

This report directory contains the builder, HTML report, CSV dictionaries/maps, copied run3 figures and tables, and validation files. No files outside this directory were modified by the cookbook build.


Verified SHA-256 equality for 99 copied run3 assets and unchanged hashes for 10 source inputs/builder files during this build. The source MAE was hashed as bytes but not deserialized or modified.
