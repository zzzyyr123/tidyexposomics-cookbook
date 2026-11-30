# Synthetic exposomics cohort generator v0.1

This module generates a fully artificial, reproducible cohort for workbench development. It is intended for testing ingestion, data landscape summaries, QC, preprocessing, statistical workflows, and multi-omics integration. It contains no participant records and does not access real cohort data.

## Cohort and outputs

`generate_synthetic_cohort(seed)` returns a `MultiAssayExperiment`, sample metadata, four feature-by-participant assay matrices, a separate truth object, and the seed. The default is 1,000 participants (`SYN0001`–`SYN1000`), 10 covariates, 40 environmental exposure features, 30 immune features, 100 metabolomic features, 200 transcriptomic features, and 5 health phenotypes. All assays initially share the same participant IDs. The MAE experiments are named `environmental_exposures`, `immune_features`, `metabolomic_features`, and `transcriptomic_features`.

The sample metadata holds the ten covariates, technical batch, and five phenotypes. Covariates are age, sex, BMI, smoking, alcohol use, education score, physical activity, diet quality, region, and deprivation index. Phenotypes are inflammation score, asthma, metabolic risk, liver enzyme, and infection risk. The `diet_quality` covariate contains ten intentionally missing values.

The demo script is `scripts/generate_synthetic_cohort.R`. It writes analysis-facing CSVs and an RDS MAE to `data/synthetic_v0.1/analysis/`. The ground-truth CSV is written separately to `data/synthetic_v0.1/truth/simulation_truth.csv`. The exporter refuses to overwrite existing output files. Ground truth is returned separately by the generator and is not embedded in the MAE, its metadata, or any analysis-facing CSV.

## Data-generating structure

The model uses shared latent exposure drivers for four clusters: air pollution, metals, pesticides, and consumer chemicals. Eight features per cluster share its latent driver; selected measurements receive a lognormal transformation. Eight additional null exposures have no planted direct feature-to-feature edge. Covariates influence exposure cluster drivers and therefore can confound exposure–outcome associations.

Numeric immune, metabolomic, and transcriptomic features include age, sex, BMI, and/or smoking terms plus random residual variation. A documented table in the truth output records the planted feature-to-feature edges and their directions and coefficients. It includes positive and negative exposure-to-immune links, a limited set of exposure-to-metabolite and exposure-to-transcript links, selected immune-to-metabolite/transcript links, metabolite-to-transcript links, and molecular/exposure links to health phenotypes. Coefficients for selected transformed molecular features act on the latent scale before the feature’s skew transformation.

Batch is assigned independently with three levels. Batch B adds 0.35 and batch C adds -0.30 to selected measured immune, metabolomic, and transcriptomic features; it does not enter phenotype equations. One labeled measurement outlier is injected in each assay. Assay missingness is exact-rate MCAR at 1% for exposures, 2% for immune features, 5% for metabolites, and 3% for transcripts. The seed-controlled masks preserve the injected outlier cells. `diet_quality` has a separate 1% MCAR mask.

## Truth separation and reproducibility

`cohort$truth` contains feature definitions, planted relationships, null-feature flags, mechanism records, assumptions, and the seed. It is not part of `cohort$mae`; analysis code should receive the MAE or analysis CSVs only. The demo physically separates the truth CSV from the analysis directory. Repeated calls with the same seed produce identical generated data and truth records. The generator restores the caller’s random-number state when it returns.

The seed makes results reproducible within the recorded R/RNG environment. Different R versions or changes to R’s random-number implementation may produce different values even with the same seed.

## Assumptions and limitations

- This is a cross-sectional teaching and software-validation dataset, not a population model or biological claim.
- Coefficients are illustrative; they do not represent estimated effects or calibrated exposure distributions.
- Correlated features and shared covariate terms intentionally create confounding and indirect associations. “Null” means no planted direct feature-to-feature coefficient, not guaranteed zero marginal association.
- Assay values are continuous synthetic measurements; count-generation, censoring/LOD, repeated visits, family structure, and site-specific sampling are not modeled.
- All assays have a common participant set in v0.1. The MAE sample map is one-to-one for each assay.
- The truth file documents planted structure for simulation evaluation and must not be supplied to analysis functions.
