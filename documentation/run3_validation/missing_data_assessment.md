# Missing-data and sample-overlap assessment

## Assay missingness

Each experiment contains 1,000 assay columns mapped to 1,000 participant IDs. Missingness summaries below describe the analysis-facing source MAE; no values were imputed or removed for these summaries.

```
              experiment n_features n_assay_columns n_missing_cells
 environmental_exposures         40            1000             400
         immune_features         30            1000             600
    metabolomic_features        100            1000            5000
 transcriptomic_features        200            1000            6000
 pct_missing_cells n_features_with_missing n_participants_with_missing
                 1                      40                         327
                 2                      30                         439
                 5                     100                         994
                 3                     200                         999
 participant_missing_median_pct participant_missing_iqr_pct
                              0                    2.500000
                              0                    3.333333
                              5                    3.000000
                              3                    2.000000
 participant_missing_max_pct feature_missing_median_pct feature_missing_iqr_pct
                    10.00000                       0.90                   0.525
                    16.66667                       2.05                   0.600
                    12.00000                       5.00                   1.000
                     6.50000                       3.00                   0.800
 feature_missing_max_pct
                     1.7
                     3.2
                     6.7
                     4.5
```

Feature-level details are in `../results/assay_feature_missingness.csv`; participant-level percentages are in `../results/participant_missingness_by_assay.csv`. Sample metadata missingness is in `../results/sample_metadata_missingness.csv`.

## Participant overlap

Pairwise intersections use primary IDs from the MAE sampleMap, not assay counts. All four assays contain the same 1,000 IDs; the all-experiment intersection is 1,000. See `../results/sample_overlap.csv` for intersections and shared IDs.

## Why the run1 package-analysis view retained 502

Of 1,000, 958 were complete on four selected exposures, age/sex/BMI/smoking, and two phenotypes. Requiring complete data on the 18 selected molecular features reduced that set to 502 . The 18-feature step is the major reduction. No imputation was applied to these model runs.

The exact stages are in `../results/analysis_sample_selection.csv`; retained/excluded demographic summaries are in `../results/included_excluded_composition.csv`. These composition comparisons are descriptive, not tests of selection bias.

## Analysis-specific sample requirements

- Cohort structure and assay missingness: all 1,000 mapped participants.
- Run1-style covariate-adjusted tidyexposomics examples: 502 complete cases under the listed exposures, covariates, outcomes, and 18-feature panel.
- Run2 DIABLO: 526 complete cases for its fixed 18-feature panel plus asthma label.

## Interpretation

Complete-case selection is analysis-specific and can change the target population. Report the analytic N and missingness mechanism for each real-cohort model; consider multiple imputation or models that use available observations only when their assumptions and data types support them. Do not choose one missing-data strategy for every assay.
