# DIABLO validation report

## Design

Outcome: `health_asthma`. Complete-case N: 526
The class counts and prevalence are in `../results/DIABLO_class_distribution.csv`.

The panel was fixed by feature identifiers before validation (first six listed features in each of immune, metabolomics, and transcriptomics). `keepX=3` per block/component and `ncomp=2` were specified in advance; there was no hyperparameter tuning. Each outer training fold learned scaling and supervised sparse loadings; held-out observations were only passed to predict(). Outer folds were stratified by class, five folds, two repeats, seed 9042026. No simulation truth was read.

## Performance and baseline

 n_participants n_predictions repeats folds majority_class
            526          1052       2     5          FALSE
 minority_class_prevalence overall_error balanced_error majority_baseline_error
                 0.1140684     0.1140684            0.5               0.1140684
 majority_baseline_balanced_error
                              0.5

Per-class errors:

 class n_predictions error_rate
 FALSE           932          0
  TRUE           120          1

The always-majority classifier is the baseline. Compare overall and balanced errors and the per-class errors; under imbalance, overall error can mask failure to identify the minority class. Predictions, errors, and selection frequencies are saved in the DIABLO result CSVs.

## Leakage and limitations

The panel is selected by fixed identifiers, not by full-cohort variance or outcome. Scaling and the supervised feature selection are fitted inside each training fold. The full-data fit is only for descriptive loadings and the in-sample score figure; it does not contribute to the cross-validation estimate. The model parameters are fixed rather than tuned, so this validates one pre-specified configuration, not a search over configurations.

This is a synthetic, imbalanced outcome with generic features. Repeated five-fold CV is internal validation; it does not establish external predictive performance. Reported classification is not a biomarker finding.
