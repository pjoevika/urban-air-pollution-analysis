# Archived aggregate results

The CSVs in this directory are selected outputs of the original project. The personal and campus summary tables consolidate counts and reported summary statistics. All other CSV files are unchanged copies of aggregate outputs from the original analysis.

- `personal_spatial_cv_metrics.csv`: cell-level spatial block CV metrics, not individual predictions.
- `personal_outdoor_model_summary.csv`, `personal_prediction_summary.csv`, `personal_fold_robustness.csv`: outdoor modelling and fold summaries.
- `reference_comparison_summary.csv`: aggregate matched personal and ambient station comparison.
- `campus_refinement_metrics.csv`: final common held-out-date validation metrics for eight models.
- `campus_date_overlap.csv`, `campus_test_spatial_support.csv`, `campus_target_summary.csv`: aggregate dataset diagnostics.

Concentration errors are in micrograms per cubic metre (µg/m³), except RMSLE, which is dimensionless. No test-set ground truth, Kaggle score, coordinates, session timestamps or row-level predictions are included. The reported errors are cross-validation metrics, not independent test results.
