# Analysis workflow

## Original workflow (R)

Run from the repository root, with authorized local inputs restored as described in [data/README.md](../data/README.md). Use a recent R version compatible with the native pipe, plus packages tidyverse, lubridate, sf, ggspatial, gstat, RANN, mgcv and scales. Bayesian SPDE refinement additionally requires INLA and fmesher, installed via their appropriate package repositories.

| Script | Responsibility |
|---|---|
| 01_prepare_personal_data.R | Import sensor exports, validate annotations, compute duration weights |
| 02_eda_personal.R | Personal exposure summaries and event analysis |
| 03_personal_spatial.R | Descriptive spatial analysis and maps |
| 04_compare_reference_station.R | Match personal readings to reference-station data |
| 05_model_personal_exposure.R | Spatial-block CV, baseline/IDW/kriging and local interpolation |
| 06_prepare_campus_data.R | Prepare training/test rows and assess support and external covariates |
| 07_model_campus_PM25.R | Initial campus model comparison |
| 08_model_diagnostics.R | Validation diagnostics and sensitivity analyses |
| 09_refine_campus_models.R | Refined GAMs and optional Bayesian SPDE, on common validation folds |
| 10_make_submission.R | Added local helper for original final ambient-model submission |
| plot_public_results.py | Added figure script using archived aggregate metrics only |

Run scripts in numbered order, for example `Rscript scripts/01_prepare_personal_data.R`, then continue through 09. Some fits are computationally intensive. Scripts 04 and 06 can attempt network downloads of supplementary reference measurements if the cache is missing.

Scripts 07 and 09 retain the original conservative setting `allow_external <- FALSE` for automatic final model selection, while still evaluating available reference-based candidates. If course rules permit external data, the final submission used the ambient complete-case GAM rather than the conservative default; run `ALLOW_EXTERNAL=true Rscript scripts/10_make_submission.R` after 09 to recreate the final output locally. Do not run this step for a task that disallows external measurements.

The archive contains seven byte-identical original analysis scripts (03–09). Two scripts were adapted to remove private literal identifiers: script 01 now reads a private session manifest and script 02 reads optional private event windows. The statistical methods were not replaced. Script 10 is a new convenience helper, not part of the original submission workflow. Scripts 01–10 were not rerun in this packaging environment; R and private inputs are required.

## Portfolio chart (Python)

From the repository root, with Python 3 and Matplotlib:

```bash
python scripts/plot_public_results.py
```

The script reads only the archived aggregate CV table and generates the final campus comparison chart in `assets/figures/`.
