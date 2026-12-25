# Mapping the Air We Breathe

**Spatial and spatiotemporal modelling of personal and campus-level PM₂.₅ exposure**

Vika Permata Joe · University of Toronto · STA465 Spatial Statistics · Fall 2026

What can personal air-quality measurements reveal about the environments we move through, and how well can statistical models predict air pollution at new times and locations?

This project combines independent field data collection with spatial statistics, predictive modelling and environmental interpretation. I collected personal measurements using an AirBeam sensor, then analysed a separate compiled campus dataset to compare spatial-only, spatiotemporal and ambient-adjusted prediction methods.

[Read the portfolio report](report/portfolio-report.md) · [Explore the R analysis](scripts/) · [Inspect the validation results](results/)

## At a glance

| Personal monitoring | Campus prediction |
|---|---|
| 54,196 valid measurements | 256,727 training observations |
| 20 sessions across 11 days | 15,937 test observations |
| 25.8 hours of represented monitoring | 8 models compared on common held-out-date observations |
| Spatial block cross-validation | Temporal block cross-validation |

## 1. Understanding personal exposure

I recorded measurements across familiar indoor, outdoor and transit environments. After cleaning sensor readings, I calculated duration-weighted summaries, compared observed concentrations against a fixed ambient reference station and modelled outdoor cell-level concentrations.

The personal time-weighted mean was **18.7 µg/m³**, versus **5.48 µg/m³** at the matched ambient reference station. The weighted median was 7.0 µg/m³. This describes my monitored activities, not a population-level or full-day exposure estimate.

![Duration-weighted distribution of personal PM2.5 concentrations](assets/figures/pm25_distribution.png)

For outdoor spatial prediction, I compared a non-spatial baseline, inverse distance weighting (IDW) and ordinary kriging using five-fold spatial block cross-validation.

| Model | RMSE (µg/m³) | MAE (µg/m³) |
|---|---:|---:|
| **IDW** | **2.29** | **1.53** |
| Ordinary kriging | 2.45 | 1.78 |
| Baseline | 3.49 | 3.17 |

## 2. Predicting campus PM₂.₅

Most campus test observations occurred on dates not present in training. I used held-out-date validation rather than random row splits to assess generalization across dates. Candidate models included spatial interpolation, generalized additive models (GAMs) and a Bayesian spatial SPDE model.

![Comparison of final campus models on held-out dates](assets/figures/campus_final_cv.png)

The **ambient complete-case GAM** had the lowest pooled validation RMSE (**4.99 µg/m³**, MAE 2.78) among all tested candidates. It incorporated matched ambient reference measurements and fell back to a space-time GAM when reference measurements were unavailable. The Bayesian SPDE model had the lowest pooled RMSE among models using only the supplied predictors (5.62 µg/m³).

These are cross-validation results, not hidden test-set scores. Refinements were assessed on the same validation folds that guided model development; the comparison is exploratory.

## Methods and tools

- **Data collection and preparation:** AirBeam, AirCasting, duration weighting, contextual annotation, coordinate projection, spatial aggregation
- **Spatial modelling:** IDW, empirical variograms, ordinary kriging, spatial block cross-validation
- **Spatiotemporal modelling:** GAMs, Bayesian Matérn SPDE using INLA, blocked validation, residual and sensitivity diagnostics
- **Tools:** R, tidyverse, sf, gstat, mgcv, RANN, INLA, fmesher, ggplot2, Quarto (original report)

## Repository guide

| Directory | Contents |
|---|---|
| [scripts/](scripts/) | Original analysis workflow with two privacy adaptations, plus a local final-submission helper and portfolio figure script |
| [report/](report/) | Privacy-edited technical portfolio report and original bibliography |
| [results/](results/) | Selected aggregate results from the original analysis |
| [assets/figures/](assets/figures/) | Reviewed original figures and one final-validation figure built from archived results |
| [data/](data/) | Instructions for restoring authorized local inputs; no raw data included |

## Running the analysis

This repository is designed to make the methods and results inspectable, while keeping personal GPS traces and course datasets private. Real-data reproduction requires the original authorized data, annotations and reference-station cache. See [data setup](data/README.md) and [script guide](scripts/README.md).

The original project was run in R. The archived results and original figures are preserved here; this reorganized, privacy-edited workflow has been statically reviewed but has not been rerun end-to-end. The final validation chart can be rebuilt from the included aggregate CSV with Python and Matplotlib.

The course report originally contained detailed personal routes, photographs, event timestamps and an appendix. This repository instead includes a condensed portfolio report. It is not a copy of the original full submission. The compiled course data, personal records, row-level predictions and raw reference files are deliberately excluded.

## Credits

Personal monitoring and analysis: **Vika Permata Joe**. The separate compiled campus dataset was supplied through STA465 at the University of Toronto. The supplementary Toronto Downtown ambient measurements were sourced via OpenAQ. See the [original bibliography](report/references.bib) for methodological and data-source references.

Academic project; code and results are shared for portfolio review only. Redistribution of underlying course data is not authorized by this repository.
