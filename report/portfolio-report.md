# Spatial and Spatiotemporal Modelling of Personal and Campus-Level PM₂.₅ Exposure

**Vika Permata Joe | STA465 Spatial Statistics | University of Toronto | Fall 2026**

*Privacy-edited portfolio companion to the original Quarto final report. The methods, data summaries and results below are based on the original analysis; sensitive field observations, maps, photographs, and the original appendix are omitted.*

## Abstract

This project investigates how particulate matter concentrations vary across personally monitored environments and whether spatial and temporal models can generalize to campus observations collected on unseen dates. Personal AirBeam monitoring yielded 54,196 valid observations across 20 sessions, representing 25.8 hours. A duration-weighted mean of 18.7 µg/m³ exceeded the matched fixed-station ambient mean of 5.48 µg/m³. In outdoor spatial block validation, inverse distance weighting achieved RMSE of 2.29 µg/m³, outperforming ordinary kriging and a non-spatial baseline. Separately, eight candidate models were compared for campus prediction on 195,020 common held-out-date validation observations. An ambient complete-case GAM achieved the best pooled RMSE of 4.99 µg/m³. Results highlight the importance of the measurement context, sampling design, and validation strategy when choosing environmental prediction models.

## 1. Motivation and objectives

An air-quality reading is a product of where, when, and under what conditions the measurement was taken. A fixed monitoring station provides valuable ambient information, but cannot capture all the microenvironments encountered during personal activities.

The project has two complementary objectives:

1. **Personal exposure:** describe the distribution of monitored concentrations, examine differences across recorded microenvironments, compare measurements with a fixed ambient station, and evaluate outdoor spatial interpolation.
2. **Campus prediction:** evaluate models for predicting PM₂.₅ using geographic and temporal information, with and without a supplemental ambient reference measurement.

The objectives concern measured concentration rather than inhaled dose, and predictive relationships rather than causal effects.

## 2. Data sources and preprocessing

| Source | Scope | Role |
|---|---|---|
| Personal AirBeam recordings | 20 sessions on 11 sampling days | Field measurement and personal exposure analysis |
| Compiled course campus dataset | 256,727 training rows; 15,937 test rows | Spatial–temporal prediction |
| OpenAQ Toronto Downtown station | Time-aligned ambient PM₂.₅ | Personal comparison and supplemental campus predictor |

Personal concentration records were imported, checked for missing or invalid values, aligned with non-overlapping field annotations and projected from WGS84 to NAD83 / UTM Zone 17N (EPSG:26917). Of 54,278 original observations, 54,196 were retained. Unresolved or conflicting indoor–outdoor labels were kept as unknown rather than forced into a category.

### Duration weighting

With nominal one- and five-second recording intervals, simple pooled averages could overrepresent higher-frequency sessions. For reading i, the weight was the time to the next observation, capped at the nominal within-session interval. The final reading in each session received zero duration. The duration-weighted mean is the sum of concentration times weight divided by the sum of weights. Weighted quantiles and comparisons across environments used these same durations.

For spatial analysis, unreliable indoor and underground GPS records were excluded from the outdoor predictive task, while valid concentration measurements remained informative in the temporal analysis.

## 3. Personal exposure results

| Statistic | PM₂.₅ (µg/m³) |
|---|---:|
| Unweighted mean | 14.9 |
| Unweighted median | 5.2 |
| Duration-weighted mean | 18.7 |
| Duration-weighted median | 7.0 |
| Weighted interquartile range | 3–24 |
| Weighted 95th percentile | 71.6 |
| Maximum observed | 340 |

![Exposure distribution](../assets/figures/pm25_distribution.png)

The right-skewed distribution indicates that elevated readings contributed substantially to the mean. Classified indoor environments represented 46.6% of recorded duration, outdoor environments 10.6%, and unknown environments 42.8%. Weighted means were 25.4 µg/m³ indoors and 4.68 µg/m³ outdoors. These differences are descriptive; the sampling design does not isolate an indoor or outdoor causal effect.

![Microenvironment comparison: weighted means, medians and interquartile ranges](../assets/figures/microenvironment_comparison.png)

The subway-station category showed particularly elevated concentrations (weighted mean 54.7 µg/m³), but represented only eight minutes of monitoring. Residential observations also included elevated readings. Unequal durations, instrument placement and unmeasured environmental covariates constrain interpretation.

### Comparison with ambient concentrations

Personal time-weighted concentrations were compared against hourly Toronto Downtown reference measurements. Across 43 matched session-hours (40 distinct reference hours), about 25.85 hours of represented personal measurements were matched. The duration-weighted personal mean was 18.74 µg/m³ and the reference mean 5.48 µg/m³, a ratio of approximately 3.42. This is a within-study comparison, not a general ratio of personal to ambient exposure.

### Outdoor spatial modelling

Outdoor measurements with valid coordinates and positive durations were grouped into 129 occupied 100 m cells using duration-weighted means. The models were:

- Non-spatial baseline: mean of the training cells.
- IDW: inverse squared distance, using up to 12 nearby training cells.
- Ordinary kriging: fitted spherical or exponential empirical variogram, with model choice based on fit.

Five-fold spatial cross-validation grouped cells into 500 m blocks, applied a further 100 m spatial buffer around validation cells, and refit variograms within each training fold. Every held-out cell contributed equally.

| Method | RMSE | MAE | Bias |
|---|---:|---:|---:|
| IDW | 2.291 | 1.533 | 0.181 |
| Ordinary kriging | 2.449 | 1.785 | 0.382 |
| Baseline | 3.493 | 3.174 | 0.023 |

All models achieved complete validation coverage. Error values are in µg/m³; positive bias denotes overprediction.

![Observed versus predicted concentrations in spatial block validation](../assets/figures/personal_spatial_cv.png)

IDW was selected for local interpolation. Prediction was limited to 398 grid cells within 150 m of sampled outdoor locations. The prediction map is not shared here because it could reveal personal travel routes. The weakly identified covariance structure and irregular route-based sampling limit the interpretation of a continuous pollution surface.

## 4. Campus-level prediction

### Generalization question

The test set contained 10 dates, nine absent from training. 94.04% of the test rows occurred on unseen dates, while 98.29% were within 10 m of a pooled training location. The main challenge was therefore generalization across dates, not large-distance spatial extrapolation.

The training data were represented in 25 m spatial cells with 15-minute time bins and a weekend indicator. Variables unavailable at test time were excluded from the primary models. The analysis used count-weighted aggregated observations to fit additive models and evaluated predictions at original observation level.

### Candidate models

The comparison included:

- Global mean, spatial IDW and ordinary kriging as benchmarks.
- Space-time GAM with nonlinear spatial and time-of-day smooths, plus weekend indicator.
- Ambient-adjusted GAM with hourly station PM₂.₅ and a missing-value indicator.
- Hour-interaction GAM allowing spatially varying temporal patterns.
- Bayesian SPDE model with a Matérn spatial field and sampling-date effects.
- Ambient complete-case GAM fitted on available reference measurements, with space-time GAM fallback for missing reference observations.

### Validation design

The 28 training dates were partitioned into five consecutive date blocks. All observations from validation dates were withheld during fitting. Validation was restricted to operating hours represented in the campus test data. Model assessment included RMSE, MAE, RMSLE, bias and mean daily RMSE. In the first four folds, later dates could appear in training; this assesses held-out-date generalization rather than strict forward forecasting.

### Final validation comparison

| Model | RMSE | MAE | RMSLE |
|---|---:|---:|---:|
| Ambient complete-case GAM* | **4.990** | **2.778** | **0.610** |
| Ambient-adjusted GAM* | 5.095 | 2.830 | 0.630 |
| Bayesian SPDE | 5.618 | 3.780 | 0.756 |
| Space-time GAM | 5.665 | 3.562 | 0.725 |
| Hour-interaction GAM | 5.687 | 3.580 | 0.733 |
| Global mean | 5.760 | 3.966 | 0.785 |
| Ordinary kriging | 6.108 | 3.717 | 0.730 |
| Spatial IDW | 6.109 | 3.723 | 0.731 |

*Models marked with an asterisk use external ambient measurements. All candidates predict the same 195,020 validation observations. RMSE and MAE are in µg/m³; RMSLE is dimensionless.*

![Final eight-model held-out-date comparison](../assets/figures/campus_final_cv.png)

The ambient complete-case model achieved the lowest pooled RMSE, equivalent to MSE of approximately 24.90 (µg/m³)², and full prediction coverage. It was selected for the course's final submission, which allowed external public data as documented in the original report. The original submission predictions match the archived ambient complete-case candidate for all 15,937 test IDs. The automatic source script defaults to *not* using external data; the included opt-in helper documents the original final choice.

The best model by pooled RMSE without supplementary data was Bayesian SPDE; the space-time GAM had lower MAE and mean daily RMSE. Hence predictor availability and the metric determine the tradeoff.

### Diagnostics and uncertainty

High-concentration observations contributed disproportionately to squared error. The original Bayesian SPDE fit had a posterior mean spatial range of about 134 m (95% credible interval 107–166 m), with date-level variability exceeding the marginal spatial standard deviation. These estimates depend on the mesh, prior, Gaussian likelihood and aggregation assumptions. Refinement reused the original validation folds; its ranking is not independent confirmation. The test dataset contained no concentration labels, so test accuracy is not claimed.

## 5. Discussion and limitations

Both tasks demonstrate why the measurement process matters. Outdoor geographic proximity was useful within the monitored sampling support. For campus prediction, location alone did not capture substantial variation across dates; contemporaneous ambient measurements improved held-out-date performance. The statistical challenge was not simply choosing the most complex model, but identifying the relevant source of variation and designing an informative validation scheme.

The personal data were collected purposively across only 11 days and cannot represent entire days, other individuals, or all environments. Unknown environmental classifications and uneven monitoring durations limit comparisons. The optical sensor was not independently calibrated, and humidity, placement and particle composition may influence measurements. Indoor and underground GPS accuracy is also uncertain. A single reference station is not representative of every place. Aggregation may obscure peaks, and some residual spatial dependence remains. Balanced repeated monitoring, richer contextual measurements, independent validation and uncertainty calibration would strengthen both analyses.

## 6. Conclusion

By collecting my own field data and working through two related prediction tasks, I learned to connect statistical decisions with the conditions under which data are generated. Model selection requires more than comparing errors: it requires understanding spatial support, temporal generalization, contextual uncertainty and the limits of what a dataset can establish.

## Further materials

- [Original R analysis scripts](../scripts/)
- [Archived aggregate validation results](../results/)
- [Original bibliography](references.bib)
- [Main project overview](../README.md)
