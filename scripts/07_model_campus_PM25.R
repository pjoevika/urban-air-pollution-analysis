library(tidyverse)
library(lubridate)
library(sf)
library(RANN)
library(gstat)
library(mgcv)

dir.create("outputs", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

# Selection defaults: do not use external data in the official model until
# the competition's external-data rules permit it. All candidates are evaluated.
allow_external <- FALSE
selection_metric <- "RMSE" # Change to MAE/RMSLE only if Kaggle requires it.
stopifnot(selection_metric %in% c("RMSE", "MAE", "RMSLE"))

cell_size <- 25
n_neighbours <- 12
set.seed(465)
train_raw <- readRDS("data/processed/campus_train_prepared.rds")
test_raw <- readRDS("data/processed/campus_test_prepared.rds")
stopifnot(!anyNA(train_raw$pm2_5), !anyDuplicated(train_raw$row_id),
          !anyDuplicated(test_raw$row_id))

# Only features available at prediction time are used.
# IDs, PM1, PM10, indoor, humidity, temperature and date-specific intercepts
# are not predictors. No separate personal data are appended because the
# overlap audit identified substantial re-use of the personal dataset.
make_features <- function(d) {
  d |> transmute(row_id, date, timestamp,
                 x = floor(easting / cell_size) * cell_size + cell_size/2,
                 y = floor(northing / cell_size) * cell_size + cell_size/2,
                 hour = floor(hour_decimal * 4)/4 + 0.125,
                 weekend, station_PM25,
                 across(any_of("pm2_5"))) |>
    mutate(x_km = x/1000 - 630, y_km = y/1000 - 4835)
}
campus_train_model <- make_features(train_raw)
campus_test_model <- make_features(test_raw)
stopifnot(all(is.finite(campus_train_model$x)),
          all(is.finite(campus_test_model$x)),
          all(is.finite(campus_train_model$hour)),
          all(is.finite(campus_test_model$hour)))

# Aggregate training data only. Sum-of-squared-error fitting on group means
# with count weights retains the relative contribution of raw observations.
# Validation is performed on original rows, NOT on aggregates.
aggregate_training <- function(d) {
  d |> group_by(date, x, y, x_km, y_km, hour, weekend, station_PM25) |>
    summarise(pm2_5 = mean(pm2_5), n_records = n(), .groups = "drop")
}
spatial_cells <- function(d) {
  d |> group_by(x, y) |>
    summarise(pm2_5 = mean(pm2_5), n_records = n(), .groups = "drop")
}
as_projected_sf <- function(d) {
  st_as_sf(d, coords = c("x", "y"), crs = 26917, remove = FALSE)
}

# --- Candidate spatial interpolators ----------------------------------------
# IDW: enforce the usual exact-location convention for distance zero.
predict_IDW <- function(cells, locations) {
  k <- min(n_neighbours, nrow(cells))
  nn <- RANN::nn2(as.matrix(select(cells, x, y)),
                  as.matrix(select(locations, x, y)), k = k)
  D <- nn$nn.dists
  Y <- matrix(cells$pm2_5[nn$nn.idx], nrow = nrow(locations), ncol = k)
  W <- 1/pmax(D, 1e-8)^2
  p <- rowSums(W * Y) / rowSums(W)
  exact <- D[, 1] < 1e-8
  p[exact] <- Y[exact, 1]
  p
}

# Ordinary kriging: fit empirical semivariogram on training cell means only.
# Compare spherical/exponential fits by weighted fitting SSE.
fit_variogram <- function(cells) {
  s <- as_projected_sf(cells)
  v <- var(cells$pm2_5)
  if (!is.finite(v) || v <= 0) stop("No spatial cell variance.")
  cutoff <- min(600, sqrt(diff(range(cells$x))^2 + diff(range(cells$y))^2)/2)
  emp <- gstat::variogram(pm2_5 ~ 1, s,
                         cutoff = cutoff, width = 50)
  emp <- emp[emp$np > 0 & is.finite(emp$gamma), ]
  if (nrow(emp) < 3) stop("Too few populated variogram bins.")
  candidates <- lapply(c("Sph", "Exp"), function(m) {
    q <- tryCatch(suppressWarnings(gstat::fit.variogram(
      emp, gstat::vgm(psill = .8 * v, model = m,
                      range = cutoff / 3, nugget = .2 * v), fit.method = 7)),
      error = function(e) NULL)
    if (is.null(q) || isTRUE(attr(q, "singular"))) return(NULL)
    st <- q[as.character(q$model) != "Nug", , drop = FALSE]
    loss <- attr(q, "SSErr")
    if (length(loss) != 1 || !is.finite(loss) ||
        any(!is.finite(q$psill)) || any(q$psill < 0) ||
        nrow(st) != 1 || !is.finite(st$range) ||
        st$range <= 0 || st$psill <= 0) return(NULL)
    list(model = q, loss = loss)
  })
  candidates <- Filter(Negate(is.null), candidates)
  if (length(candidates) == 0) stop("No nonsingular variogram fit.")
  chosen <- candidates[[which.min(vapply(candidates, function(a) a$loss,
                                          numeric(1)))]]
  list(model = chosen$model, empirical = emp, cutoff = cutoff)
}

predict_OK <- function(cells, locations, fit) {
  gstat::krige(pm2_5 ~ 1, as_projected_sf(cells),
               as_projected_sf(locations), model = fit$model,
               nmax = n_neighbours, debug.level = 0)$var1.pred
}

# --- Candidate additive spatial and temporal models ------------------------
# Gaussian identity-link GAMs estimate PM2.5 directly in ug/m^3.
# A smooth two-dimensional spatial surface plus hour-of-day and weekend
# terms is shared across all dates. The ambient model adds a linear
# contemporaneous station term and a missingness indicator.
fit_GAM <- function(agg, external = FALSE) {
  if (external) {
    station_median <- median(agg$station_PM25[is.finite(agg$station_PM25)])
    if (!is.finite(station_median)) stop("No reference data in training fold.")
    agg <- agg |>
      mutate(station_missing = as.integer(!is.finite(station_PM25)),
             ambient = if_else(station_missing == 1L,
                               station_median, station_PM25))
    form <- pm2_5 ~ s(x_km, y_km, bs = "tp", k = 80) +
      s(hour, bs = "cr", k = 8) + weekend + ambient + station_missing
  } else {
    station_median <- NA_real_
    form <- pm2_5 ~ s(x_km, y_km, bs = "tp", k = 80) +
      s(hour, bs = "cr", k = 8) + weekend
  }
  fit <- mgcv::bam(form, data = agg, weights = n_records,
                   family = gaussian(), method = "fREML",
                   discrete = TRUE, nthreads = 1)
  list(model = fit, external = external, station_median = station_median)
}
predict_GAM <- function(fit, d) {
  if (fit$external) {
    d <- d |> mutate(station_missing = as.integer(!is.finite(station_PM25)),
                      ambient = if_else(station_missing == 1L,
                                        fit$station_median, station_PM25))
  }
  as.numeric(predict(fit$model, newdata = d, type = "response"))
}

model_names <- c("Global mean", "Spatial IDW", "Ordinary kriging",
                 "Space-time GAM", "Ambient-adjusted GAM")
# Fit all candidates with graceful failure handling. Each prediction is
# evaluated at the original observation's grid and time-bin features.
fit_predict_candidates <- function(training, newdata, keep_fits = FALSE) {
  cells <- spatial_cells(training)
  agg <- aggregate_training(training)
  locations <- newdata |> distinct(x, y) |> mutate(location_index = row_number())
  idx <- match(paste(newdata$x, newdata$y), paste(locations$x, locations$y))
  fits <- list()
  status <- setNames(rep("OK", length(model_names)), model_names)
  preds <- setNames(vector("list", length(model_names)), model_names)
  safe <- function(name, expr) {
    tryCatch(expr, error = function(e) {
      status[name] <<- conditionMessage(e)
      rep(NA_real_, nrow(newdata))
    })
  }
  preds[["Global mean"]] <- rep(mean(training$pm2_5), nrow(newdata))
  preds[["Spatial IDW"]] <- safe("Spatial IDW",
                                 predict_IDW(cells, locations)[idx])
  preds[["Ordinary kriging"]] <- safe("Ordinary kriging", {
    v <- fit_variogram(cells)
    fits[["variogram"]] <- v
    predict_OK(cells, locations, v)[idx]
  })
  preds[["Space-time GAM"]] <- safe("Space-time GAM", {
    g <- fit_GAM(agg)
    fits[["gam"]] <- g
    predict_GAM(g, newdata)
  })
  preds[["Ambient-adjusted GAM"]] <- safe("Ambient-adjusted GAM", {
    a <- fit_GAM(agg, external = TRUE)
    fits[["ambient_gam"]] <- a
    predict_GAM(a, newdata)
  })
  for (m in model_names) {
    stopifnot(length(preds[[m]]) == nrow(newdata))
    preds[[m]][!is.finite(preds[[m]])] <- NA_real_
    # Concentration cannot be negative; clip consistently in CV and test.
    preds[[m]] <- pmax(0, preds[[m]])
    if (status[m] == "OK" && anyNA(preds[[m]]))
      status[m] <- "Incomplete predictions"
  }
  list(predictions = as_tibble(preds),
       status = tibble(model = model_names, status = unname(status)),
       n_training_aggregates = nrow(agg),
       n_spatial_cells = nrow(cells),
       fits = if (keep_fits) fits else NULL)
}

# --- 5-fold date-block cross-validation ------------------------------------
# All records from a given date are held out together, including any
# observations outside the test operating hours. Contiguous chronological
# blocks approximate temporal generalization; training uses remaining dates.
# Validation rows are restricted to the hour range observed in the test file.
# This is historical out-of-date validation, not a pure forward forecast.
test_min_hour <- floor(min(campus_test_model$hour))
test_max_hour <- floor(max(campus_test_model$hour))
dates <- sort(unique(campus_train_model$date))
k <- 5L
stopifnot(length(dates) >= k)
date_folds <- tibble(date = dates,
                     fold = as.integer(cut(seq_along(dates), breaks = k,
                                           labels = FALSE)))
campus_train_model <- campus_train_model |>
  left_join(date_folds, by = "date", relationship = "many-to-one")

cv_predictions <- vector("list", k)
fold_details <- vector("list", k)
fold_status <- vector("list", k)

for (f in seq_len(k)) {
  message("Campus date-fold ", f, " of ", k)
  training <- campus_train_model |> filter(fold != f)
  validation <- campus_train_model |>
    filter(fold == f, between(floor(hour), test_min_hour, test_max_hour))
  stopifnot(nrow(validation) > 0,
            length(intersect(training$date, validation$date)) == 0)
  ans <- fit_predict_candidates(training, validation)
  fold_details[[f]] <- tibble(
    fold = f, first_date = min(validation$date), last_date = max(validation$date),
    n_training_rows = nrow(training), n_test_rows = nrow(validation),
    n_training_aggregates = ans$n_training_aggregates,
    n_training_cells = ans$n_spatial_cells,
    n_validation_days = n_distinct(validation$date))
  fold_status[[f]] <- mutate(ans$status, fold = f)
  cv_predictions[[f]] <- bind_cols(
    validation |> transmute(row_id, date, fold, observed = pm2_5),
    ans$predictions)
}

campus_cv_folds <- bind_rows(fold_details)
campus_model_status <- bind_rows(fold_status)
campus_cv_predictions <- bind_rows(cv_predictions) |>
  pivot_longer(all_of(model_names), names_to = "model",
               values_to = "predicted")

metrics <- function(d) {
  d |> summarise(n_test = n(), n_predicted = sum(is.finite(predicted)),
                  RMSE = if (any(is.finite(predicted)))
                    sqrt(mean((predicted-observed)^2, na.rm = TRUE)) else NA_real_,
                  MAE = if (any(is.finite(predicted)))
                    mean(abs(predicted-observed), na.rm = TRUE) else NA_real_,
                  RMSLE = if (any(is.finite(predicted)))
                    sqrt(mean((log1p(predicted)-log1p(observed))^2,
                              na.rm = TRUE)) else NA_real_,
                  bias = if (any(is.finite(predicted)))
                    mean(predicted-observed, na.rm = TRUE) else NA_real_,
                  .groups = "drop") |>
    mutate(coverage_pct = 100*n_predicted/n_test)
}
campus_cv_daily <- campus_cv_predictions |>
  group_by(model, date) |> metrics()
campus_cv_metrics <- campus_cv_predictions |>
  group_by(model) |> metrics() |>
  left_join(campus_cv_daily |> group_by(model) |>
    summarise(mean_daily_RMSE = mean(RMSE, na.rm = TRUE),
              .groups = "drop"), by = "model") |>
  mutate(external_data = model == "Ambient-adjusted GAM") |>
  arrange(desc(coverage_pct), .data[[selection_metric]])

print(campus_cv_folds, width = Inf)
print(campus_model_status, n = Inf)
print(campus_cv_metrics, width = Inf)
write_csv(campus_cv_folds, "outputs/campus_cv_folds.csv")
write_csv(campus_model_status, "outputs/campus_model_status.csv")
write_csv(campus_cv_metrics, "outputs/campus_cv_metrics.csv")
write_csv(campus_cv_daily, "outputs/campus_cv_daily.csv")
saveRDS(campus_cv_predictions, "data/processed/campus_cv_predictions.rds")

eligible <- campus_cv_metrics |>
  filter(coverage_pct == 100, is.finite(.data[[selection_metric]]))
stopifnot(any(!eligible$external_data))
best_without_external <- eligible |> filter(!external_data) |> slice(1) |> pull(model)
best_with_external_allowed <- eligible |> slice(1) |> pull(model)

# --- Refit candidates using ALL training dates -----------------------------
# Save all candidate test predictions, so the final decision can be made from
# the competition metric/rules without rerunning the expensive CV.
message("Refitting candidate models on all training dates...")
final <- fit_predict_candidates(campus_train_model, campus_test_model, keep_fits = TRUE)
campus_final_status <- final$status
print(campus_final_status, n = Inf)
candidate_predictions <- bind_cols(
  campus_test_model |> select(row_id, date, timestamp, x, y),
  final$predictions) |> arrange(row_id)

# Full CV coverage AND complete final test prediction coverage are required.
valid_final <- model_names[vapply(model_names,
  function(m) all(is.finite(candidate_predictions[[m]])), logical(1))]
eligible_final <- eligible |> filter(model %in% valid_final)
stopifnot(any(!eligible_final$external_data))
best_without_external <- eligible_final |> filter(!external_data) |> slice(1) |> pull(model)
best_with_external_allowed <- eligible_final |> slice(1) |> pull(model)
selected_model <- if (allow_external) best_with_external_allowed else best_without_external

campus_model_selection <- tibble(
  metric = selection_metric,
  best_without_external = best_without_external,
  best_if_external_allowed = best_with_external_allowed,
  external_allowed = allow_external,
  selected_model = selected_model
)
campus_test_predictions <- candidate_predictions |>
  transmute(row_id, pm2_5 = .data[[selected_model]])
stopifnot(nrow(campus_test_predictions) == nrow(test_raw),
          identical(campus_test_predictions$row_id, sort(test_raw$row_id)),
          all(is.finite(campus_test_predictions$pm2_5)),
          all(campus_test_predictions$pm2_5 >= 0))

# These are candidate predictions, NOT an assertion about Kaggle's specific
# submission column names. Use the sample submission to establish that format.
write_csv(candidate_predictions, "outputs/campus_candidate_predictions.csv")
write_csv(campus_test_predictions, "outputs/campus_selected_predictions.csv")
write_csv(campus_model_selection, "outputs/campus_model_selection.csv")
write_csv(campus_final_status, "outputs/campus_final_status.csv")
saveRDS(final$fits, "data/processed/campus_final_fits.rds")

campus_prediction_summary <- campus_test_predictions |>
  summarise(n = n(), minimum = min(pm2_5), mean = mean(pm2_5),
            median = median(pm2_5), maximum = max(pm2_5))
print(campus_model_selection, width = Inf)
print(campus_prediction_summary, width = Inf)

# Report-ready output: model coefficients, variogram, evaluation and predictions.
if (!is.null(final$fits$gam)) {
  writeLines(capture.output(summary(final$fits$gam$model)),
             "outputs/campus_GAM_summary.txt")
}
if (!is.null(final$fits$ambient_gam)) {
  writeLines(capture.output(summary(final$fits$ambient_gam$model)),
             "outputs/campus_ambient_GAM_summary.txt")
}
campus_variogram_summary <- tibble()
if (!is.null(final$fits$variogram)) {
  campus_variogram_summary <- as_tibble(final$fits$variogram$model) |>
    select(model, psill, range)
  print(campus_variogram_summary)
  write_csv(campus_variogram_summary, "outputs/campus_variogram_summary.csv")
  vp <- plot(final$fits$variogram$empirical, final$fits$variogram$model,
             xlab = "Distance (m)", ylab = "Semivariance", main = "")
  png("figures/campus_variogram.png", width = 1800, height = 1200,
      res = 300, bg = "white")
  print(vp)
  dev.off()
}

# Plot metrics, with an explicit external-data distinction.
theme_report <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")
p_campus_cv <- campus_cv_metrics |>
  filter(coverage_pct == 100) |>
  ggplot(aes(x = reorder(model, RMSE), y = RMSE, fill = external_data)) +
  geom_col(width = .65) + coord_flip() +
  scale_fill_manual(values = c("FALSE" = "#187D82", "TRUE" = "#D78B35"),
                    labels = c("FALSE" = "Provided predictors only",
                               "TRUE" = "External ambient covariate"),
                    name = NULL) +
  labs(x = NULL, y = expression("Held-out-date RMSE"~(mu*g/m^3))) +
  theme_report

p_campus_cv_daily <- campus_cv_daily |>
  filter(coverage_pct == 100, model %in% unique(c("Global mean",
                       best_without_external, "Ambient-adjusted GAM"))) |>
  ggplot(aes(date, RMSE, colour = model)) +
  geom_point(size = 1.9) +
  scale_x_date(date_breaks = "1 week", date_labels = "%b %d") +
  labs(x = NULL, y = expression("Daily RMSE"~(mu*g/m^3)), colour = NULL) +
  theme_report + theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Plot the prediction points on each observed test date, not a citywide surface.
p_campus_test_prediction <- candidate_predictions |>
  group_by(date, x, y) |>
  summarise(predicted = mean(.data[[selected_model]]), .groups = "drop") |>
  ggplot(aes(x, y, colour = predicted)) +
  geom_point(size = 1.5) + coord_equal() +
  facet_wrap(~date, ncol = 3) +
  scale_colour_viridis_c(option = "plasma",
                         name = expression("PM"[2.5]~(mu*g/m^3))) +
  labs(x = NULL, y = NULL, subtitle = selected_model) +
  theme_report + theme(axis.text = element_blank(), axis.ticks = element_blank())

ggsave("figures/campus_model_comparison.png", p_campus_cv,
       width = 8, height = 4.5, dpi = 300, bg = "white")
ggsave("figures/campus_daily_validation.png", p_campus_cv_daily,
       width = 8, height = 4.5, dpi = 300, bg = "white")
ggsave("figures/campus_test_predictions.png", p_campus_test_prediction,
       width = 8, height = 10, dpi = 300, bg = "white")
