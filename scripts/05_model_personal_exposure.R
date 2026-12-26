library(tidyverse)
library(sf)
library(gstat)

dir.create("outputs", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

# Settings fixed before validation (metres, EPSG:26917).
cell_size <- 100
block_size <- 500
buffer_size <- 100
n_neighbours <- 12
set.seed(465)

# 1. Restrict to labelled outdoor measurements with usable GPS and duration.
personal <- readRDS("data/processed/personal_clean.rds")
outdoor <- personal |>
  filter(indoor_outdoor == "Outdoor", gps_valid,
         is.finite(latitude), is.finite(longitude),
         is.finite(PM25), PM25 >= 0,
         is.finite(duration_sec), duration_sec > 0) |>
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326, remove = FALSE) |>
  st_transform(26917)

stopifnot(nrow(outdoor) > 0)
xy <- st_coordinates(outdoor)
outdoor <- outdoor |>
  mutate(easting = xy[, 1], northing = xy[, 2])

# One unique location per grid cell, aggregating across sampled periods.
# The prediction target is the observed-period, duration-weighted cell mean.
# A cell is one evaluation unit, regardless of its number of raw readings.
cell_df <- outdoor |>
  st_drop_geometry() |>
  mutate(x = floor(easting / cell_size) * cell_size + cell_size / 2,
         y = floor(northing / cell_size) * cell_size + cell_size / 2) |>
  group_by(x, y) |>
  summarise(PM25 = weighted.mean(PM25, duration_sec),
            n_observations = n(),
            monitored_seconds = sum(duration_sec),
            n_sessions = n_distinct(session_id),
            .groups = "drop") |>
  arrange(x, y) |>
  mutate(cell_id = row_number(),
         block_id = paste(floor(x / block_size), floor(y / block_size), sep = "_"))

cells <- st_as_sf(cell_df, coords = c("x", "y"), crs = 26917,
                  remove = FALSE)
n_blocks <- n_distinct(cells$block_id)
if (nrow(cells) < 20 || n_blocks < 3) {
  stop("Too few outdoor cells/blocks for reliable spatial cross-validation.")
}

outdoor_model_summary <- tibble(
  n_observations = nrow(outdoor),
  n_sessions = n_distinct(outdoor$session_id),
  monitored_hours = sum(outdoor$duration_sec) / 3600,
  n_cells_100m = nrow(cells),
  n_blocks_500m = n_blocks,
  min_cell_mean = min(cells$PM25),
  median_cell_mean = median(cells$PM25),
  max_cell_mean = max(cells$PM25)
)
print(outdoor_model_summary, width = Inf)

# 2. Spatial blocked CV, with an additional 100 m exclusion buffer.
# A block is assigned entirely to one fold. Nearby training cells are
# removed for each fold. All three models receive the same split.
k <- min(5L, n_blocks)
blocks <- cell_df |> count(block_id, name = "n_cells") |>
  mutate(tie_break = runif(n())) |>
  arrange(desc(n_cells), tie_break)
loads <- rep(0L, k)
blocks$fold <- NA_integer_
for (i in seq_len(nrow(blocks))) {
  f <- which.min(loads)
  blocks$fold[i] <- f
  loads[f] <- loads[f] + blocks$n_cells[i]
}
cells <- cells |> left_join(select(blocks, block_id, fold), by = "block_id")
stopifnot(!anyNA(cells$fold))

# 3. Fit a residual-free stationary isotropic variogram to training cells.
# Compare exponential and spherical models using weighted variogram SSE.
# Fit within each fold, not once using the complete dataset.
fit_spatial_variogram <- function(training) {
  v <- var(training$PM25)
  if (!is.finite(v) || v <= 0) stop("No positive training variance.")

  dmax <- sqrt(diff(range(training$x))^2 + diff(range(training$y))^2)
  cutoff <- min(2000, dmax / 2)
  if (cutoff < 2 * cell_size) stop("Training locations cover too small a domain.")

  empirical <- gstat::variogram(PM25 ~ 1, training, cutoff = cutoff,
                                width = max(cell_size, cutoff / 12))
  empirical <- empirical |> filter(np > 0, is.finite(gamma))
  if (nrow(empirical) < 3) stop("Too few populated variogram bins.")

  candidates <- lapply(c("Exp", "Sph"), function(m) {
    fit <- tryCatch(
      suppressWarnings(gstat::fit.variogram(
        empirical,
        gstat::vgm(psill = 0.8 * v, model = m,
                   range = cutoff / 3, nugget = 0.2 * v),
        fit.method = 7
      )),
      error = function(e) NULL
    )
    if (is.null(fit) || isTRUE(attr(fit, "singular"))) return(NULL)
    sse <- attr(fit, "SSErr")
    spatial <- fit[as.character(fit$model) != "Nug", , drop = FALSE]
    if (length(sse) != 1 || !is.finite(sse) ||
        any(!is.finite(fit$psill)) || any(fit$psill < 0) ||
        nrow(spatial) != 1 || !is.finite(spatial$range) ||
        spatial$range <= 0 || spatial$psill <= 0) return(NULL)
    list(model = fit, sse = sse)
  })

  candidates <- Filter(Negate(is.null), candidates)
  if (length(candidates) == 0) stop("No nonsingular variogram fit.")
  best <- candidates[[which.min(vapply(candidates, function(x) x$sse, numeric(1)))]]
  list(model = best$model, empirical = empirical, sse = best$sse)
}

# 4. Predictions and validation.
# Baseline: arithmetic mean of training cell means.
# IDW: inverse distance squared, up to 12 nearest cells.
# Ordinary kriging: same neighbourhood size; variogram fitted on training only.
predict_idw <- function(training, newdata) {
  p <- gstat::idw(PM25 ~ 1, training, newdata,
                  idp = 2, nmax = n_neighbours, debug.level = 0)
  p$var1.pred
}

predict_ok <- function(training, newdata, model) {
  p <- gstat::krige(PM25 ~ 1, training, newdata, model = model,
                    nmax = n_neighbours, debug.level = 0)
  tibble(prediction = pmax(0, p$var1.pred),
         variance = p$var1.var)
}

cv_results <- vector("list", k)
cv_details <- vector("list", k)
for (f in seq_len(k)) {
  testing <- cells[cells$fold == f, ]
  training <- cells[cells$fold != f, ]

  # Ensure held-out cells cannot share immediate neighbours with training.
  too_close <- lengths(st_is_within_distance(training, testing,
                                              dist = buffer_size)) > 0
  training <- training[!too_close, ]
  if (nrow(training) < 10) {
    stop(paste("Too few training cells after buffering in fold", f))
  }

  baseline <- rep(mean(training$PM25), nrow(testing))
  idw_pred <- tryCatch(predict_idw(training, testing),
                       error = function(e) rep(NA_real_, nrow(testing)))

  ok_status <- "OK"
  fitted <- tryCatch(fit_spatial_variogram(training),
                      error = function(e) {
                        ok_status <<- conditionMessage(e)
                        NULL
                      })
  ok_pred <- rep(NA_real_, nrow(testing))
  cv_variogram <- NA_character_
  if (!is.null(fitted)) {
    cv_variogram <- paste(as.character(fitted$model$model), collapse = " + ")
    ok_pred <- tryCatch(
      predict_ok(training, testing, fitted$model)$prediction,
      error = function(e) {
        ok_status <<- conditionMessage(e)
        rep(NA_real_, nrow(testing))
      }
    )
  }
  if (any(!is.finite(ok_pred)) && ok_status == "OK") ok_status <- "Nonfinite prediction(s)"

  cv_results[[f]] <- testing |>
    st_drop_geometry() |>
    transmute(cell_id, x, y, fold, observed = PM25,
              Baseline = baseline, IDW = idw_pred,
              `Ordinary kriging` = ok_pred) |>
    pivot_longer(c(Baseline, IDW, `Ordinary kriging`),
                 names_to = "model", values_to = "predicted")
  cv_details[[f]] <- tibble(fold = f, n_training = nrow(training),
                            n_test = nrow(testing), n_buffer_removed = sum(too_close),
                            variogram = cv_variogram, kriging_status = ok_status)
  message("Finished spatial fold ", f, " of ", k)
}

personal_cv_predictions <- bind_rows(cv_results)
personal_cv_folds <- bind_rows(cv_details)
personal_cv_metrics <- personal_cv_predictions |>
  group_by(model) |>
  summarise(n_test = n(), n_predicted = sum(is.finite(predicted)),
            coverage_pct = 100 * n_predicted / n_test,
            RMSE = if (n_predicted > 0)
              sqrt(mean((predicted[is.finite(predicted)] -
                           observed[is.finite(predicted)])^2)) else NA_real_,
            MAE = if (n_predicted > 0)
              mean(abs(predicted[is.finite(predicted)] -
                         observed[is.finite(predicted)])) else NA_real_,
            bias = if (n_predicted > 0)
              mean(predicted[is.finite(predicted)] -
                     observed[is.finite(predicted)]) else NA_real_,
            .groups = "drop") |>
  arrange(desc(coverage_pct), RMSE)

print(personal_cv_folds, width = Inf)
print(personal_cv_metrics, width = Inf)
eligible <- personal_cv_metrics |> filter(coverage_pct == 100, is.finite(RMSE))
stopifnot(nrow(eligible) > 0)
best_model <- eligible$model[1]
message("Selected by complete-coverage spatial CV RMSE: ", best_model)

write_csv(outdoor_model_summary, "outputs/personal_outdoor_model_summary.csv")
write_csv(personal_cv_folds, "outputs/personal_spatial_cv_folds.csv")
write_csv(personal_cv_metrics, "outputs/personal_spatial_cv_metrics.csv")
write_csv(personal_cv_predictions, "outputs/personal_spatial_cv_predictions.csv")

# 5. Diagnostic plots: CV assignment and prediction accuracy.
theme_report <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

p_personal_folds <- ggplot(cells) +
  geom_sf(aes(colour = factor(fold)), size = 2) +
  scale_colour_brewer(palette = "Dark2", name = "Spatial fold") +
  labs(x = "Easting (m)", y = "Northing (m)") +
  coord_sf(datum = NA) + theme_report

p_personal_cv <- personal_cv_predictions |>
  filter(is.finite(predicted)) |>
  ggplot(aes(x = observed, y = predicted)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey45") +
  geom_point(colour = "#187D82", alpha = 0.7, size = 1.7) +
  facet_wrap(~model) +
  coord_equal() +
  labs(x = expression("Observed cell mean PM"[2.5]~(mu*g/m^3)),
       y = expression("Held-out prediction"~(mu*g/m^3))) +
  theme_report

ggsave("figures/personal_spatial_folds.png", p_personal_folds,
       width = 6.5, height = 5, dpi = 300, bg = "white")
ggsave("figures/personal_spatial_cv.png", p_personal_cv,
       width = 8, height = 3.4, dpi = 300, bg = "white")

# 6. Refit on all cells, report final fitted variogram if estimable.
# A winning kriging model must refit successfully to generate a map.
final_variogram <- tryCatch(fit_spatial_variogram(cells),
                            error = function(e) {
                              message("Final variogram: ", conditionMessage(e))
                              NULL
                            })
personal_variogram_summary <- tibble()
if (!is.null(final_variogram)) {
  personal_variogram_summary <- as_tibble(final_variogram$model) |>
    select(model, psill, range)
  print(personal_variogram_summary, width = Inf)
  write_csv(personal_variogram_summary,
            "outputs/personal_variogram_parameters.csv")
  vg_plot <- plot(final_variogram$empirical, final_variogram$model,
                  xlab = "Distance (m)",
                  ylab = expression("Semivariance ("*mu*g/m^3*")"^2),
                  main = "")
  png("figures/personal_variogram.png", width = 1800, height = 1200,
      res = 300, bg = "white")
  print(vg_plot)
  dev.off()
}

# 7. Predict only near observed outdoor locations (within 150 m).
# Do not present a citywide concentration surface from route-based samples.
# Prediction points represent a 100 m grid; spatial coverage is deliberately limited.
bb <- st_bbox(cells)
grid <- st_make_grid(st_as_sfc(bb) |> st_buffer(150),
                     cellsize = cell_size, what = "centers",
                     offset = c(floor((bb["xmin"] - 150) / cell_size) * cell_size,
                                floor((bb["ymin"] - 150) / cell_size) * cell_size))
grid <- st_sf(geometry = grid)
keep <- lengths(st_is_within_distance(grid, cells, dist = 150)) > 0
grid <- grid[keep, ]
stopifnot(nrow(grid) > 0)

if (best_model == "Baseline") {
  grid$predicted <- mean(cells$PM25)
} else if (best_model == "IDW") {
  grid$predicted <- predict_idw(cells, grid)
} else {
  if (is.null(final_variogram)) stop("Selected kriging model cannot be refitted.")
  pp <- predict_ok(cells, grid, final_variogram$model)
  grid$predicted <- pp$prediction
  grid$kriging_sd <- sqrt(pmax(0, pp$variance))
}

grid$predicted <- pmax(0, grid$predicted)
grid <- grid[is.finite(grid$predicted), ]
stopifnot(nrow(grid) > 0)

p_personal_prediction <- ggplot() +
  geom_sf(data = grid, aes(colour = predicted), size = 2.2, shape = 15) +
  scale_colour_viridis_c(option = "plasma",
                         name = expression("Predicted PM"[2.5]~(mu*g/m^3))) +
  geom_sf(data = cells, colour = "grey20", shape = 1, size = 0.8,
          alpha = 0.65) +
  labs(subtitle = paste(best_model, "— within 150 m of sampled outdoor cells"),
       caption = "Open circles: sampled cell centroids. Predictions combine monitored periods.") +
  coord_sf(datum = NA) + theme_report

ggsave("figures/personal_spatial_prediction.png", p_personal_prediction,
       width = 7, height = 6, dpi = 300, bg = "white")

saveRDS(cells, "data/processed/personal_outdoor_cells.rds")
saveRDS(grid, "data/processed/personal_prediction_grid.rds")

personal_prediction_summary <- tibble(
  selected_model = best_model,
  n_prediction_cells = nrow(grid),
  min_prediction = min(grid$predicted),
  median_prediction = median(grid$predicted),
  max_prediction = max(grid$predicted)
)
print(personal_prediction_summary, width = Inf)
write_csv(personal_prediction_summary, "outputs/personal_prediction_summary.csv")

if ("kriging_sd" %in% names(grid)) {
  p_kriging_sd <- ggplot(grid) +
    geom_sf(aes(colour = kriging_sd), size = 2.2, shape = 15) +
    scale_colour_viridis_c(option = "magma", name = "Kriging SD") +
    coord_sf(datum = NA) +
    labs(caption = "Plug-in kriging uncertainty; excludes variogram parameter uncertainty.") +
    theme_report
  ggsave("figures/personal_kriging_uncertainty.png", p_kriging_sd,
         width = 7, height = 6, dpi = 300, bg = "white")
}
