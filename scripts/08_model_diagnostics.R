library(tidyverse)
library(RANN)
library(mgcv)

dir.create("outputs", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
set.seed(465)

# Error sign: residual = observed - predicted; bias = predicted - observed.
score <- function(d) {
  d |> summarise(n_test = n(),
                  n_predicted = sum(is.finite(predicted)),
                  RMSE = if (n_predicted > 0)
                    sqrt(mean((predicted-observed)^2, na.rm = TRUE)) else NA_real_,
                  MAE = if (n_predicted > 0)
                    mean(abs(predicted-observed), na.rm = TRUE) else NA_real_,
                  bias = if (n_predicted > 0)
                    mean(predicted-observed, na.rm = TRUE) else NA_real_,
                  SSE = sum((predicted-observed)^2, na.rm = TRUE),
                  .groups = "drop") |>
    mutate(coverage_pct = 100 * n_predicted/n_test)
}

# --- A. Aim 1: spatial fold robustness -------------------------------------
personal_cv <- read_csv("outputs/personal_spatial_cv_predictions.csv",
                        show_col_types = FALSE)
personal_fold_diagnostics <- personal_cv |>
  group_by(fold, model) |> score() |> arrange(fold, RMSE)
personal_fold_robustness <- personal_fold_diagnostics |>
  filter(coverage_pct == 100) |> group_by(model) |>
  summarise(mean_fold_RMSE = mean(RMSE), min_fold_RMSE = min(RMSE),
            max_fold_RMSE = max(RMSE),
            n_complete_folds = n(), .groups = "drop")
print(personal_fold_diagnostics, n = Inf, width = Inf)
print(personal_fold_robustness, width = Inf)
write_csv(personal_fold_diagnostics, "outputs/personal_fold_diagnostics.csv")
write_csv(personal_fold_robustness, "outputs/personal_fold_robustness.csv")

# --- B. Aim 2: check that CV predictions match their original rows ----------
cv <- readRDS("data/processed/campus_cv_predictions.rds")
campus <- readRDS("data/processed/campus_train_prepared.rds") |>
  transmute(row_id, raw_date = date, actual = pm2_5,
            x = floor(easting / 25) * 25 + 12.5,
            y = floor(northing / 25) * 25 + 12.5,
            hour_decimal,
            reference_available = is.finite(station_PM25))
stopifnot(!anyDuplicated(campus$row_id),
          !anyDuplicated(cv[c("model", "row_id")]))
cv <- cv |> left_join(campus, by = "row_id", relationship = "many-to-one")
stopifnot(!anyNA(cv$raw_date), all(cv$date == cv$raw_date),
          all(abs(cv$observed - cv$actual) < 1e-8),
          all(is.finite(cv$predicted)), all(cv$predicted >= 0))
cv <- cv |> mutate(residual = observed - predicted,
                    abs_error = abs(residual),
                    sq_error = residual^2)
model_order <- c("Global mean", "Spatial IDW", "Ordinary kriging",
                 "Space-time GAM", "Ambient-adjusted GAM")

# --- C. Fold/day consistency, including the last chronological fold --------
campus_fold_diagnostics <- cv |>
  group_by(model, fold) |> score() |> arrange(fold, RMSE)

latest_fold <- max(cv$fold)
campus_latest_fold <- campus_fold_diagnostics |>
  filter(fold == latest_fold) |> arrange(RMSE)

campus_daily_diagnostics <- cv |>
  group_by(model, date) |> score() |> arrange(date, model)

# All models have identical validation rows. Compare paired daily RMSE.
daily_wide <- campus_daily_diagnostics |>
  select(date, model, RMSE) |>
  pivot_wider(names_from = model, values_from = RMSE)

compare_daily <- function(candidate, comparator) {
  # Positive improvement means lower RMSE for the candidate.
  delta <- daily_wide[[comparator]] - daily_wide[[candidate]]
  tibble(candidate = candidate, comparator = comparator,
         n_days = length(delta), days_improved = sum(delta > 0),
         days_worse = sum(delta < 0), days_tied = sum(delta == 0),
         median_daily_RMSE_improvement = median(delta),
         min_daily_improvement = min(delta),
         max_daily_improvement = max(delta))
}
campus_daily_pairwise <- bind_rows(
  compare_daily("Space-time GAM", "Global mean"),
  compare_daily("Ambient-adjusted GAM", "Space-time GAM"),
  compare_daily("Ambient-adjusted GAM", "Global mean")
)

# Deleting ONE calendar day from the evaluation set, WITHOUT refitting,
# checks whether a ranking depends heavily on a particular evaluation day.
# This is a descriptive sensitivity check, not new cross-validation.
campus_leave_day_sensitivity <- campus_daily_diagnostics |>
  group_by(model) |>
  mutate(n_other = sum(n_test) - n_test,
         SSE_other = pmax(0, sum(SSE) - SSE),
         RMSE_other = sqrt(SSE_other / n_other)) |>
  ungroup() |>
  select(date_removed = date, model, RMSE_other)
loo_wide <- campus_leave_day_sensitivity |>
  pivot_wider(names_from = model, values_from = RMSE_other)

compare_leave_day <- function(candidate, comparator) {
  delta <- loo_wide[[comparator]] - loo_wide[[candidate]]
  tibble(candidate = candidate, comparator = comparator,
         n_day_deletions = length(delta),
         candidate_better = sum(delta > 0),
         min_RMSE_improvement = min(delta),
         max_RMSE_improvement = max(delta))
}
campus_day_deletion_summary <- bind_rows(
  compare_leave_day("Space-time GAM", "Global mean"),
  compare_leave_day("Ambient-adjusted GAM", "Space-time GAM")
)

# --- D. Concentration-dependent errors and influence of upper-tail readings -
# The 15 ug/m3 cutoff is the observed training 95th percentile (rounded here
# exactly to 15); it is a descriptive diagnostic, NOT an air quality standard.
# Do not remove these rows from primary CV/model selection.
cv <- cv |> mutate(concentration_band = cut(observed,
                   breaks = c(-Inf, 2, 8, 15, Inf),
                   labels = c("0-2", ">2-8", ">8-15", ">15"),
                   right = TRUE, ordered_result = TRUE))
campus_concentration_diagnostics <- cv |>
  group_by(model, concentration_band) |> score() |>
  group_by(model) |>
  mutate(share_of_rows_pct = 100*n_test/sum(n_test),
         share_of_SSE_pct = 100*SSE/sum(SSE)) |>
  ungroup()
campus_tail_sensitivity <- cv |>
  mutate(observed_band = if_else(observed > 15, "Above 15", "At or below 15")) |>
  group_by(model, observed_band) |> score() |>
  group_by(model) |>
  mutate(share_of_SSE_pct = 100*SSE/sum(SSE)) |> ungroup()

# Reference coverage strata: diagnostic of relative error on the SAME rows.
# Reference missingness is not randomized; do not infer causation.
campus_reference_diagnostics <- cv |>
  filter(model %in% c("Space-time GAM", "Ambient-adjusted GAM")) |>
  group_by(model, reference_available) |> score()

# --- E. Residual spatial dependence within dates --------------------------
# Aggregate OOF residuals at the 25m cell-day level to avoid treating
# repeated measurements at the same location as independent points.
# Each cell has equal weight in Moran's I. Use symmetric binary 4-NN weights.
# This avoids random row permutation p-values that would assume exchangeability.
# Report Moran's I descriptively: residuals are serially dependent and routes
# are sampled unevenly, so a nominal p-value would be difficult to justify.
residual_cells <- cv |>
  group_by(model, date, x, y) |>
  summarise(resid_mean = mean(residual), n_rows = n(), .groups = "drop")

moran_diagnostic <- function(d) {
  d <- d |> filter(is.finite(resid_mean)) |> arrange(x, y)
  n <- nrow(d)
  if (n < 10 || var(d$resid_mean) <= 0) {
    return(tibble(n_cells = n, moran_I = NA_real_, expected_I = -1/(n-1)))
  }
  xy <- as.matrix(select(d, x, y))
  knn <- RANN::nn2(xy, xy, k = min(5L, n))$nn.idx
  edges <- tibble(i = rep(seq_len(n), times = ncol(knn)),
                  j = as.integer(knn)) |> filter(i != j)
  # Include both directions once, even if a neighbor was already reciprocal.
  edges <- bind_rows(edges, tibble(i = edges$j, j = edges$i)) |> distinct()
  centered <- d$resid_mean - mean(d$resid_mean)
  I <- n / nrow(edges) *
    sum(centered[edges$i] * centered[edges$j]) / sum(centered^2)
  tibble(n_cells = n, moran_I = I, expected_I = -1/(n-1))
}
campus_daily_moran <- residual_cells |>
  group_by(model, date) |> group_modify(~ moran_diagnostic(.x)) |>
  ungroup()
campus_moran_summary <- campus_daily_moran |>
  group_by(model) |>
  summarise(n_days_eligible = sum(is.finite(moran_I)),
            median_cells = median(n_cells),
            median_I = median(moran_I, na.rm = TRUE),
            p25_I = quantile(moran_I, .25, na.rm = TRUE),
            p75_I = quantile(moran_I, .75, na.rm = TRUE),
            days_above_null_expectation = sum(moran_I > expected_I, na.rm = TRUE),
            .groups = "drop") |> arrange(median_I)

# --- F. Empirical out-of-fold error scale -----------------------------------
# Quantiles of historical held-out errors describe the typical error scale.
# They are NOT calibrated prediction intervals for hidden Kaggle outcomes.
campus_error_quantiles <- cv |>
  group_by(model) |>
  summarise(resid_p05 = quantile(residual, .05),
            resid_median = median(residual),
            resid_p95 = quantile(residual, .95),
            abs_error_p50 = median(abs_error),
            abs_error_p90 = quantile(abs_error, .90),
            abs_error_p95 = quantile(abs_error, .95),
            .groups = "drop")

# --- G. Final GAM descriptive fit quantities and coefficients --------------
# Standard errors/p-values are intentionally NOT used for inferential claims:
# repeated measurements and aggregation/count weighting create dependence.
fits <- readRDS("data/processed/campus_final_fits.rds")
extract_gam <- function(fit_object, model_name) {
  if (is.null(fit_object)) return(NULL)
  m <- fit_object$model
  s <- summary(m)
  edf <- s$s.table
  tibble(model = model_name,
         n_aggregates = s$n,
         adjusted_R2 = s$r.sq,
         deviance_explained = s$dev.expl,
         edf_space = if (nrow(edf) >= 1) edf[1, "edf"] else NA_real_,
         edf_hour = if (nrow(edf) >= 2) edf[2, "edf"] else NA_real_)
}
campus_gam_fit_summary <- bind_rows(
  extract_gam(fits$gam, "Space-time GAM"),
  extract_gam(fits$ambient_gam, "Ambient-adjusted GAM"))
extract_coefficients <- function(fit_object, model_name) {
  if (is.null(fit_object)) return(NULL)
  s <- summary(fit_object$model)
  tibble(model = model_name, term = rownames(s$p.table),
         estimate = unname(s$p.table[, "Estimate"]))
}
campus_gam_coefficients <- bind_rows(
  extract_coefficients(fits$gam, "Space-time GAM"),
  extract_coefficients(fits$ambient_gam, "Ambient-adjusted GAM"))

# --- H. Report-ready plots --------------------------------------------------
theme_report <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")
focus_models <- c("Global mean", "Space-time GAM", "Ambient-adjusted GAM")
focus_colors <- c("Global mean" = "#939BA5",
                  "Space-time GAM" = "#187D82",
                  "Ambient-adjusted GAM" = "#D78B35")

p_fold <- campus_fold_diagnostics |>
  filter(model %in% focus_models) |>
  mutate(fold = factor(fold)) |>
  ggplot(aes(fold, RMSE, fill = model)) +
  geom_col(position = position_dodge(width = .8), width = .75) +
  scale_fill_manual(values = focus_colors, name = NULL) +
  labs(x = "Held-out date block", y = expression("RMSE ("*mu*g/m^3*")")) +
  theme_report

p_daily_delta <- daily_wide |>
  transmute(date,
            `Space-time GAM vs. global mean` = `Global mean` - `Space-time GAM`,
            `Ambient GAM vs. space-time GAM` =
              `Space-time GAM` - `Ambient-adjusted GAM`) |>
  pivot_longer(-date, names_to = "comparison", values_to = "improvement") |>
  ggplot(aes(date, improvement)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey45") +
  geom_col(aes(fill = improvement >= 0), width = .8) +
  facet_wrap(~comparison, ncol = 1) +
  scale_fill_manual(values = c("TRUE" = "#187D82", "FALSE" = "#D78B35"),
                    guide = "none") +
  scale_x_date(date_breaks = "1 week", date_labels = "%b %d") +
  labs(x = NULL, y = "Daily RMSE improvement", caption = "Positive values favour the candidate model.") +
  theme_report + theme(axis.text.x = element_text(angle = 45, hjust = 1))

p_tail <- campus_concentration_diagnostics |>
  filter(model %in% focus_models) |>
  ggplot(aes(concentration_band, share_of_SSE_pct, fill = model)) +
  geom_col(position = position_dodge(width = .8), width = .75) +
  scale_fill_manual(values = focus_colors, name = NULL) +
  labs(x = expression("Observed PM"[2.5]~(mu*g/m^3)),
       y = "Share of total squared error (%)") + theme_report

p_moran <- campus_daily_moran |>
  filter(is.finite(moran_I)) |>
  ggplot(aes(x = reorder(model, moran_I, FUN = median), y = moran_I)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey45") +
  geom_boxplot(outlier.shape = NA, fill = "#DCE9E8", width = .60) +
  geom_jitter(width = .10, height = 0, size = 1.5,
              colour = "#187D82", alpha = .7) +
  coord_flip() +
  labs(x = NULL, y = "Within-date residual Moran's I",
       caption = "Each point is an eligible sampling date; descriptive, not a significance test.") +
  theme_report

# Pooled, equal-date mean error at each observed cell (for map only).
map_df <- residual_cells |>
  filter(model %in% c("Space-time GAM", "Ambient-adjusted GAM")) |>
  group_by(model, x, y) |>
  summarise(residual = mean(resid_mean), n_dates = n(), .groups = "drop")
map_limit <- max(abs(quantile(map_df$residual, c(.02, .98))))
if (!is.finite(map_limit) || map_limit <= 0) map_limit <- 1
p_residual_map <- ggplot(map_df, aes(x, y, fill = residual)) +
  geom_tile(width = 25, height = 25) +
  scale_fill_gradient2(low = "#2569A9", mid = "white", high = "#B85D22",
    midpoint = 0, limits = c(-map_limit, map_limit), oob = scales::squish,
    name = expression("Residual ("*mu*g/m^3*")")) +
  facet_wrap(~model) + coord_equal() +
  labs(x = "Easting (m)", y = "Northing (m)",
       caption = "Observed minus predicted; cell-day means pooled equally across dates. Symmetric colour limits based on pooled 2nd/98th percentiles.") +
  theme_report

ggsave("figures/campus_fold_diagnostics.png", p_fold, width = 8, height = 4.4,
       dpi = 300, bg = "white")
ggsave("figures/campus_daily_improvement.png", p_daily_delta, width = 8, height = 5.5,
       dpi = 300, bg = "white")
ggsave("figures/campus_tail_diagnostics.png", p_tail, width = 8, height = 4.4,
       dpi = 300, bg = "white")
ggsave("figures/campus_residual_moran.png", p_moran, width = 8, height = 4.4,
       dpi = 300, bg = "white")
ggsave("figures/campus_residual_map.png", p_residual_map, width = 8, height = 5,
       dpi = 300, bg = "white")

outputs <- list(
  campus_fold_diagnostics = campus_fold_diagnostics,
  campus_latest_fold = campus_latest_fold,
  campus_daily_diagnostics = campus_daily_diagnostics,
  campus_daily_pairwise = campus_daily_pairwise,
  campus_day_deletion_summary = campus_day_deletion_summary,
  campus_concentration_diagnostics = campus_concentration_diagnostics,
  campus_tail_sensitivity = campus_tail_sensitivity,
  campus_reference_diagnostics = campus_reference_diagnostics,
  campus_daily_moran = campus_daily_moran,
  campus_moran_summary = campus_moran_summary,
  campus_error_quantiles = campus_error_quantiles,
  campus_gam_fit_summary = campus_gam_fit_summary,
  campus_gam_coefficients = campus_gam_coefficients)
for (nm in names(outputs)) {
  write_csv(outputs[[nm]], file.path("outputs", paste0(nm, ".csv")))
}
print(campus_latest_fold, width = Inf)
print(campus_daily_pairwise, width = Inf)
print(campus_day_deletion_summary, width = Inf)
print(campus_tail_sensitivity, n = Inf, width = Inf)
print(campus_moran_summary, width = Inf)
print(campus_error_quantiles, width = Inf)
print(campus_gam_fit_summary, width = Inf)
print(campus_gam_coefficients, n = Inf, width = Inf)
