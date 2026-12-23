magnitude_endpoints <- tribble(
  ~endpoint,~dataset,~raw_column,~response_transformation,~aggregate_predictor,~title,
  "absolute_theta","productivity","absolute_theta","raw_absolute","sensitivity_score","Absolute warming effect",
  "absolute_msy_change","productivity","absolute_msy_change_pct","raw_absolute","vulnerability_score","Historical absolute MSY change",
  "absolute_projected_msy_change","productivity","absolute_projected_msy_change_pct","raw_absolute","vulnerability_score","Projected absolute MSY change")

temperature_display_class <- function(x) {
  stopifnot(all(is.na(x) | (x >= 1 & x <= 4)))
  cut(x, breaks = c(1, 1.5, 2.5, 3.5, 4), labels = score_levels,
      right = FALSE, include.lowest = TRUE)
}

temperature_warming_correlations <- function(stocks) {
  spec <- filter(magnitude_endpoints, endpoint == "absolute_theta") %>%
    mutate(aggregate_predictor = "sensitivity_sensitivity_to_temperature")
  regional_spearman(spec, stocks)
}

productivity_magnitude <- function(stocks) {
  theta_scores <- dictionary %>%
    filter(predictor_id == "sensitivity_score" | display_group == families[2]) %>% pull(predictor_id)
  msy_scores <- setdiff(predictors, "dist_change_score")
  regions <- c("Atlantic HMS", "Bering Sea", "Gulf of Mexico", "US Northeast", "US Southeast", "California Current")
  out <- fit_response_set(magnitude_endpoints, primary = stocks, grouped = stocks,
                          predictor_sets = list(theta_scores, msy_scores, msy_scores), region_levels = regions)
  out$regional <- bind_rows(out$regional, temperature_warming_correlations(stocks))
  out
}
