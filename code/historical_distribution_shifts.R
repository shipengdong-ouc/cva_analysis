historical_endpoints <- tribble(
  ~endpoint,~dataset,~raw_column,~response_transformation,~aggregate_predictor,~title,
  "historical_latitude","historical","latitude_shift_degrees","log1p(degrees)","dist_change_score","Historical latitude shift",
  "historical_depth","historical","depth_shift_m","log1p(m)","dist_change_score","Historical depth shift",
  "historical_southern_edge","historical","southern_edge_shift_degrees","log1p(degrees)","dist_change_score","Southern range edge shift",
  "historical_northern_edge","historical","northern_edge_shift_degrees","log1p(degrees)","dist_change_score","Northern range edge shift",
  "historical_habitat_occurrence","historical","habitat_occurrence_change_pp","log1p(percentage_points)","dist_change_score","Habitat occurrence change")

historical_distribution_shifts <- function(records) {
  fit_response_set(historical_endpoints, primary = records, grouped = records,
                   predictor_sets = rep(list(predictors), nrow(historical_endpoints)))
}
