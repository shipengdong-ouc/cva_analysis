projected_endpoints <- tribble(
  ~endpoint,~dataset,~raw_column,~response_transformation,~aggregate_predictor,~title,
  "midcentury_projected","projected","centroid_shift_km_mean","log1p(km)","dist_change_score","Mid-century projected shift",
  "absolute_tha_change","projected","absolute_tha_change_pct","log1p(abs(percent))","dist_change_score","Absolute THA change")

projected_distribution_shifts <- function(independent_projections, assessment_matches) {
  fit_response_set(projected_endpoints, primary = independent_projections, grouped = assessment_matches,
                   predictor_sets = rep(list(predictors), nrow(projected_endpoints)))
}
