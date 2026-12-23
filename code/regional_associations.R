fit_one_predictor <- function(s, primary, region_levels) {
  d <- primary %>%
    transmute(empirical_record_id, species, region = model_region,
      predictor_value = .data[[s$predictor_id]], response_raw = .data[[s$raw_column]],
      response_value = if (s$dataset == "productivity") response_raw else log1p(response_raw)) %>%
    filter(is.finite(response_value), is.finite(predictor_value), !is.na(region)) %>%
    arrange(empirical_record_id)
  messages <- character()
  fit <- withCallingHandlers(fit_region_fixed_and_random(d, region_levels = region_levels),
    warning = function(w) {messages <<- c(messages, conditionMessage(w)); invokeRestart("muffleWarning")})
  fit$estimates <- fit$estimates %>% mutate(endpoint = s$endpoint, predictor_id = s$predictor_id,
    display_group = s$display_group, display_label = s$display_label,
    response_transformation = s$response_transformation, analysis_case = "primary",
    record_ids = paste(d$empirical_record_id, collapse = " | "), warnings = paste(unique(messages), collapse = " | "))
  fit$estimates
}

regional_spearman <- function(spec, grouped) {
  map_dfr(group_levels, function(group) {
    x <- grouped %>% filter(assessment_group == group,
      is.finite(.data[[spec$raw_column]]), is.finite(.data[[spec$aggregate_predictor]]))
    n <- nrow(x); levels <- n_distinct(x[[spec$aggregate_predictor]])
    reason <- if (spec$dataset=="historical" && group=="Atlantic HMS") "excluded_hms_historical_geographic_scope" else
      if (n == 0) "no_matched_records" else if (n < 3) "fewer_than_three_records" else
      if (levels < 2) "constant_CVA_score" else if (n_distinct(x[[spec$raw_column]]) < 2) "constant_response" else ""
    test <- if (reason == "") suppressWarnings(cor.test(x[[spec$aggregate_predictor]], x[[spec$raw_column]],
                                                       method = "spearman", exact = FALSE)) else NULL
    tibble(endpoint = spec$endpoint, assessment_group = group,
      region_or_assessment_group = if (group == "Hawai'i Islands" && spec$dataset != "productivity") "Pacific Islands" else unname(display_regions[group]),
      predictor_id = spec$aggregate_predictor, n = n, n_species = n_distinct(x$species),
      n_cva_levels = levels,
      n_display_levels = if (spec$aggregate_predictor == "sensitivity_sensitivity_to_temperature")
        n_distinct(temperature_display_class(x[[spec$aggregate_predictor]])) else levels,
      rho = if (is.null(test)) NA_real_ else unname(test$estimate),
      p_value = if (is.null(test)) NA_real_ else test$p.value,
      status = if (reason == "") "ok" else "not_estimable", reason = reason)
  })
}

fit_response_set <- function(definitions, primary, grouped, predictor_sets, region_levels = NULL) {
  specs <- map2_dfr(definitions$endpoint, predictor_sets, ~tibble(endpoint = .x, predictor_id = .y)) %>%
    left_join(definitions, by = "endpoint") %>% left_join(dictionary, by = "predictor_id")
  estimates <- map_dfr(seq_len(nrow(specs)), function(i) fit_one_predictor(specs[i, ], primary, region_levels))
  regional <- map_dfr(seq_len(nrow(definitions)), function(i) regional_spearman(definitions[i, ], grouped))
  list(models = estimates, regional = regional)
}

combine_associations <- function(parts) {
  models <- map_dfr(parts, "models") %>% arrange(endpoint, predictor_id, model_framework) %>%
    group_by(endpoint, display_group, model_framework) %>%
    mutate(q_value = p.adjust(p_value, "BH"), p_significant = p_value < .05, q_significant = q_value < .05) %>%
    ungroup()
  comparison <- compare_region_model_estimates(models, c("endpoint", "predictor_id", "display_group"))
  stopifnot(all(comparison$complete_case_n_match & comparison$predictor_mean_match &
    comparison$predictor_sd_match & comparison$region_set_match))
  regional <- map_dfr(parts, "regional") %>%
    left_join(select(endpoints, endpoint, raw_column, response_transformation), by = "endpoint")
  save_table(models, file.path(results_dir, "continuous_endpoint_model_estimates.csv"))
  save_table(comparison, file.path(results_dir, "all_endpoint_fixed_vs_lmm_comparison.csv"))
  save_table(regional, file.path(results_dir, "region_or_assessment_group_spearman.csv"))
  list(models = models, regional = regional)
}
