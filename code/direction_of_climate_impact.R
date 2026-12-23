direction_of_climate_impact <- function(stocks) {
  direction_levels <- c("Negative", "Neutral", "Positive")
  sign_label <- function(x, threshold) if_else(x < -threshold, "Negative",
    if_else(x > threshold, "Positive", "Neutral"))
  for (threshold in direction_neutral_thresholds)
    assert(identical(sign_label(c(-threshold-1e-6, -threshold, 0, threshold, threshold+1e-6), threshold),
      c("Negative", "Neutral", "Neutral", "Neutral", "Positive")), "Threshold boundary failure.")
  excluded <- stocks %>% filter(is.na(dir_effect) | !is.finite(theta) | !is.finite(msy_change_pct) |
    !is.finite(projected_msy_change_pct)) %>%
    mutate(exclusion_reason = if_else(is.na(dir_effect), "missing_CVA_direction", "missing_signed_response"))
  direction_data <- stocks %>% filter(!empirical_record_id %in% excluded$empirical_record_id) %>%
    select(empirical_record_id, stock_id, species, assessment_group, model_region, dir_effect,
      all_of(direction_endpoints)) %>%
    pivot_longer(all_of(direction_endpoints), names_to = "endpoint", values_to = "signed_response") %>%
    mutate(neutral_threshold = unname(direction_neutral_thresholds[endpoint]),
           response_sign = factor(sign_label(signed_response, neutral_threshold), levels = direction_levels),
           cva_direction = factor(dir_effect, levels = direction_levels),
           cva_direction_score = as.integer(cva_direction)-2L,
           response_direction_score = as.integer(response_sign) - 2L,
           correspondence = case_when(cva_direction_score < response_direction_score ~ "CVA_more_negative",
             cva_direction_score > response_direction_score ~ "CVA_more_positive", TRUE ~ "concordant"))
  counts <- direction_data %>% count(endpoint, cva_direction, response_sign, name = "count") %>%
    complete(endpoint, cva_direction, response_sign, fill = list(count = 0L))
  tests <- map_dfr(unique(direction_data$endpoint), function(e) {
    x <- filter(direction_data, endpoint == e)
    tab <- table(x$cva_direction, x$response_sign)
    set.seed(1501)
    f <- fisher.test(tab, simulate.p.value = TRUE, B = 10000)
    tibble(endpoint = e, test_type = "fisher_exact_simulated", n = nrow(x),
           p_value = f$p.value, simulations = 10000, seed = 1501)
  }) %>% mutate(q_value = p.adjust(p_value, "BH"))
  agreement <- direction_data %>% count(endpoint, correspondence) %>%
    group_by(endpoint) %>% mutate(proportion = n/sum(n)) %>% ungroup()
  save_table(counts, file.path(results_dir, "direction_contingency_counts.csv"))
  save_table(tests, file.path(results_dir, "direction_fisher_tests.csv"))
  save_table(agreement, file.path(results_dir, "direction_descriptive_agreement.csv"))


  assert(nrow(excluded) == 2 && nrow(direction_data) == 3 * expected_direction_n,
    "Expected 82 stocks per response and two stocks without direction scores.")
  assert(!anyNA(direction_data$response_sign) && !anyNA(direction_data$cva_direction),
    "A direction category is missing.")
  assert(all(is.finite(tests$p_value) & is.finite(tests$q_value)), "A direction test failed.")
  list(direction = direction_data, counts = counts, fisher = tests, agreement = agreement)
}
