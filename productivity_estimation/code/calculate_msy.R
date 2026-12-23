load_csv <- function(path) {
  readr::read_csv(path, show_col_types = FALSE, progress = FALSE, num_threads = 1)
}

reference_fit <- function() {
  estimates <- load_csv("results/reference/stock_parameters.csv")
  uncertainty <- load_csv("results/reference/table_s3.csv")
  estimates %>% select(stockid, r, k_scaled, theta, p) %>%
    left_join(select(uncertainty, stockid, theta_se, sigmaP), by = "stockid",
              relationship = "one-to-one")
}

stock_parameters <- function(d, estimates) {
  meta <- load_csv("data/stock_metadata.csv")
  scales <- d %>% group_by(stockid, assessid) %>%
    summarise(n_obs = n(), biomass_scale = max(TBbest), sst_mean = mean(mean_sst),
              sst_trend = 10 * cov(year, mean_sst) / var(year),
              fit_sst_min = min(mean_sst), fit_sst_max = max(mean_sst), .groups = "drop")
  stopifnot(setequal(estimates$stockid, scales$stockid), nrow(estimates) == 261L)
  params <- meta %>%
    inner_join(scales, by = c("stockid", "assessid"), relationship = "one-to-one") %>%
    inner_join(estimates, by = "stockid", relationship = "one-to-one") %>%
    mutate(K_input_units = k_scaled * biomass_scale,
           theta_lo = theta - 1.96 * theta_se, theta_hi = theta + 1.96 * theta_se,
           theta_class = case_when(theta_lo > 0 ~ "positive", theta_hi < 0 ~ "negative", TRUE ~ "none"))
  stopifnot(nrow(params) == 261L, all(params$p == 0.55), all(params$r > 0),
            all(params$K_input_units > 0), all(is.finite(params$theta_se)))
  params
}

annual_msy <- function(d, params) {
  sst <- load_csv("data/annual_stock_sst.csv")
  usage <- load_csv("data/stock_model_usage.csv")
  models <- load_csv("data/cmip6_models.csv")$Model
  included <- strsplit(usage$included_models, ";", fixed = TRUE)
  files <- load_csv("data/cmip6_files.csv")
  stopifnot(nrow(sst) == 261L * 126L, !anyDuplicated(sst[c("stockid", "year")]),
            all(sst$year %in% 1930:2055), all(table(sst$stockid) == 126L),
            all(sst$n_months == 12), all(is.finite(sst$sst)),
            all(sst$source == ifelse(sst$year <= 2025, "COBE", "CMIP6_ssp585_bias_corrected_ensemble_mean")),
            n_distinct(models) == 23L, nrow(files) == 328L, setequal(models, files$model),
            nrow(usage) == 261L, all(lengths(included) == usage$n_models),
            all(vapply(included, function(x) all(x %in% models) && !anyDuplicated(x), logical(1))))
  observed <- filter(d, year >= 1930, year <= 2025) %>%
    left_join(select(sst, stockid, assessid, year, sst), by = c("stockid", "assessid", "year"))
  stopifnot(all(abs(observed$mean_sst - observed$sst) < 1e-5))
  a <- sst %>%
    inner_join(params, by = c("stockid", "assessid"), relationship = "many-to-one") %>%
    inner_join(select(usage, stockid, assessid, model_count = n_models),
               by = c("stockid", "assessid"), relationship = "many-to-one")
  stopifnot(nrow(a) == nrow(sst), all(a$n_models == ifelse(a$year <= 2025, 0, a$model_count)))
  # Apply the temperature effect to annual ensemble SST before averaging MSY.
  a <- a %>% mutate(msy = r * K_input_units / (1 + p)^((1 + p) / p) * exp(theta * (sst - sst_mean)),
                    sst_outside_fit_range = sst < fit_sst_min | sst > fit_sst_max)
  stopifnot(all(is.finite(a$msy)), all(a$msy > 0))
  select(a, stockid, assessid, year, source, n_models, sst, msy, mass_unit, sst_outside_fit_range)
}

summarize_msy <- function(annual, params) {
  windows <- annual %>% group_by(stockid, assessid) %>%
    summarise(msy_1930_1939 = mean(msy[year %in% 1930:1939]),
              msy_2001_2010 = mean(msy[year %in% 2001:2010]),
              msy_2016_2025 = mean(msy[year %in% 2016:2025]),
              msy_2046_2055 = mean(msy[year %in% 2046:2055]),
              n_models = max(n_models),
              future_years_outside_fit = sum(sst_outside_fit_range[year %in% 2046:2055]),
              .groups = "drop")
  params %>% inner_join(windows, by = c("stockid", "assessid"), relationship = "one-to-one") %>%
    mutate(msy_change_pct = 100 * (msy_2001_2010 / msy_1930_1939 - 1),
           projected_msy_change_pct = 100 * (msy_2046_2055 / msy_2016_2025 - 1))
}

export_msy <- function(summary, annual) {
  common <- c("ecoregion", "stockid", "species", "area", "sst_mean", "sst_trend", "theta", "theta_class")
  historical <- summary %>% select(all_of(common), msy_1930_1939, msy_2001_2010, msy_change_pct)
  projected <- summary %>% select(all_of(common), msy_2016_2025, msy_2046_2055, projected_msy_change_pct)
  cv <- load_csv("data/cva_crosswalk.csv") %>%
    left_join(select(summary, stockid, assessid, theta, msy_change_pct, projected_msy_change_pct,
                     n_models, future_years_outside_fit), by = c("stock_id" = "stockid"),
              relationship = "one-to-one")
  stopifnot(nrow(cv) == 84L, !anyDuplicated(cv$stock_id), n_distinct(cv$species) == 68L,
            all(cv$n_models == 23), all(is.finite(cv$theta)), all(is.finite(cv$msy_change_pct)),
            all(is.finite(cv$projected_msy_change_pct)))
  save_csv(annual, "annual_msy.csv")
  save_csv(historical, "historical_msy_change.csv")
  save_csv(projected, "projected_msy_change.csv")
  save_csv(cv, "cva_productivity.csv")
  invisible(cv)
}
