fit_region_fixed_and_random <- function(
    data,
    standardize_predictor = TRUE,
    region_levels = NULL,
    min_n = 8L,
    min_regions = 2L,
    min_unique_predictor = 2L) {
  required <- c("response_value", "predictor_value", "region")
  if (!all(required %in% names(data))) {
    stop("Model data are missing required columns: ",
         paste(setdiff(required, names(data)), collapse = ", "),
         call. = FALSE)
  }

  model_data <- data %>%
    dplyr::filter(
      is.finite(response_value), is.finite(predictor_value), !is.na(region)
    )

  if (!is.null(region_levels)) {
    model_data <- model_data %>%
      dplyr::mutate(
        region = droplevels(factor(as.character(region), levels = region_levels))
      )
  } else {
    model_data <- model_data %>%
      dplyr::mutate(region = droplevels(factor(as.character(region))))
  }

  n_complete <- nrow(model_data)
  n_regions <- dplyr::n_distinct(model_data$region)
  n_unique <- dplyr::n_distinct(model_data$predictor_value)
  predictor_mean <- mean(model_data$predictor_value)
  predictor_sd <- stats::sd(model_data$predictor_value)

  if (n_complete < min_n) {
    stop("Insufficient complete cases: ", n_complete, call. = FALSE)
  }
  if (n_regions < min_regions) {
    stop("Insufficient regions: ", n_regions, call. = FALSE)
  }
  if (n_unique < min_unique_predictor) {
    stop("Insufficient predictor variation: ", n_unique, call. = FALSE)
  }
  if (!is.finite(predictor_mean) || !is.finite(predictor_sd) ||
      predictor_sd <= 0) {
    stop("Predictor mean or SD is invalid.", call. = FALSE)
  }

  model_data <- model_data %>%
    dplyr::mutate(
      predictor_z = if (standardize_predictor) {
        (predictor_value - predictor_mean) / predictor_sd
      } else {
        predictor_value
      }
    )

  fixed_fit <- stats::lm(
    response_value ~ predictor_z + region,
    data = model_data
  )
  fixed_table <- summary(fixed_fit)$coefficients
  if (!"predictor_z" %in% rownames(fixed_table)) {
    stop("The fixed-effects predictor term is missing.", call. = FALSE)
  }
  fixed_ci <- suppressMessages(stats::confint(fixed_fit, "predictor_z"))

  mixed_fit <- suppressMessages(lmerTest::lmer(
    response_value ~ predictor_z + (1 | region),
    data = model_data,
    REML = FALSE,
    control = lme4::lmerControl(check.conv.singular = "ignore")
  ))
  mixed_table <- summary(mixed_fit)$coefficients
  if (!"predictor_z" %in% rownames(mixed_table)) {
    stop("The random-intercept predictor term is missing.", call. = FALSE)
  }
  mixed_ci <- suppressMessages(stats::confint(
    mixed_fit, parm = "predictor_z", method = "Wald"
  ))
  mixed_p_column <- grep("Pr\\(>", colnames(mixed_table), value = TRUE)
  mixed_p_value <- if (length(mixed_p_column) == 1L) {
    unname(mixed_table["predictor_z", mixed_p_column])
  } else {
    NA_real_
  }
  random_variance <- as.data.frame(lme4::VarCorr(mixed_fit)) %>%
    dplyr::filter(grp == "region") %>%
    dplyr::pull(vcov)

  common <- tibble::tibble(
    n = n_complete,
    n_species = if ("species" %in% names(model_data)) {
      dplyr::n_distinct(model_data$species)
    } else {
      NA_integer_
    },
    n_regions = n_regions,
    regions = paste(levels(model_data$region), collapse = " | "),
    n_unique_scores = n_unique,
    predictor_mean = predictor_mean,
    predictor_sd = predictor_sd,
    predictor_min = min(model_data$predictor_value),
    predictor_max = max(model_data$predictor_value),
    response_min = min(model_data$response_value),
    response_max = max(model_data$response_value),
    predictor_standardized = standardize_predictor,
    coefficient_scale = if (standardize_predictor) {
      "standardized_1_sd"
    } else {
      "original_predictor_units"
    }
  )

  estimates <- dplyr::bind_rows(
    dplyr::bind_cols(
      common,
      tibble::tibble(
        model_framework = "region_fixed_lm",
        analysis_role = "primary",
        model_formula = "response ~ predictor_z + region",
        estimate = unname(fixed_table["predictor_z", "Estimate"]),
        std_error = unname(fixed_table["predictor_z", "Std. Error"]),
        statistic = unname(fixed_table["predictor_z", "t value"]),
        p_value = unname(fixed_table["predictor_z", "Pr(>|t|)"]),
        conf_low = unname(fixed_ci[1]),
        conf_high = unname(fixed_ci[2]),
        residual_df = stats::df.residual(fixed_fit),
        adjusted_r_squared = summary(fixed_fit)$adj.r.squared,
        aic = stats::AIC(fixed_fit),
        singular = NA,
        region_random_intercept_variance = NA_real_,
        status = "ok",
        message = NA_character_
      )
    ),
    dplyr::bind_cols(
      common,
      tibble::tibble(
        model_framework = "region_random_intercept_lmm",
        analysis_role = "sensitivity",
        model_formula = "response ~ predictor_z + (1 | region)",
        estimate = unname(mixed_table["predictor_z", "Estimate"]),
        std_error = unname(mixed_table["predictor_z", "Std. Error"]),
        statistic = unname(mixed_table["predictor_z", "t value"]),
        p_value = mixed_p_value,
        conf_low = unname(mixed_ci[1]),
        conf_high = unname(mixed_ci[2]),
        residual_df = unname(mixed_table["predictor_z", "df"]),
        adjusted_r_squared = NA_real_,
        aic = stats::AIC(mixed_fit),
        singular = lme4::isSingular(mixed_fit),
        region_random_intercept_variance = dplyr::first(random_variance),
        status = "ok",
        message = ifelse(lme4::isSingular(mixed_fit), "singular_fit", NA_character_)
      )
    )
  )

  list(data = model_data, estimates = estimates)
}

compare_region_model_estimates <- function(estimates, key_columns) {
  required <- c(
    key_columns, "model_framework", "estimate", "std_error", "p_value",
    "q_value", "conf_low", "conf_high", "n", "n_regions", "regions",
    "predictor_mean", "predictor_sd", "singular",
    "region_random_intercept_variance", "status"
  )
  if (!all(required %in% names(estimates))) {
    stop("Estimate table is missing comparison fields: ",
         paste(setdiff(required, names(estimates)), collapse = ", "),
         call. = FALSE)
  }

  values <- setdiff(required, c(key_columns, "model_framework"))
  wide <- estimates %>%
    dplyr::select(dplyr::all_of(c(key_columns, "model_framework", values))) %>%
    tidyr::pivot_wider(
      names_from = model_framework,
      values_from = dplyr::all_of(values),
      names_sep = "__"
    )

  fixed_suffix <- "region_fixed_lm"
  mixed_suffix <- "region_random_intercept_lmm"
  f <- function(name, suffix) wide[[paste0(name, "__", suffix)]]

  wide %>%
    dplyr::mutate(
      fixed_direction = sign(f("estimate", fixed_suffix)),
      lmm_direction = sign(f("estimate", mixed_suffix)),
      direction_match = fixed_direction == lmm_direction,
      estimate_lmm_minus_fixed =
        f("estimate", mixed_suffix) - f("estimate", fixed_suffix),
      absolute_estimate_difference = abs(estimate_lmm_minus_fixed),
      absolute_estimate_ratio_lmm_to_fixed = dplyr::if_else(
        abs(f("estimate", fixed_suffix)) > sqrt(.Machine$double.eps),
        abs(f("estimate", mixed_suffix)) / abs(f("estimate", fixed_suffix)),
        NA_real_
      ),
      ci_overlap_width = pmax(
        0,
        pmin(f("conf_high", fixed_suffix), f("conf_high", mixed_suffix)) -
          pmax(f("conf_low", fixed_suffix), f("conf_low", mixed_suffix))
      ),
      ci_overlap = ci_overlap_width > 0,
      fixed_ci_excludes_zero =
        f("conf_low", fixed_suffix) > 0 | f("conf_high", fixed_suffix) < 0,
      lmm_ci_excludes_zero =
        f("conf_low", mixed_suffix) > 0 | f("conf_high", mixed_suffix) < 0,
      ci_zero_conclusion_match =
        fixed_ci_excludes_zero == lmm_ci_excludes_zero,
      complete_case_n_match = f("n", fixed_suffix) == f("n", mixed_suffix),
      region_count_match =
        f("n_regions", fixed_suffix) == f("n_regions", mixed_suffix),
      region_set_match = f("regions", fixed_suffix) == f("regions", mixed_suffix),
      predictor_mean_match = dplyr::near(
        f("predictor_mean", fixed_suffix), f("predictor_mean", mixed_suffix),
        tol = 1e-12
      ),
      predictor_sd_match = dplyr::near(
        f("predictor_sd", fixed_suffix), f("predictor_sd", mixed_suffix),
        tol = 1e-12
      )
    )
}
