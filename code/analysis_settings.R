suppressPackageStartupMessages({
  library(tidyverse)
  library(lmerTest)
  library(grid)
  library(gtable)
})

options(device = function(...) grDevices::pdf(file = NULL, ...))
results_dir <- file.path(root, "results")
figure_dir <- file.path(root, "figures")
plot_dir <- file.path(results_dir, "plot_data")
config_dir <- file.path(root, "data", "definitions")
for (path in c(figure_dir, results_dir, plot_dir))
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
cache <- file.path(tempdir(), "cva-fonts")
dir.create(cache, showWarnings = FALSE)
Sys.setenv(XDG_CACHE_HOME = cache)
csv <- function(p) read_csv(p, show_col_types=FALSE, progress=FALSE)
save_table <- function(x,p) write_csv(x,p,na="")
assert <- function(x,message) if(!isTRUE(x)) stop(message,call.=FALSE)
score_levels <- c("Low","Moderate","High","Very high")
families <- c("Aggregate CVA scores","Sensitivity subscores","Exposure subscores")
group_levels <- c("Bering Sea","Gulf of Mexico","US Northeast","US Southeast","California","California Current","Atlantic HMS","Hawai'i Islands")
historical_group_levels <- setdiff(group_levels, "Atlantic HMS")
display_regions <- setNames(c("Eastern Bering Sea","Gulf of Mexico","Northeast U.S. Shelf","South Atlantic","California","California Current","Atlantic HMS","Hawai\u2018i Islands"),group_levels)
styles <- csv(file.path(config_dir, "predictors.csv"))
dictionary <- select(styles, predictor_id, display_group, display_label, display_order, base_order)
predictors <- dictionary$predictor_id
priority_attributes <- c("sensitivity_sensitivity_to_temperature","sensitivity_adult_mobility","sensitivity_dispersal_of_early_life_stages","sensitivity_habitat_specificity")
productivity_endpoints <- c("absolute_theta", "absolute_msy_change", "absolute_projected_msy_change")
direction_endpoints <- c("theta", "msy_change_pct", "projected_msy_change_pct")
direction_neutral_thresholds <- c(theta = .1, msy_change_pct = 2, projected_msy_change_pct = 10)
direction_neutral_description <- sprintf(
  "Neutral includes theta from -%s to %s, historical MSY change from -%s%% to %s%%, and projected MSY change from -%s%% to %s%%, including all boundaries.",
  direction_neutral_thresholds[1], direction_neutral_thresholds[1],
  direction_neutral_thresholds[2], direction_neutral_thresholds[2],
  direction_neutral_thresholds[3], direction_neutral_thresholds[3])
expected_direction_n <- 82L
expected_regions <- c("Bering Sea" = 14L, "Gulf of Mexico" = 11L, "US Northeast" = 22L,
  "US Southeast" = 11L, "California Current" = 21L, "Atlantic HMS" = 5L)
expected_exposure_n <- c(harm_air_temperature = 63L, harm_salinity = 76L,
  harm_sea_surface_temperature = 76L, exposure_ocean_acidification = 76L,
  harm_precipitation = 63L, exposure_currents = 60L, exposure_sea_level_rise = 63L)
