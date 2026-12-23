#!/usr/bin/env Rscript
entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(normalizePath(entry))
setwd(root)
source("code/analysis_settings.R")
for (script in c("read_matched_data", "region_adjusted_models", "regional_associations",
                 "historical_distribution_shifts", "projected_distribution_shifts", "productivity_magnitude",
                 "direction_of_climate_impact", "figure_export", "plot_layout", "plot_regional_boxplots",
                 "plot_coefficient_intervals", "plot_impact_direction",
                 "supplementary_tables", "check_results"))
  source(file.path("code", paste0(script, ".R")))

venv <- if (.Platform$OS.type == "windows") ".venv/Scripts/python.exe" else ".venv/bin/python"
python <- Sys.getenv("CVA_PYTHON", if (file.exists(venv)) normalizePath(venv) else unname(Sys.which("python3")))
if (!nzchar(python)) stop("Set CVA_PYTHON to an interpreter with the packages in requirements.txt.")
py <- function(args) {
  if (system2(python, vapply(args, shQuote, character(1))) != 0L)
    stop("Python step failed: ", args[1], call. = FALSE)
}
py(c("-c", "import numpy, PIL, pdfplumber, pypdf, pypdfium2, reportlab"))
if (!capabilities("cairo")) stop("Cairo graphics are required.")
inputs <- read_matched_inputs()
refs <- subset(csv("data/sources.csv"), role == "reference_table")
stopifnot(nrow(refs) == 4, all(file.exists(refs$path)),
          all(vapply(refs$path, function(p) digest::digest(file = p, algo = "sha256"), character(1), USE.NAMES = FALSE) == refs$sha256))
endpoints <- bind_rows(historical_endpoints, projected_endpoints, magnitude_endpoints)
message("Fitting distribution and productivity models and computing regional correlations...")
parts <- list(historical_distribution_shifts(inputs$primary$historical),
              projected_distribution_shifts(inputs$primary$projected, inputs$grouped$projected),
              productivity_magnitude(inputs$primary$productivity))
analysis <- c(combine_associations(parts), direction_of_climate_impact(inputs$primary$productivity))
figures <- figure_index()
pdf_pages <- list()
library(png)
for (number in c(2, 4)) draw_regional(number)
draw_regional(6, export = FALSE)  # Reference rows for the productivity data check.
draw_regional(6, temperature_row = TRUE)
for (number in c(3, 5, 7)) draw_forest(number)
draw_direction(dense_grid = TRUE)
py("code/plot_cva_matrices.py")
write_supplementary_tables(inputs, analysis)
save_table(figures, file.path(results_dir, "figure_manifest.csv"))
check_results()
page_sizes <- tempfile(fileext = ".csv")
write.csv(data.frame(figure = names(pdf_pages), do.call(rbind, pdf_pages)), page_sizes, row.names = FALSE)
py(c("code/finalize_figures.py", page_sizes))
packages <- c("tidyverse", "readr", "dplyr", "tidyr", "purrr", "ggplot2", "lme4", "lmerTest",
              "Matrix", "gtable", "png", "cowplot", "scales", "digest")
r_versions <- data.frame(package = c("R", packages),
  version = c(as.character(getRversion()), vapply(packages, function(p) as.character(packageVersion(p)), character(1))))
py_versions <- tempfile(fileext = ".csv")
py(c("code/software_versions.py", py_versions))
write.csv(rbind(r_versions, read.csv(py_versions, colClasses = "character")),
          file.path(results_dir, "software_versions.csv"), row.names = FALSE)
message("Finished: six main figures and three Extended Data figures in three formats; statistical outputs in results/.")
