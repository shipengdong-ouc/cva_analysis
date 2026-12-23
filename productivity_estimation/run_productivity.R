#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(dplyr))

productivity_dir <- local({
  files <- unlist(lapply(sys.frames(), function(frame) frame$ofile), use.names = FALSE)
  if (!length(files))
    files <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  script <- tail(files, 1L)
  if (length(script) && file.exists(script)) dirname(normalizePath(script)) else getwd()
})

run_productivity <- function(root = productivity_dir, from_parameters = FALSE) {
  if (!file.exists(file.path(root, "code", "screen_stocks.R")))
    stop("Cannot find code/screen_stocks.R in ", root)
  previous <- setwd(root)
  on.exit(setwd(previous))
  mode <- if (from_parameters) "from_parameters" else "refit"
  out <- file.path("results", mode)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save_csv <- function(x, name) readr::write_csv(x, file.path(out, name), na = "", num_threads = 1)
  for (script in c("screen_stocks", "calculate_msy", "check_results"))
    source(file.path("code", paste0(script, ".R")), local = TRUE)
  d <- screen_stocks()
  if (from_parameters) {
    message("Recalculating MSY from the archived fit.")
    estimates <- reference_fit()
  } else {
    if (!requireNamespace("TMB", quietly = TRUE)) stop("Install TMB to refit the model.")
    source("code/fit_productivity.R", local = TRUE)
    source("code/precision.R", local = TRUE)
    estimates <- fit_productivity(d)
  }
  params <- stock_parameters(d, estimates)
  save_csv(params, "stock_parameters.csv")
  annual <- annual_msy(d, params)
  summary <- summarize_msy(annual, params)
  cv <- export_msy(summary, annual)
  check_results(summary, cv)
  packages <- c("dplyr", "readr", if (!from_parameters) c("TMB", "Matrix"))
  save_csv(data.frame(package = c("R", packages),
    version = c(as.character(getRversion()), vapply(packages, function(x)
      as.character(packageVersion(x)), character(1)))), "software_versions.csv")
  message("Results: ", out)
  invisible(cv)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!all(args %in% "--from-parameters"))
    stop("Usage: Rscript run_productivity.R [--from-parameters]")
  run_productivity(from_parameters = "--from-parameters" %in% args)
}
