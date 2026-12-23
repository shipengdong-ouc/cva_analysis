#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L)
  stop("Usage: Rscript code/check_cva.R [CVA_PROJECT] [refit|from_parameters]")
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(normalizePath(script, mustWork = TRUE)))
cva_root <- dirname(root)
modes <- c("refit", "from_parameters")
if (length(args) == 2L || (length(args) == 1L && !args[1] %in% modes)) {
  cva_root <- normalizePath(args[1], mustWork = TRUE)
  args <- args[-1]
}
mode <- if (length(args)) match.arg(args[1], modes) else "refit"
f <- file.path(root, "results", mode, "cva_productivity.csv")
cva_file <- file.path(cva_root, "data", "matched", "productivity.rds")
if (!file.exists(cva_file)) stop("Missing CVA input: ", cva_file)
if (!file.exists(f)) stop("Missing productivity estimates: ", f)
model <- readr::read_csv(f, show_col_types = FALSE)
cva <- readRDS(cva_file)
stopifnot(nrow(cva) == 84L, nrow(model) == 84L, !anyDuplicated(cva$stock_id),
          !anyDuplicated(model$stock_id), setequal(cva$stock_id, model$stock_id))
cva <- cva[match(model$stock_id, cva$stock_id), ]
for (key in c("stock_id", "cva_assessment_id", "species", "assessment_group")) {
  if (!identical(as.character(model[[key]]), as.character(cva[[key]])))
    stop("Mismatched CVA column: ", key)
}
for (field in c("theta", "msy_change_pct", "projected_msy_change_pct")) {
  stopifnot(field %in% names(cva), field %in% names(model))
  err <- max(abs(model[[field]] - cva[[field]]))
  message(field, ": maximum absolute difference = ", signif(err, 5))
  stopifnot(is.finite(err), err <= 1e-8)
}
message("Verified 84 stocks against the CVA analysis input.")
