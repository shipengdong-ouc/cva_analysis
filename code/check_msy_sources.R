#!/usr/bin/env Rscript
entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
setwd(dirname(dirname(normalizePath(entry))))
catalog <- read.csv("data/sources.csv", stringsAsFactors = FALSE)
files <- setNames(catalog$path, catalog$id)
stocks <- readRDS(files[["productivity"]])
stopifnot(nrow(stocks) == 84L, !anyDuplicated(stocks$stock_id))
for (period in c("historical", "projected")) {
  id <- paste0(period, "_msy_source")
  path <- files[[id]]
  stopifnot(digest::digest(file = path, algo = "sha256") == catalog$sha256[catalog$id == id])
  sheet <- readxl::read_excel(path, sheet = "TableS3", .name_repair = "unique_quiet")
  ids <- as.character(sheet[["Stock Id"]])
  rows <- match(stocks$stock_id, ids)
  means <- grep("^Mean MSY", names(sheet), value = TRUE)
  windows <- if (period == "historical") c("1930", "2001") else c("2016", "2046")
  response <- if (period == "historical") stocks$msy_change_pct else stocks$projected_msy_change_pct
  stopifnot(length(ids) == 261L, !anyNA(ids), !anyDuplicated(ids), !anyNA(rows),
            length(means) == 2L, all(mapply(grepl, windows, means)))
  errors <- c(theta = max(abs(stocks$theta - sheet[["SST influence"]][rows])),
              reported_MSY = max(abs(response - sheet[["% difference in MSY"]][rows])),
              period_means = max(abs(response - 100 * (sheet[[means[2]]][rows] / sheet[[means[1]]][rows] - 1))))
  stopifnot(all(is.finite(errors)), all(errors < 1e-8))
  cat(sprintf("%s: %d of %d stocks; maximum absolute difference %.3g\n",
              period, length(rows), length(ids), max(errors)))
}
