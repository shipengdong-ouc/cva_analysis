read_matched_inputs <- function() {
  files <- csv(file.path(root, "data", "sources.csv")) %>% filter(role == "analysis")
  paths <- setNames(files$path, files$id)
  for (i in seq_len(nrow(files))) {
    path <- files$path[i]
    if (!file.exists(path)) stop("Missing analysis input: ", path, call. = FALSE)
    if (digest::digest(file = path, algo = "sha256") != files$sha256[i])
      stop("Input checksum differs: ", path, call. = FALSE)
  }
  historical <- readRDS(paths[["historical"]])
  stocks <- readRDS(paths[["productivity"]])
  sample <- function(projection) list(historical = historical,
    projected = readRDS(paths[[projection]]), productivity = stocks)
  x <- list(primary = sample("projected_primary"), grouped = sample("projected_grouped"))
  stopifnot(identical(unname(vapply(x$primary, nrow, integer(1))), c(214L, 115L, 84L)),
            identical(unname(vapply(x$grouped, nrow, integer(1))), c(214L, 122L, 84L)),
            all(vapply(x$primary, function(d) !anyDuplicated(d$empirical_record_id), logical(1))),
            n_distinct(stocks$stock_id) == 84, n_distinct(stocks$species) == 68,
            all(table(factor(stocks$model_region, levels=names(expected_regions))) == expected_regions),
            all(is.finite(as.matrix(stocks[direction_endpoints]))))
  x
}
