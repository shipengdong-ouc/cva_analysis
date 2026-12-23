check_results <- function(summary, cv) {
  target <- load_csv("results/reference/table_s3.csv")
  params <- load_csv("results/reference/stock_parameters.csv")
  stopifnot(nrow(target) == 261L, nrow(params) == 261L, nrow(summary) == 261L,
            !anyDuplicated(summary$stockid), setequal(summary$stockid, target$stockid),
            setequal(summary$stockid, params$stockid))
  target <- target %>%
    inner_join(select(params, stockid, assessid, r, k_scaled, K_input_units, p), by = "stockid",
               relationship = "one-to-one")
  cols <- setdiff(names(target), c("stockid", "assessid", "theta_class"))
  evaluate <- function(ids, label) {
    got <- summary[match(ids, summary$stockid), ]
    ref <- target[match(ids, target$stockid), ]
    stopifnot(identical(got$assessid, ref$assessid))
    checks <- lapply(cols, function(field) {
      relative <- field %in% c("K_input_units", "msy_1930_1939", "msy_2001_2010",
                               "msy_2016_2025", "msy_2046_2055")
      error <- abs(got[[field]] - ref[[field]])
      if (relative) error <- error / abs(ref[[field]])
      data.frame(dataset = label, n = length(ids), field = field,
                 metric = if (relative) "relative" else "absolute",
                 max_error = max(error), tolerance = 1e-8)
    })
    classification <- data.frame(dataset = label, n = length(ids), field = "theta_class",
                                 metric = "mismatches", max_error = sum(got$theta_class != ref$theta_class),
                                 tolerance = 0)
    bind_rows(checks, classification)
  }
  checks <- bind_rows(evaluate(target$stockid, "all_stocks"), evaluate(cv$stock_id, "cva_stocks"))
  checks$passed <- is.finite(checks$max_error) & checks$max_error <= checks$tolerance
  save_csv(checks, "validation.csv")
  if (!all(checks$passed)) stop("Estimates differ from the archived run. Inspect validation.csv.")
  message("Validated ", nrow(target), " fitted stocks and ", nrow(cv), " matched CVA stocks.")
}
