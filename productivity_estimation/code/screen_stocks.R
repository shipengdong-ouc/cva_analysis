strong_relationships <- c("ATHAL5YZ", "BGROCKPCOAST", "BIGEYEATL",  "BLACKOREOWECR",
               "BLKMARLINIO", "COWCODSCAL", "CRLOBSTERSA12", "CRLOBSTERSA34",
               "CRLOBSTERSA56", "CRLOBSTERSA7", "CRLOBSTERSA8",
               "GRSPROCKNCAL", "GRSPROCKSCAL", "LNOSESKAPCOAST", "OROUGHYCASCADE",
               "OROUGHYSE", "SAABALONESA", "SBWHITARGS", "SPSDOGPCOAST",
               "SWORDNATL", "SWORDSATL", "YEYEROCKPCOAST", "YFINATL")

excluded <- c("COWCODSCAL", "SSTHORNHPCOAST", "PTOOTHFISHPEI", "SBARSHARATL",
              "YFINATL", "BIGEYEATL", "DEEPCHAKESA", "SNOWCRAB3Ps")
large_k <- c("AMPL3LNO", "ARGHAKESARG", "BRMSOJ", "MORWONGSE",
             "RBRMECS", "REXSOLEGA", "RSNAPGM", "WPOLLNSO")
salmon_regions <- c("US West Coast (Pacific Salmon)", "US Alaska (Pacific Salmon)",
                    "Canada West Coast (Pacific Salmon)", "Russia Japan (Pacific Salmon)")

screen_nls <- function(d) {
  # Terminal biomass sets the starting value even if production is unavailable.
  tb <- d$TBbest / 1000
  sp <- ifelse(d$valid, d$surplus / 1000, NA_real_)
  fit <- tryCatch(nls(sp ~ exp(r) * tb * (1 - tb / exp(k)),
                      start = list(r = log(0.4), k = log(max(tb) * 1.5)),
                      na.action = na.omit), error = identity)
  if (inherits(fit, "error")) return(conditionMessage(fit))
  pars <- exp(coef(fit))
  if (isTRUE(fit$convInfo$isConv) && all(is.finite(pars) & pars > 0)) "converged" else "invalid"
}

screen_stocks <- function() {
  raw <- read.csv("data/stock_production.csv", fileEncoding = "UTF-8-BOM")
  limits <- read.csv("data/year_limits.csv")
  limits$year_trim <- with(limits, pmax(year_tb, year_r, year_catch, na.rm = TRUE))
  stopifnot(!anyDuplicated(raw[c("stockid", "year")]), !anyDuplicated(limits$stockid),
            n_distinct(raw$stockid, raw$assessid) == n_distinct(raw$stockid))
  # Compute changes in biomass before applying the stock-specific year limits.
  base <- raw %>%
    select(stockid, assessid, region, year, TBbest, TCbest, mean_sst) %>%
    arrange(stockid, year) %>% group_by(stockid) %>%
    mutate(biomass_next = lead(TBbest), year_next = lead(year),
           surplus = biomass_next - TBbest + TCbest) %>% ungroup() %>%
    left_join(select(limits, stockid, year_trim), by = "stockid") %>%
    mutate(use = (is.na(year_trim) | year >= year_trim) & !(stockid == "BIGHTREDSE" & year > 1990),
           valid = is.finite(year) & is.finite(year_next) & year_next == year + 1 &
             is.finite(TBbest) & TBbest > 0 & is.finite(biomass_next) & biomass_next > 0 &
             is.finite(TCbest) & is.finite(surplus))
  stages <- list()
  record <- function(d, label) {
    stages[[label]] <<- tibble(stage = label, nstocks = n_distinct(d$stockid), nobs = nrow(d))
    d
  }
  salmon <- unique(base$stockid[base$region %in% salmon_regions])
  d <- base %>% record("raw_annual_rows") %>%
    filter(valid) %>% record("finite_consecutive_positive_biomass_production") %>%
    filter(!stockid %in% excluded) %>% record("original_eight_exclusions") %>%
    filter(use) %>% record("historical_year_trimming") %>%
    filter(!stockid %in% strong_relationships) %>% record("strong_SP_SR_stock_list") %>%
    filter(!stockid %in% salmon) %>% record("salmon_exclusion") %>%
    group_by(stockid) %>% filter(n() >= 20) %>% ungroup() %>% record("at_least_20_production_observations") %>%
    group_by(stockid) %>% filter(all(is.finite(mean_sst))) %>% ungroup() %>% record("complete_SST_for_whole_stock")
  eligible <- filter(base, stockid %in% d$stockid, use, is.finite(TBbest), TBbest > 0)
  status <- vapply(split(eligible, eligible$stockid), screen_nls, character(1))
  d <- d %>%
    filter(stockid %in% names(status)[status == "converged"]) %>% record("single_stock_NLS_converged") %>%
    filter(!stockid %in% large_k) %>% record("historical_large_K_stock_list")
  flow <- bind_rows(stages)
  audit <- distinct(base, stockid, assessid) %>%
    mutate(nls_status = unname(status[stockid]), retained = stockid %in% d$stockid)
  save_csv(flow, "sample_flow.csv")
  save_csv(audit, "stock_screening.csv")
  ref <- read.csv("results/reference/sample_flow.csv")
  stock_order <- read.csv("data/stock_order.csv")
  if (!all(vapply(names(flow), function(k) identical(flow[[k]], ref[[k]]), logical(1))) ||
      !setequal(d$stockid, stock_order$factor_order) || !setequal(d$stockid, stock_order$row_order))
    stop("Stock screening differs from the reference. Check stock_screening.csv and sample_flow.csv.")
  # Observation order and TMB factor levels follow separate indices in the original fit.
  d <- arrange(d, match(stockid, stock_order$row_order), year) %>% group_by(stockid) %>%
    mutate(tb_sd = TBbest / max(TBbest), sp_sd = surplus / max(TBbest),
           mean_sst_sd = mean_sst - mean(mean_sst)) %>% ungroup()
  d$StockID <- factor(d$stockid, levels = stock_order$factor_order)
  d
}
