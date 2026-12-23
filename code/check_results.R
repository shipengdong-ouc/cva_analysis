check_productivity_v2 <- function() {
  old <- csv(out(6, "plot_data.csv"))
  new <- csv(out("6_v2", "plot_data.csv"))
  original_rows <- new %>% filter(panel != "A") %>%
    mutate(panel = c(B = "A", C = "B", D = "C")[panel]) %>% select(all_of(names(old)))
  stopifnot(isTRUE(all.equal(as.data.frame(old), as.data.frame(original_rows), check.attributes = FALSE)))
  a <- filter(new, panel == "A")
  stocks <- inputs$grouped$productivity
  key <- "sensitivity_sensitivity_to_temperature"
  d <- stocks[is.finite(stocks[[key]]) & is.finite(stocks$absolute_theta), ]
  pos <- match(a$stock_id, d$stock_id)
  expected <- rbind("Bering Sea" = c(1,5,2,0,6), "Gulf of Mexico" = c(0,10,1,0,0),
    "US Northeast" = c(4,16,1,0,1), "US Southeast" = c(4,4,3,0,0),
    "California Current" = c(5,15,0,0,1), "Atlantic HMS" = c(1,4,0,0,0))
  classes <- a$score[match(stocks$stock_id, a$stock_id)]
  counts <- table(factor(stocks$assessment_group, levels = rownames(expected)),
    factor(ifelse(is.na(classes), "Missing", classes), levels = c(score_levels, "Missing")))
  stopifnot(all(counts == expected),
    identical(as.integer(temperature_display_class(c(1, 1.4999, 1.5, 2.4999, 2.5, 3.4999, 3.5, 4, NA_real_))),
              c(1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, NA_integer_)),
    all(a$score == score_levels[1L + (a$score_value >= 1.5) + (a$score_value >= 2.5) + (a$score_value >= 3.5)]))
  stopifnot(nrow(a) == 76L, !anyDuplicated(a$stock_id), setequal(a$stock_id, d$stock_id),
            all(a$predictor_id == key), all(abs(a$x - abs(d$theta[pos])) < 1e-12),
            all(abs(a$score_value - d[[key]][pos]) < 1e-12),
            all(table(factor(a$assessment_group, levels = names(expected_regions))) ==
                c(8L, 11L, 21L, 11L, 20L, 5L)))
}

check_results <- function() {
  tab <- function(name) csv(file.path(results_dir,name))
  m <- tab("continuous_endpoint_model_estimates.csv")
  s <- tab("region_or_assessment_group_spearman.csv")
  f <- tab("direction_fisher_tests.csv")
  cells <- tab("direction_contingency_counts.csv")
  a <- tab("direction_descriptive_agreement.csv")
  keys <- c("endpoint","predictor_id","model_framework")
  expected <- setNames(c(rep(23L,7),13L,22L,22L),endpoints$endpoint)
  fixed <- filter(m,model_framework=="region_fixed_lm")
  fixed_n <- table(factor(fixed$endpoint,levels=names(expected)))
  stopifnot(!anyDuplicated(m[keys]), nrow(m)==436L, all(fixed_n==expected),
    all(m$status=="ok"),all(is.finite(m$estimate)),all(m$conf_low<=m$estimate & m$estimate<=m$conf_high))
  bh <- m %>% group_by(model_framework,endpoint,display_group) %>%
    summarise(ok=all(abs(q_value-p.adjust(p_value,"BH"))<1e-12),.groups="drop")
  temp <- filter(s, endpoint == "absolute_theta", predictor_id == "sensitivity_sensitivity_to_temperature")
  stopifnot(nrow(temp)==8L, sum(temp$n)==76L, sum(temp$status=="ok")==6L,
    all(temp$n_display_levels == c(3,2,3,3,0,2,2,0)[match(temp$assessment_group,group_levels)]))
  stopifnot(all(bh$ok),nrow(s)==88L, !anyDuplicated(s[c("assessment_group","endpoint","predictor_id")]),
    nrow(cells)==27L,all(tapply(cells$count,cells$endpoint,sum)==82),
    all(tapply(a$n,a$endpoint,sum)==82),nrow(f)==3,all(f$seed==1501),
    all(f$simulations==10000), all(abs(f$q_value-p.adjust(f$p_value,"BH"))<1e-12))
  for (i in 1:nrow(f)) {
    d <- filter(cells,endpoint==f$endpoint[i])
    sets <- c("Negative","Neutral","Positive")
    observed <- xtabs(count~factor(cva_direction,levels=sets)+factor(response_sign,levels=sets),d)
    set.seed(1501)
    stopifnot(abs(fisher.test(observed,simulate.p.value=TRUE,B=10000)$p.value-f$p_value[i])<1e-12)
  }
  for (k in c(2,4,6)) {
    boxes <- tab(file.path("plot_data",paste0("Figure",k,"_plot_data.csv")))
    stopifnot(all(table(boxes$endpoint)==switch(as.character(k),"2"=214,"4"=122,"6"=84)))
  }
  for (k in c(3,5,7)) {
    forest <- tab(file.path("plot_data",paste0("Figure",k,"_plot_grid.csv")))
    stopifnot(sum(is.finite(forest$estimate))==switch(as.character(k),"3"=115,"5"=46,"7"=57),
      sum(is.na(forest$estimate))==if(k==7) 9L else 0L)
  }
  stopifnot(nrow(tab("plot_data/Figure8_plot_data.csv"))==246L, nrow(tab("tables/TableS4_coefficients.csv"))==23L,
    setequal(tab("figure_manifest.csv")$figure, figure_index()$figure))
  check_productivity_v2()
  cat("Validated 218 model pairs, 88 regional comparison entries and three direction matrices.\n")
}
