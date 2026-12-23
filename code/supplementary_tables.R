write_supplementary_tables <- function(inputs, analysis) {
  tabs <- file.path(results_dir, "tables")
  counts <- imap_dfr(inputs$grouped, ~count(.x,assessment_group,name="records") %>% mutate(dataset=.y)) %>%
    pivot_wider(names_from=dataset,values_from=records,values_fill=0L)
  total <- left_join(csv(file.path(config_dir,"assessment_totals.csv")), counts, by="assessment_group")
  total <- bind_rows(total, summarise(total,study="",region="Total", across(c(total,historical,projected,productivity),sum))) %>%
    mutate(across(c(historical,projected,productivity), ~100*.x/total, .names="{.col}_pct"))
  stopifnot(identical(as.integer(unlist(tail(select(total,total,historical,projected,productivity),1))),c(500L,214L,122L,84L)))
  save_table(total,file.path(tabs,"TableS6_matched_records.csv"))

  write_table_s3(analysis$regional)
  table_order <- c("Potential for distribution change","Vulnerability","Exposure","Sensitivity",
    "Sensitivity to temperature","Adult mobility","Dispersal of early life stages","Habitat specificity",
    "Other stressors","Complexity in reproductive strategy","Spawning cycle","Sensitivity to ocean acidification",
    "Early life history survival and settlement requirements","Population growth rate","Stock size/status","Prey specificity",
    "Salinity","Sea surface temperature","Precipitation","Air temperature","Ocean acidification","Currents","Sea level rise")
  fixed <- filter(analysis$models,model_framework=="region_fixed_lm")
  stopifnot(setequal(table_order,fixed$display_label))
  tab4 <- fixed %>% mutate(stars=case_when(q_value<.05~"**",p_value<.05~"*",TRUE~""),
    coefficient=paste0(ifelse(estimate!=0 & abs(estimate)<.0005,"<0.001",sprintf("%.3f",estimate)),stars)) %>%
    select(display_group,display_label,endpoint,coefficient) %>%
    pivot_wider(names_from=endpoint,values_from=coefficient) %>% arrange(match(display_label,table_order)) %>%
    select(display_group,display_label,all_of(endpoints$endpoint))
  save_table(tab4,file.path(tabs,"TableS4_coefficients.csv"))
}

write_table_s3 <- function(regional) {
  temp_id <- "absolute_theta_temperature"
  ids <- append(endpoints$endpoint, temp_id, after = match("absolute_theta", endpoints$endpoint) - 1L)
  s3 <- regional %>% mutate(id = if_else(predictor_id == "sensitivity_sensitivity_to_temperature", temp_id, endpoint))
  wide <- map_dfc(ids,function(key) {
    d <- filter(s3,id==key) %>% arrange(match(assessment_group,group_levels))
    stopifnot(identical(d$assessment_group, group_levels))
    cell <- ifelse(d$status!="ok",NA_character_,sprintf("%.3f (%s)", d$rho,
      ifelse(d$p_value < .001,"<0.001",sprintf("%.3f", d$p_value))))
    out <- tibble(cell); names(out) <- key
    if(key %in% c("historical_latitude","midcentury_projected",temp_id,"absolute_theta","absolute_msy_change")) {
      cover <- tibble(n_levels=ifelse(d$n>0,sprintf("%d [%d]",d$n,d$n_display_levels),NA_character_))
      names(cover) <- paste0(key,"_n_levels")
      out <- bind_cols(cover,out)
    }
    out
  })
  save_table(bind_cols(tibble(region=ifelse(group_levels=="Hawai'i Islands","Pacific Islands",
    unname(display_regions[group_levels]))),wide),file.path(results_dir,"tables","TableS3_correlations.csv"))
}
