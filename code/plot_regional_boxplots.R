draw_regional <- function(number, temperature_row = FALSE, export = TRUE) {
  selected <- if (number == 2) endpoints[1:5, ] else if(number==4) endpoints[6:7, ] else
    endpoints[match(productivity_endpoints, endpoints$endpoint), ]
  output_id <- if (temperature_row) "6_v2" else number
  if (temperature_row) {
    stopifnot(number == 6)
    selected <- bind_rows(mutate(selected[1, ], aggregate_predictor = "sensitivity_sensitivity_to_temperature"), selected)
  }
  regions <- if (number == 2) historical_group_levels else if (number == 4)
    setdiff(group_levels, "Hawai'i Islands") else group_levels[group_levels %in% inputs$grouped$productivity$assessment_group]
  width_mm <- 178
  core_height <- 21.7466658018541
  edge <- 2; right_edge <- 2.8; annotation <- 3.905; row_gap <- 2.5
  strip_labels <- display_regions[regions]
  strip_labels[c("Bering Sea", "US Northeast")] <- c("Eastern\nBering Sea", "Northeast\nU.S. Shelf")
  strip_labels["California Current"] <- "California\nCurrent"
  if (number == 2) strip_labels["Hawai'i Islands"] <- "Pacific\nIslands"
  plots <- list(); axes <- list(); all_data <- list(); fixed_heights <- numeric()
  measure_device()
  # Use the full overall-sensitivity sample to set both warming-effect axes.
  for (i in if (temperature_row) c(2L, 1L, 3L, 4L) else seq_len(nrow(selected))) {
    spec <- selected[i, ]
    by_temperature <- temperature_row && i == 1L
    is_theta <- spec$endpoint == "absolute_theta"
    data <- inputs$grouped[[spec$dataset]] %>% mutate(
      region = factor(assessment_group, levels = regions),
      score = if (by_temperature) temperature_display_class(.data[[spec$aggregate_predictor]]) else
        factor(score_levels[.data[[spec$aggregate_predictor]]], levels = score_levels),
      x = .data[[spec$raw_column]]) %>%
      filter(!is.na(region), !is.na(score), is.finite(x))
    specs <- if (by_temperature) theta_axes else map(regions, ~nice_axis(data$x[data$assessment_group == .x]))
    names(specs) <- regions
    if (temperature_row && i == 2L) theta_axes <- specs
    axis_table <- imap_dfr(specs, ~tibble(region = .y, axis_min = .x$minimum,
      axis_max = .x$maximum, tick_interval = .x$interval, axis_breaks = paste(.x$breaks, collapse = " | "),
      n_axis_breaks = length(.x$breaks), n = sum(data$assessment_group == .y))) %>%
      mutate(panel = LETTERS[i], endpoint = spec$endpoint,
        left_padding_tick_fraction = -axis_min/tick_interval,
        last_axis_break = map_dbl(specs, ~max(.x$breaks)),
        right_padding_tick_fraction = (axis_max-last_axis_break)/tick_interval)
    axes[[i]] <- axis_table
    anchors <- axis_table %>% select(region, axis_min, axis_max) %>%
      pivot_longer(c(axis_min, axis_max), values_to = "x") %>%
      mutate(region = factor(region, levels = regions), score = factor("Low", levels = score_levels))
    find_axis <- function(limits) {
      distance <- map_dbl(specs, ~sum(abs(c(.x$minimum, .x$maximum)-limits)))
      assert(min(distance) < 1e-6, "Cannot identify a regional axis.")
      which.min(distance)
    }
    breaks <- function(limits) specs[[find_axis(limits)]]$breaks
    if (number %in% c(2,4)) titles <- setNames(c("Historical absolute latitude shift (\u00b0)", "Historical absolute depth shift (m)",
       "Historical absolute southern range edge shift (\u00b0)", "Historical absolute northern range edge shift (\u00b0)",
       "Absolute change in the proportion of the area occupied (percentage points)",
       "Mid-century projected absolute centroid shift (km)",
       "Mid-century projected absolute thermal habitat availability change (%)"),endpoints$endpoint[1:7])
    x_title <- if (number %in% c(2,4)) unname(titles[spec$endpoint]) else if (is_theta)
      expression("Absolute warming effect ("*italic("\u03b8")*")") else paste0(spec$title, " (%)")
    tick_labels <- if(number %in% c(2,4))function(x)vapply(x,format,character(1),trim=TRUE,scientific=FALSE) else
      if(is_theta)scales::label_number(accuracy=.01) else scales::label_number(big.mark="")
    no_data <- axis_table %>% filter(n == 0) %>%
      mutate(region = factor(region, levels = regions), x = (axis_min+axis_max)/2,
             score = factor("High", levels = score_levels))
    p <- ggplot(data, aes(x, score)) +
      geom_blank(data = anchors, aes(x, score), inherit.aes = FALSE) +
      geom_boxplot(fill = "grey90", colour = "grey30", linewidth = .35, width = .55,
                   outlier.size = .8, orientation = "y") +
      geom_text(data = no_data, aes(x, score, label = "No matched\nrecords"),
                inherit.aes = FALSE, family = "Arial", size = 7/ggplot2::.pt, lineheight = 1.05) +
      facet_grid(cols = vars(region), scales = "free_x", drop = FALSE,
                 labeller = labeller(region = strip_labels)) +
      scale_x_continuous(breaks = breaks, expand = expansion(mult = 0),
        labels = tick_labels) +
      scale_y_discrete(drop = FALSE, expand = expansion(add = .6)) +
      labs(x = x_title, y = NULL) +
      theme_bw(base_size = 7, base_family = "Arial") +
      theme(text = element_text(family = "Arial", size = 7, colour = "black"),
        axis.text = element_text(size = 7, colour = "black"),
        axis.text.x = element_text(margin = margin(t = .5, unit = "mm")),
        axis.title.x = element_text(margin = margin(t = 1.2, unit = "mm")),
        axis.line = element_line(linewidth = .3, colour = "black"),
        axis.ticks = element_line(linewidth = .3), axis.ticks.length = unit(1,"mm"),
        panel.grid = element_blank(), panel.border = element_rect(colour = "grey50", linewidth = .25),
        strip.background = element_rect(fill = "grey88", colour = "grey50", linewidth = .3),
        strip.text = element_text(size = 7, face = "bold", lineheight = .95,
                                 margin = margin(1, .3, 1, .3, unit = "mm")),
        panel.spacing.x = unit(if(number==6) 2.8 else 2, "mm"), plot.margin = margin(0,0,0,0,unit="mm"))
    if (i > 1) p <- p + theme(strip.text.x = element_blank(), strip.background = element_blank())
    g <- ggplotGrob(p)
    panel <- grep("^panel-", g$layout$name)
    for (empty_region in which(axis_table$n == 0)) {
      empty_axis <- which(g$layout$name == paste0("axis-b-", empty_region))
      for (j in empty_axis) g$grobs[[j]] <- zeroGrob()
    }
    panel_row <- unique(g$layout$t[panel])
    g$heights[panel_row] <- unit(core_height, "mm")
    fixed_heights[i] <- sum(convertHeight(g$heights, "mm", valueOnly = TRUE))-core_height
    panel_cols <- unique(g$layout$l[panel])
    core_width <- (width_mm-edge-right_edge-annotation-sum(convertWidth(g$widths,"mm",valueOnly=TRUE)))/length(regions)
    g$widths[panel_cols] <- unit(core_width, "mm")
    label_geometry<-map_dfr(specs,function(a){
      labels<-tick_labels(a$breaks)
      widths<-vapply(labels,function(label)convertWidth(grobWidth(textGrob(label,gp=gpar(fontfamily="Arial",fontsize=7))),"mm",valueOnly=TRUE),numeric(1))
      centers<-(a$breaks-a$minimum)/(a$maximum-a$minimum)*core_width
      tibble(min_tick_label_gap_mm=min(diff(centers)-(head(widths,-1)+tail(widths,-1))/2),
        left_tick_label_overhang_mm=-min(centers-widths/2),
        right_tick_label_overhang_mm=max(centers+widths/2)-core_width,
        displayed_labels=paste(labels,collapse=" | "))
    })
    axes[[i]]<-bind_cols(axis_table,label_geometry)%>%mutate(
      next_facet_label_gap_mm=if(number==6)2.8 else 2,
      next_facet_label_gap_mm=next_facet_label_gap_mm-right_tick_label_overhang_mm-lead(left_tick_label_overhang_mm))
    if (temperature_row) axes[[i]]$facet_width_mm <- core_width
    assert(all(label_geometry$min_tick_label_gap_mm>0),"Regional tick labels overlap")
    assert(all(axes[[i]]$next_facet_label_gap_mm>0,na.rm=TRUE),"Adjacent regional tick labels overlap")
    plots[[i]] <- g
    all_data[[i]] <- data %>% mutate(endpoint = spec$endpoint, panel = LETTERS[i])
    if (temperature_row) all_data[[i]] <- all_data[[i]] %>%
      mutate(score = as.character(score), score_value = .data[[spec$aggregate_predictor]],
             predictor_id = spec$aggregate_predictor)
  }
  dev.off()
  heights <- fixed_heights+core_height
  height_mm <- 2*edge+sum(heights)+(length(heights)-1)*row_gap
  tops <- height_mm-edge-c(0, head(cumsum(heights+row_gap),-1))
  boxes <- bind_rows(all_data) %>% select(endpoint, panel, empirical_record_id, cva_assessment_id,
    species, assessment_group, region, reference, any_of(c("DatasetCode", "morley_projection_id", "stock_id")), score, x,
    any_of(if (temperature_row) c("predictor_id", "score_value") else character()))
  if (temperature_row) {
    same_axis <- c("region", "axis_min", "axis_max", "axis_breaks", "displayed_labels", "facet_width_mm")
    stopifnot(identical(axes[[1]][same_axis], axes[[2]][same_axis]),
              identical(as.integer(table(boxes$panel)), c(76L, 84L, 84L, 84L)),
              all(between(all_data[[1]]$score_value, 1, 4)))
    save_table(bind_rows(axes), out(output_id, "axes.csv"))
  }
  save_table(boxes, out(output_id, "plot_data.csv"))
  assert(all(bind_rows(axes)$right_padding_tick_fraction >= .2 - 1e-8), "Insufficient right-axis padding.")
  if (export) export_regional(number, width_mm, height_mm, environment())
}

