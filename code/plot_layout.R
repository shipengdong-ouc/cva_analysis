score_title_x_mm <- 3.016
panel_labels <- setNames(paste0("(", letters[1:5], ")"), LETTERS[1:5])
# Optical offsets for Arial Bold at 600 dpi.
tag_optical_x_offset_mm <- -3 * 25.4 / 600
tag_optical_y_offset_mm <- 14 * 25.4 / 600
find_tick_text <- function(g, label) {
  if (inherits(g, "text") && label %in% as.character(g$label)) return(list(g))
  children <- c(if (!is.null(g$grobs)) g$grobs else list(),
                if (!is.null(g$children)) as.list(g$children) else list())
  unlist(lapply(children, find_tick_text, label = label), recursive = FALSE)
}

tick_bounds <- function(plot, label = "Very high") {
  axis_index <- which(plot$layout$name == "axis-l-1")
  assert(length(axis_index) == 1, "Missing left score axis.")
  ticks <- find_tick_text(plot$grobs[[axis_index]], label)
  assert(length(ticks) == 1, "Expected one score-label text grob.")
  tick <- ticks[[1]]
  listing <- grid.ls(print = FALSE, viewports = TRUE)
  hit <- which(listing$name == tick$name)
  assert(length(hit) == 1, "Rendered score-label viewport is ambiguous.")
  components <- strsplit(listing$vpPath[hit], "::", fixed = TRUE)[[1]]
  components <- components[components != "ROOT"]
  upViewport(0)
  downViewport(do.call(vpPath, as.list(components)))
  j <- match(label, tick$label)
  tick$label <- tick$label[j]
  tick$x <- tick$x[if (length(tick$x) == 1) 1 else j]
  tick$y <- tick$y[if (length(tick$y) == 1) 1 else j]
  upper_left <- deviceLoc(grobX(tick, 180), grobY(tick, 90), valueOnly = TRUE)
  lower_right <- deviceLoc(grobX(tick, 0), grobY(tick, 270), valueOnly = TRUE)
  upViewport(0)
  c(left = upper_left$x, top = upper_left$y,
    right = lower_right$x, bottom = lower_right$y) * 25.4
}


export_regional <- function(number, width_mm, height_mm, geometry) {
  label_rows <- list()
  draw <- function() {
    for (i in seq_along(geometry$plots)) {
      bottom <- geometry$tops[i] - geometry$heights[i]
      pushViewport(viewport(name = paste0("Figure", number, "_row_", LETTERS[i]),
        x = unit(geometry$edge + geometry$annotation, "mm"), y = unit(bottom, "mm"),
        just = c("left", "bottom"),
        width = unit(width_mm - geometry$edge - geometry$right_edge - geometry$annotation, "mm"),
        height = unit(geometry$heights[i], "mm"), clip = "off"))
      grid.draw(geometry$plots[[i]])
      grid.force()
      bounds <- tick_bounds(geometry$plots[[i]])
      optical_offset <- tag_optical_x_offset_mm
      tag <- textGrob(panel_labels[[LETTERS[i]]],
        x = unit(bounds["left"] + optical_offset, "mm"),
        y = unit(bounds["top"] + 2 + tag_optical_y_offset_mm, "mm"),
        just = c("left", "bottom"),
        gp = gpar(fontfamily = "Arial", fontsize = 8, fontface = "bold"))
      grid.draw(tag)
      label_rows[[i]] <<- tibble(panel = LETTERS[i], panel_label = panel_labels[[LETTERS[i]]],
        endpoint = geometry$selected$endpoint[i],
        very_high_left_mm = bounds["left"], very_high_right_mm = bounds["right"],
        very_high_top_mm = bounds["top"], very_high_bottom_mm = bounds["bottom"],
        tag_left_mm = convertX(grobX(tag, 180), "mm", valueOnly = TRUE),
        tag_right_mm = convertX(grobX(tag, 0), "mm", valueOnly = TRUE),
        tag_bottom_mm = convertY(grobY(tag, 270), "mm", valueOnly = TRUE),
        tag_top_mm = convertY(grobY(tag, 90), "mm", valueOnly = TRUE),
        panel_tag_font_pt = 8, optical_x_adjustment_mm = optical_offset,
        optical_y_adjustment_mm = tag_optical_y_offset_mm)
      if (number == 6) grid.text(if (geometry$temperature_row && i == 1L) "Sensitivity to temperature" else
        if (geometry$selected$endpoint[i] == "absolute_theta") "Sensitivity score" else "Vulnerability score",
        x = unit(score_title_x_mm, "mm"), y = unit(bottom + geometry$heights[i] / 2, "mm"),
        rot = 90, gp = gpar(fontfamily = "Arial", fontsize = 7))
    }
    if (number %in% c(2,4)) grid.text("Potential for distribution change",
      x = unit(score_title_x_mm, "mm"), y = unit(height_mm / 2, "mm"),
      rot = 90, gp = gpar(fontfamily = "Arial", fontsize = 7))
  }
  save_graphic(geometry$output_id, width_mm, height_mm, draw)
  positions <- bind_rows(label_rows) %>% mutate(
    alignment_error_mm = tag_left_mm - optical_x_adjustment_mm - very_high_left_mm,
    clear_gap_mm = tag_bottom_mm - optical_y_adjustment_mm - very_high_top_mm)
  assert(all(abs(positions$alignment_error_mm) < 1e-8), "Panel tag alignment failed.")
  assert(all(abs(positions$clear_gap_mm - 2) < 1e-8), "Panel tag clear gap failed.")
}

export_forest <- function(number, width_mm, height_mm, geometry) {
  compact_ticks <- function(grob) {
    if (inherits(grob, "text")) {
      values <- suppressWarnings(as.numeric(grob$label))
      if (length(values) && all(is.finite(values))) grob$label <- vapply(values, format,
        character(1), trim = TRUE, scientific = FALSE)
    }
    if (!is.null(grob$grobs)) grob$grobs <- lapply(grob$grobs, compact_ticks)
    if (!is.null(grob$children)) for (j in seq_along(grob$children)) grob$children[[j]] <- compact_ticks(grob$children[[j]])
    grob
  }
  g <- geometry$g
  for (j in grep("^axis-b",g$layout$name)) g$grobs[[j]] <- compact_ticks(g$grobs[[j]])
  geometry$g <- g
  measure_device()
  fixed_width <- sum(convertWidth(g$widths,"mm",valueOnly = TRUE))
  panel_width <- (width_mm-4-fixed_width)/nrow(geometry$bounds)
  label_audit <- map_dfr(seq_len(nrow(geometry$bounds)),function(i) {
    a <- geometry$bounds[i, ]; ticks <- a$breaks[[1]]
    labels <- vapply(ticks,format,character(1),trim = TRUE,scientific = FALSE)
    widths <- vapply(labels,function(label) convertWidth(grobWidth(textGrob(label,
      gp = gpar(fontfamily = "Arial",fontsize = 7))),"mm",valueOnly = TRUE),numeric(1))
    centers <- (ticks+a$bound)/(2*a$bound)*panel_width
    tibble(endpoint = a$endpoint, panel_width_mm = panel_width,
      min_tick_label_gap_mm = min(diff(centers)-(head(widths,-1)+tail(widths,-1))/2),
      displayed_labels = paste(labels,collapse = " | "))
  })
  dev.off()
  assert(all(label_audit$min_tick_label_gap_mm > 0), "Forest horizontal tick labels overlap.")
  panels <- geometry$g$layout %>% filter(grepl("^panel-", name)) %>%
    filter(t == max(t)) %>% arrange(l)
  stopifnot(nrow(panels) == length(geometry$ids))
  labels <- paste0("(", letters[seq_len(nrow(panels))], ")")
  draw_labeled <- function() {
    pushViewport(viewport(x = unit(2, "mm"), y = unit(2, "mm"),
      width = unit(width_mm - 4, "mm"), height = unit(height_mm - 4, "mm"),
      just = c("left", "bottom"), clip = "off"))
    grid.draw(geometry$g)
    upViewport()
    grid.force()
    for (i in seq_len(nrow(panels))) {
      panel <- panels[i, ]
      seekViewport(paste0(panel$name, ".", panel$t, "-", panel$l, "-", panel$b, "-", panel$r))
      lower <- deviceLoc(unit(0, "npc"), unit(0, "npc"), valueOnly = TRUE)
      upper <- deviceLoc(unit(1, "npc"), unit(1, "npc"), valueOnly = TRUE)
      upViewport(0)
      left <- lower$x * 25.4; bottom <- lower$y * 25.4
      right <- upper$x * 25.4; top <- upper$y * 25.4
      optical_x <- tag_optical_x_offset_mm
      optical_y <- tag_optical_y_offset_mm
      tag <- textGrob(labels[i], x = unit(left + .8 + optical_x, "mm"),
        y = unit(bottom + .8 + optical_y, "mm"), just = c("left", "bottom"),
        gp = gpar(fontfamily = "Arial", fontsize = 8, fontface = "bold"))
      grid.draw(tag)
      tag_left <- convertX(grobX(tag, 180), "mm", valueOnly = TRUE)
      tag_right <- convertX(grobX(tag, 0), "mm", valueOnly = TRUE)
      tag_bottom <- convertY(grobY(tag, 270), "mm", valueOnly = TRUE) - optical_y
      tag_top <- convertY(grobY(tag, 90), "mm", valueOnly = TRUE)
      rows <- geometry$grid_data %>% filter(as.character(endpoint) == geometry$ids[i],
        as.character(display_group) == "Exposure subscores") %>% arrange(family_display_rank)
      bound <- geometry$bounds$bound[match(geometry$ids[i], geometry$bounds$endpoint)]
      rows <- rows %>% mutate(
        ci_left_mm = left + (conf_low + bound) / (2 * bound) * (right - left),
        ci_right_mm = left + (conf_high + bound) / (2 * bound) * (right - left),
        center_y_mm = top - (family_display_rank - .5) / n() * (top - bottom),
        point_center_x_mm = left + (estimate + bound) / (2 * bound) * (right - left),
        vertical_clearance_mm = pmax(tag_bottom - center_y_mm - .85, center_y_mm - .85 - tag_top),
        horizontal_clearance_mm = pmax(pmin(ci_left_mm, point_center_x_mm - .85) - tag_right,
          tag_left - pmax(ci_right_mm, point_center_x_mm + .85)),
        intentional_blank = is.na(estimate),
        clear_of_tag = intentional_blank | vertical_clearance_mm > .3 | horizontal_clearance_mm > .3)
      assert(all(rows$clear_of_tag), "A label could overlap an estimate or CI.")
    }
  }
  save_graphic(number, width_mm, height_mm, draw_labeled)
}

export_direction <- function(number, width_mm, height_mm, draw) {
  frame <- environment(draw)
  draw_labeled <- function() {
    draw()
    upViewport(0)
    for (i in seq_along(direction_endpoints)) {
      left <- frame$vertical[2*i-1]/frame$ppmm
      top <- height_mm - frame$horizontal[1]/frame$ppmm
      tag <- textGrob(paste0("(", letters[i], ")"),
        x = unit(left + 1 + tag_optical_x_offset_mm, "mm"), y = unit(top - 1, "mm"),
        just = c("left", "top"), gp = gpar(fontfamily = "Arial", fontsize = 8, fontface = "bold"))
      grid.draw(tag)
    }
  }
  save_graphic(number, width_mm, height_mm, draw_labeled)
}
