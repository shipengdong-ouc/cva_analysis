figure_index <- function() {
  # Plot IDs refer to the existing data tables; figure numbers follow the manuscript.
  tribble(
    ~plot_id, ~figure, ~manuscript, ~stem, ~plot_data,
    "1_v2", "1", "Figure 1", "Figure1_cva_management_applications", "plot_data/Figure1_v2_matrix_cells.csv",
    "2", "2", "Figure 2", "Figure2_historical_distribution_metrics", "plot_data/Figure2_plot_data.csv",
    "3", "3", "Figure 3", "Figure3_historical_cva_score_associations", "plot_data/Figure3_plot_grid.csv",
    "4", "4", "Figure 4", "Figure4_midcentury_projected_distribution_metrics", "plot_data/Figure4_plot_data.csv",
    "6_v2", "5", "Figure 5", "Figure5_absolute_productivity_responses", "plot_data/Figure6_v2_plot_data.csv",
    "8", "6", "Figure 6", "Figure6_productivity_direction_by_region", "plot_data/Figure8_plot_data.csv",
    "5", "ED1", "Extended Data Figure 1", "Extended_Data_Figure1_projected_cva_score_associations", "plot_data/Figure5_plot_grid.csv",
    "7", "ED2", "Extended Data Figure 2", "Extended_Data_Figure_2_absolute_productivity_associations", "plot_data/Figure7_plot_grid.csv",
    "S1", "ED3", "Extended Data Figure 3", "Extended_Data_Figure_3_cva_exposure_factors", "plot_data/matrix_cells.csv"
  ) %>% mutate(tiff = file.path("figures", paste0(stem, ".tiff")),
               png = file.path("figures", paste0(stem, ".png")),
               pdf = file.path("figures", paste0(stem, ".pdf")))
}

out <- function(number, suffix) file.path(plot_dir, paste0("Figure", number, "_", suffix))
save_graphic <- function(number, width_mm, height_mm, draw) {
  assert(height_mm <= 170, "Figure exceeds the maximum height.")
  fig <- figures[figures$plot_id == as.character(number), ]
  assert(nrow(fig) == 1L, paste("Missing or duplicated plot ID:", number))
  pdf_pages[[fig$figure]] <<- c(width_mm = width_mm, height_mm = height_mm)
  for (format in c("png", "tiff", "pdf")) {
    path <- fig[[format]]
    if (format == "tiff") tiff(path, width = width_mm, height = height_mm, units = "mm",
      res = 600, compression = "lzw", type = "cairo", family = "Arial")
    else if (format == "pdf") grDevices::cairo_pdf(path, width = width_mm / 25.4, height = height_mm / 25.4,
      family = "Arial", bg = "white", fallback_resolution = 600)
    else png(path, width = width_mm, height = height_mm, units = "mm", res = 600,
      type = "cairo", family = "Arial", bg = "white")
    grid.newpage(); draw(); dev.off()
  }
  image <- readPNG(fig$png)
  mask <- apply(image[, , 1:3], c(1,2), min) < .985
  rows <- which(rowSums(mask) > 0); cols <- which(colSums(mask) > 0)
  margins <- c(top = min(rows)-1, bottom = nrow(mask)-max(rows),
               left = min(cols)-1, right = ncol(mask)-max(cols))*25.4/600
  assert(all(margins >= 1.5), paste("A figure has unsafe content margins:", paste(round(margins,2), collapse=", ")))
  message(fig$manuscript, ": ", width_mm, " x ", round(height_mm,2),
          " mm; margins ", paste(round(margins,2), collapse = ", "))
}
measure_device <- function() png(tempfile("validation-measure-", fileext = ".png"),
  width = 178, height = 130, units = "mm", res = 600, type = "cairo", family = "Arial")
nice_axis <- function(values, n = 4, round_up = TRUE) {
  maximum <- max(c(0, values), na.rm = TRUE)
  if (maximum == 0) maximum <- 1
  power <- 10^floor(log10(maximum/3))
  candidates <- c(1,1.5,2,2.5,3,4,5,6,8,10)*power
  interval <- if(round_up)min(candidates[candidates >= maximum/3]) else max(candidates[candidates <= maximum/3])
  breaks <- (0:3)*interval
  interval <- breaks[2]-breaks[1]
  list(breaks = breaks, minimum = -.2*interval, maximum = max(maximum, max(breaks))+.2*interval,
       interval = interval)
}

