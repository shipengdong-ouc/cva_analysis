write_productivity_v2_caption <- function() {
  writeLines(c("Figure 6 V2 | Warming effects and MSY changes in relation to CVA sensitivity and vulnerability.", "",
    paste("Within each assessment group, panels (a) and (b) show the absolute warming effect using the same horizontal scale.",
          "Panel (a) groups 76 stocks by mean temperature sensitivity score using midpoint cutoffs for display (Spencer et al., 2019, p. 3961). Scores at 1.5, 2.5 and 3.5 enter the higher category. Counts are Low (15), Moderate (54), High (7) and Very high (0); eight stocks lack scores. The continuous scores are retained in the models.",
          "Panel (b) groups stocks by overall CVA sensitivity. Panels (c) and (d) show historical and projected absolute MSY changes (%) by overall CVA vulnerability.",
          "Panels (b) to (d) each include all 84 stocks. Boxes show the median and interquartile range; whiskers extend to the most extreme observations within 1.5 interquartile ranges of the box, and points beyond the whiskers are outliers.",
          "Historical MSY change compares 2001 to 2010 with 1930 to 1939; projected MSY change compares 2046 to 2055 with 2016 to 2025.")),
    file.path(caption_dir, "Figure6_v2_caption.md"))
}

write_figure_captions <- function(analysis) {
  write_productivity_v2_caption()
  captions <- c(
    "Five historical responses by CVA potential for distribution change. Shifts in latitude and range edges are in degrees, depth in metres and area occupied in percentage points. Boxes show the median and quartiles; whiskers extend to 1.5 times the interquartile range.",
    "Region-adjusted associations with five historical responses. Points and lines show a coefficient per predictor SD and its 95% confidence interval on the log1p response scale. Bold attributes contribute to potential for distribution change.",
    "Projected absolute centroid shift (km) and thermal habitat availability change (%) by potential for distribution change. The 122 regional assessment matches use RCP 8.5 for 2041 to 2060 relative to 2007 to 2020.",
    "Region-adjusted associations with projected centroid and thermal habitat availability changes. Independent records (115 before predictor-specific exclusions) enter the models once. Coefficients and their 95% confidence intervals use log1p changes per predictor SD; rows follow the historical forest plot.")
  for (i in seq_along(captions)) writeLines(captions[i],file.path(caption_dir,paste0("Figure",i+1,"_caption.md")))

  fmt <- function(x, digits = 4) ifelse(is.na(x), "NA", formatC(x, digits = digits, format = "g"))
  captions <- list(
    `6` = c("Figure 6 | Expert sensitivity and vulnerability scores across updated absolute productivity responses.",
      "Panel (a) shows absolute warming effect (theta) against sensitivity; panels (b) and (c) show historical and mid-century projected absolute MSY change (%) against vulnerability. All three panels contain the same 84 stocks across six assessment groups. Boxes show medians and interquartile ranges, whiskers extend to 1.5 times the interquartile range, and points represent outliers. Empty CVA levels remain visible. Regional axes have independent ranges and nonnegative ticks with padding at both ends. Absolute values describe response magnitude. Historical MSY compares 2001 to 2010 relative to 1930 to 1939; projected MSY compares 2046 to 2055 relative to 2016 to 2025. The projected workbook does not specify a climate scenario or GCM ensemble. Regional Spearman results are supplied separately."),
    `7` = c("Figure 7 | Region-adjusted associations of CVA scores and attributes with updated absolute productivity responses.",
      "Panel (a) displays 13 absolute warming effect models; panels (b) and (c) each display 22 models for historical and mid-century projected absolute MSY change. Black points and horizontal lines show region fixed-effects coefficients and 95% confidence intervals. Predictors are standardized within complete cases; responses remain in raw absolute units. The shared grid contains 22 predictors and nine intentional blanks in the left panel. Overall score order is vulnerability, exposure and sensitivity. Sensitivity attributes follow descending absolute theta coefficients; exposure factors follow descending historical absolute MSY coefficients. All three panels share that order. Independent symmetric axes each display five ticks. Theta and MSY coefficients have different response units. BH correction is performed within each endpoint and predictor family; all P and q values and paired LMM results are supplied in tables. Historical MSY compares 2001 to 2010 relative to 1930 to 1939; projected MSY compares 2046 to 2055 relative to 2016 to 2025. See manuscript Table S7 for climate model information."),
    `8` = c("Figure 8 | Regional composition of correspondence between expected climate impacts and updated productivity response categories.",
      paste("Each matrix contains 82 stocks; RKCRABBB and RKCRABPI are excluded for missing CVA direction. Panel (a) uses warming effect (theta), panel (b) uses signed historical MSY change, and panel (c) uses signed projected MSY change.",
        direction_neutral_description,
        "These thresholds do not indicate statistical nonsignificance. Equal-sized points show stocks, colors show assessment groups, and upper-right labels report cell counts including zero. Light-grey diagonal cells indicate concordance. Stock positions follow deterministic region and frozen record-ID ordering. Colors describe composition without statistical adjustment. Historical MSY compares 2001 to 2010 relative to 1930 to 1939; projected MSY compares 2046 to 2055 relative to 2016 to 2025. See manuscript Table S7 for climate model information."),
      paste(sprintf("%s Fisher Monte Carlo P = %s, q = %s (n = %d; 10,000 simulations; seed 1501).",
        analysis$fisher$endpoint, fmt(analysis$fisher$p_value), fmt(analysis$fisher$q_value), analysis$fisher$n), collapse = " "),
      paste(sprintf("%s: %s = %d/%d (%.1f%%).", analysis$agreement$endpoint,
        analysis$agreement$correspondence, analysis$agreement$n, expected_direction_n,
        100 * analysis$agreement$proportion), collapse = " ")))
  for (number in names(captions)) writeLines(paste(captions[[number]], collapse = "\n\n"),
    file.path(caption_dir, paste0("Figure", number, "_caption.md")))
}
