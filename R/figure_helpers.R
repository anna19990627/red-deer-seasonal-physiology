# =============================================================================
# FIGURES AND EXPORTS HELPERS
# =============================================================================

# Place month labels at the middle of each month on a 365-day calendar.
annual_month_scale <- function(expand = ggplot2::expansion(mult = c(0.01, 0.01))) {
  month_breaks <- as.integer(format(
    as.Date(sprintf("2001-%02d-15", 1:12)), "%j"
  ))
  
  ggplot2::scale_x_continuous(
    breaks = month_breaks,
    labels = month.abb,
    limits = c(1, 365),
    expand = expand
  )
}

# Convert day of year to a readable date, wrapping at the year boundary.
format_annual_day <- function(doy) {
  date <- as.Date("2001-01-01") + ((round(doy) - 1) %% 365)
  paste(format(date, "%d"), month.abb[as.integer(format(date, "%m"))])
}

# Arrange the manuscript panels with matching widths, tags and spacing.
assemble_annual_panels <- function(p_hr, p_tb, tag_position = c(0.02, 0.98)) {
  tag_theme <- ggplot2::theme(
    plot.tag = ggplot2::element_text(face = "bold", size = 14),
    plot.tag.position = tag_position
  )
  
  core <- patchwork::wrap_plots(
    p_hr + ggplot2::labs(tag = "a") + tag_theme,
    p_tb + ggplot2::labs(tag = "b") + tag_theme,
    ncol = 2,
    widths = c(1, 1)
  )
  
  patchwork::wrap_plots(
    patchwork::plot_spacer(), core, patchwork::plot_spacer(),
    ncol = 1,
    heights = c(0.15, 0.70, 0.15)
  )
}

# Save a manuscript figure as a PDF and a 600-dpi TIFF.
# Figure dimensions are specified in millimetres.

save_manuscript_pair <- function(
    plot, folder, stem, pdf_device,
    tiff_device = NULL,
    width = 297, height = 210, ...
) {
  
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  
  pdf_file <- file.path(folder, paste0(stem, ".pdf"))
  tiff_file <- file.path(folder, paste0(stem, ".tiff"))
  
  ggplot2::ggsave(
    filename = pdf_file, plot = plot,
    width = width, height = height, units = "mm",
    device = pdf_device, bg = "white", ...
  )
  
  ggplot2::ggsave(
    filename = tiff_file, plot = plot,
    width = width, height = height, units = "mm",
    device = tiff_device,
    dpi = 600, compression = "lzw", bg = "white"
  )
  
  c(pdf_file, tiff_file)
}