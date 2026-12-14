# =============================================================================
# TEMPORAL FIGURES AND EXPORTS
# =============================================================================
# Visualise annual physiology, annual variation in diel amplitude and the
# annual-average diel rhythm. Supplementary figures include descriptive
# summaries from temporal_observations.R.

# 1. Shared plotting utilities ------------------------------------------------

# Place month labels at the middle of each month on a 365-day calendar.
temporal_month_scale <- function(expand = ggplot2::expansion(mult = c(0.01, 0.01))) {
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
format_temporal_day <- function(doy) {
  date <- as.Date("2001-01-01") + ((round(doy) - 1) %% 365)
  paste(format(date, "%d"), month.abb[as.integer(format(date, "%m"))])
}

# Split transition periods that cross New Year across the plot edges.
split_temporal_band <- function(xmin, xmax) {
  if (!all(is.finite(c(xmin, xmax))) || xmax < xmin) {
    return(tibble::tibble(xmin = numeric(), xmax = numeric()))
  }
  
  start <- ((xmin - 1) %% 365) + 1
  end <- start + (xmax - xmin)
  
  tibble::tibble(
    xmin = pmax(1, c(start, start - 365)),
    xmax = pmin(365, c(end, end - 365))
  ) |>
    dplyr::filter(xmax > xmin)
}

# Use consistent styling while retaining the original figure-specific sizes.
theme_temporal <- function(style = c("manuscript", "supplement", "mean_diel")) {
  style <- match.arg(style)
  
  if (style == "mean_diel") {
    return(
      ggplot2::theme_classic(base_size = 12) +
        ggplot2::theme(
          axis.text = ggplot2::element_text(colour = "black"),
          panel.grid.major.y = ggplot2::element_line(
            colour = "grey88", linewidth = 0.3
          )
        )
    )
  }
  
  supplement <- style == "supplement"
  
  ggplot2::theme_classic(base_size = if (supplement) 13 else 11) +
    ggplot2::theme(
      axis.title = ggplot2::element_text(size = if (supplement) 13 else 11.5),
      axis.text = ggplot2::element_text(
        size = if (supplement) 11 else 10.2, colour = "black"
      ),
      axis.line = ggplot2::element_line(
        linewidth = if (supplement) 0.5 else 0.48, colour = "black"
      ),
      axis.ticks = ggplot2::element_line(
        linewidth = if (supplement) 0.4 else 0.42, colour = "black"
      ),
      panel.grid.major.y = ggplot2::element_line(
        colour = "grey88", linewidth = if (supplement) 0.3 else 0.32
      ),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )
}

# Arrange the manuscript panels with matching widths, tags and spacing.
assemble_temporal_panels <- function(p_hr, p_tb, tag_position = c(0.02, 0.98)) {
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

# Save a manuscript figure as an A4 landscape PDF and a 600-dpi TIFF.
# Retain the figure-specific graphics devices; ... supplies PDF options only.
save_temporal_manuscript_pair <- function(
    plot, folder, stem, pdf_device, tiff_device = NULL, ...
) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  pdf_file <- file.path(folder, paste0(stem, ".pdf"))
  tiff_file <- file.path(folder, paste0(stem, ".tiff"))
  
  ggplot2::ggsave(
    filename = pdf_file, plot = plot,
    width = 297, height = 210, units = "mm",
    device = pdf_device, bg = "white", ...
  )
  
  ggplot2::ggsave(
    filename = tiff_file, plot = plot,
    width = 297, height = 210, units = "mm",
    device = tiff_device, dpi = 600, compression = "lzw", bg = "white"
  )
  
  c(pdf_file, tiff_file)
}


# 2. Annual physiology --------------------------------------------------------

# Draw a common panel using response-specific curves and annotations.
plot_temporal_annual_panel <- function(curve, bands, points, phase_labels,
                                       y_label, span) {
  ggplot2::ggplot(curve, ggplot2::aes(doy, fit)) +
    ggplot2::geom_rect(
      data = bands,
      ggplot2::aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
      inherit.aes = FALSE, fill = "grey70", alpha = 0.18
    ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = lower, ymax = upper), fill = "grey75", alpha = 0.40
    ) +
    ggplot2::geom_line(linewidth = 1.10) +
    ggplot2::geom_point(data = points, size = 2.6) +
    ggplot2::geom_segment(
      data = points,
      ggplot2::aes(xend = label_x, yend = label_y),
      linewidth = 0.32, colour = "grey35"
    ) +
    ggplot2::geom_label(
      data = points,
      ggplot2::aes(x = label_x, y = label_y, label = label),
      size = 3.2, lineheight = 0.93, fill = "white", alpha = 0.94,
      linewidth = 0
    ) +
    ggplot2::geom_text(
      data = phase_labels,
      ggplot2::aes(x, y, label = label),
      inherit.aes = FALSE, size = 2.9, lineheight = 0.86,
      vjust = 1, fontface = "bold"
    ) +
    temporal_month_scale(expand = c(0.01, 0)) +
    ggplot2::scale_y_continuous(
      name = y_label, expand = ggplot2::expansion(mult = c(0, 0))
    ) +
    ggplot2::labs(x = "Month") +
    ggplot2::coord_cartesian(
      ylim = c(min(curve$lower) - 0.055 * span,
               max(curve$upper) + 0.13 * span),
      clip = "off"
    ) +
    theme_temporal("manuscript") +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 11.5, face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(size = 10.2, hjust = 0.5),
      plot.margin = ggplot2::margin(10, 12, 10, 10)
    )
}

# Combined annual HR and TB manuscript figure.
make_temporal_annual_figure <- function(hr_metrics, bt_metrics) {
  
  # Heart rate: prepare the fitted curve and its transition periods.
  hr_curve <- hr_metrics$curve
  hr_span <- diff(range(c(hr_curve$lower, hr_curve$upper)))
  
  hr_bands <- dplyr::bind_rows(
    split_temporal_band(hr_metrics$spring_20, hr_metrics$spring_80) |>
      dplyr::mutate(label = "Spring activation"),
    split_temporal_band(hr_metrics$post_20, hr_metrics$post_80) |>
      dplyr::mutate(label = "Post-peak decline"),
    split_temporal_band(hr_metrics$winter_20, hr_metrics$winter_80) |>
      dplyr::mutate(label = "Winter downregulation")
  )
  
  # Label the annual minimum, spring peak and autumn shoulder.
  hr_points <- tibble::tibble(
    doy = c(hr_metrics$minimum_day, hr_metrics$maximum_day, hr_metrics$turning_day),
    fit = c(hr_metrics$minimum_value, hr_metrics$maximum_value, hr_metrics$turning_value),
    label = c(
      paste0("Winter minimum\n", round(hr_metrics$minimum_value, 1), " bpm; ",
             format_temporal_day(hr_metrics$minimum_day)),
      paste0("Spring peak\n", round(hr_metrics$maximum_value, 1), " bpm; ",
             format_temporal_day(hr_metrics$maximum_day)),
      paste0("Autumn shoulder\n", round(hr_metrics$turning_value, 1), " bpm; ",
             format_temporal_day(hr_metrics$turning_day))
    ),
    label_x = c(hr_metrics$minimum_day + 5,
                hr_metrics$maximum_day + 60,
                hr_metrics$turning_day + 70),
    label_y = c(hr_metrics$minimum_value + 0.220 * hr_span,
                hr_metrics$maximum_value + 0.001 * hr_span,
                hr_metrics$turning_value + 0.105 * hr_span)
  )
  
  # Label the duration of each seasonal transition above the curve.
  hr_phase_labels <- tibble::tibble(
    x = c(
      ((mean(c(hr_metrics$spring_20, hr_metrics$spring_80)) - 5 - 1) %% 365) + 1,
      ((mean(c(hr_metrics$post_20, hr_metrics$post_80)) + 6 - 1) %% 365) + 1,
      ((mean(c(hr_metrics$winter_20, hr_metrics$winter_80)) - 1) %% 365) + 1
    ),
    y = max(hr_curve$upper) + 0.095 * hr_span,
    label = c(
      paste0("Spring activation\n", round(hr_metrics$spring_80 - hr_metrics$spring_20), " d"),
      paste0("Post-peak decline\n", round(hr_metrics$post_80 - hr_metrics$post_20), " d"),
      paste0("Winter downregulation\n", round(hr_metrics$winter_80 - hr_metrics$winter_20), " d")
    )
  )
  
  # Keep labels within the plot and separate close transition labels.
  hr_points$label_x <- pmax(35, pmin(330, hr_points$label_x))
  hr_points <- hr_points[is.finite(hr_points$doy), ]
  hr_phase_labels <- hr_phase_labels[is.finite(hr_phase_labels$x), ]
  if (nrow(hr_phase_labels) > 1L && any(diff(sort(hr_phase_labels$x)) < 65)) {
    hr_phase_labels$x <- seq(65, 300, length.out = nrow(hr_phase_labels))
  }
  
  p_hr_annual <- plot_temporal_annual_panel(
    hr_curve, hr_bands, hr_points, hr_phase_labels, "Heart rate (bpm)", hr_span
  )
  
  # Rumen temperature: prepare the fitted curve and its transition periods.
  bt_curve <- bt_metrics$curve
  bt_span <- diff(range(c(bt_curve$lower, bt_curve$upper)))
  
  bt_bands <- dplyr::bind_rows(
    split_temporal_band(bt_metrics$spring_20, bt_metrics$spring_80) |>
      dplyr::mutate(label = "Spring transition"),
    split_temporal_band(bt_metrics$autumn_20, bt_metrics$autumn_80) |>
      dplyr::mutate(label = "Autumn transition")
  )
  
  # Label the annual minimum and maximum.
  bt_points <- tibble::tibble(
    doy = c(bt_metrics$minimum_day, bt_metrics$maximum_day),
    fit = c(bt_metrics$minimum_value, bt_metrics$maximum_value),
    label = c(
      paste0("Annual minimum\n", round(bt_metrics$minimum_value, 2), " °C; ",
             format_temporal_day(bt_metrics$minimum_day)),
      paste0("Annual maximum\n", round(bt_metrics$maximum_value, 2), " °C; ",
             format_temporal_day(bt_metrics$maximum_day))
    ),
    label_x = c(bt_metrics$minimum_day + 20, bt_metrics$maximum_day + 15),
    label_y = c(bt_metrics$minimum_value + 0.28 * bt_span,
                bt_metrics$maximum_value - 0.3 * bt_span)
  )
  
  # Label the duration of the spring and autumn transitions.
  bt_phase_labels <- tibble::tibble(
    x = c(
      ((mean(c(bt_metrics$spring_20, bt_metrics$spring_80)) - 1) %% 365) + 1,
      ((mean(c(bt_metrics$autumn_20, bt_metrics$autumn_80)) - 1) %% 365) + 1
    ),
    y = max(bt_curve$upper) + 0.095 * bt_span,
    label = c(
      paste0("Spring transition\n", round(bt_metrics$spring_80 - bt_metrics$spring_20), " d"),
      paste0("Autumn transition\n", round(bt_metrics$autumn_80 - bt_metrics$autumn_20), " d")
    )
  )
  
  bt_points$label_x <- pmax(35, pmin(330, bt_points$label_x))
  bt_points <- bt_points[is.finite(bt_points$doy), ]
  bt_phase_labels <- bt_phase_labels[is.finite(bt_phase_labels$x), ]
  
  p_bt_annual <- plot_temporal_annual_panel(
    bt_curve, bt_bands, bt_points, bt_phase_labels, "Rumen temperature (°C)", bt_span
  )
  
  # Combine the panels using the original annual-figure tag positions.
  assemble_temporal_panels(p_hr_annual, p_bt_annual, tag_position = c(0.01, 0.99))
}

# Export the annual manuscript figure.
save_temporal_annual_figure <- function(plot) {
  save_temporal_manuscript_pair(
    plot, folder = "outputs/temporal_figures", stem = "seasonal_physiology",
    pdf_device = grDevices::cairo_pdf
  )
}

# Supplementary annual figure with descriptive observations and fitted values.
plot_temporal_observed_supplement <- function(
    dat, predictions, y_label = "Heart rate (bpm)", min_hours = 18L
) {
  observed <- summarise_temporal_observations(dat, min_hours = min_hours)
  
  # Check that the predictions cover the complete annual cycle.
  required <- c("doy", "fit", "lower", "upper")
  missing <- setdiff(required, names(predictions))
  if (length(missing) > 0L) {
    stop("Missing annual prediction columns: ", paste(missing, collapse = ", "))
  }
  if (nrow(predictions) != 365L ||
      !identical(as.integer(predictions$doy), 1:365) ||
      any(!is.finite(as.matrix(predictions[c("fit", "lower", "upper")])))) {
    stop("Expected 365 valid, ordered standardised annual predictions.")
  }
  
  # The observed points are descriptive, not model-adjusted.
  ggplot2::ggplot() +
    ggplot2::geom_point(
      data = observed, ggplot2::aes(x = doy, y = y_obs),
      colour = "grey45", alpha = 0.28, size = 0.75
    ) +
    ggplot2::geom_ribbon(
      data = predictions, ggplot2::aes(x = doy, ymin = lower, ymax = upper),
      fill = "grey75", alpha = 0.40
    ) +
    ggplot2::geom_line(
      data = predictions, ggplot2::aes(x = doy, y = fit),
      colour = "black", linewidth = 1.10
    ) +
    temporal_month_scale(expand = ggplot2::expansion(mult = c(0.005, 0.005))) +
    ggplot2::labs(x = "Month", y = y_label) +
    theme_temporal("supplement")
}

# Export the observed annual overlay and return its path to targets.
save_observed_plot <- function(plot, response) {
  out <- "outputs/temporal_figures"
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(out, paste0("observed_fitted_", response, ".png"))
  
  ggplot2::ggsave(
    filename = path, plot = plot, device = grDevices::png,
    width = 7.2, height = 4.6, units = "in", dpi = 600, bg = "white"
  )
  
  if (!file.exists(path) || !is.finite(file.info(path)$size) ||
      file.info(path)$size <= 0L) {
    stop("Temporal supplementary PNG was not saved: ", path)
  }
  
  path
}


# 3. Annual variation in diel amplitude ---------------------------------------

# Draw fitted diel amplitude and its confidence interval throughout the year.
plot_temporal_diel_amplitude <- function(result, y_label, observed = NULL) {
  p <- ggplot2::ggplot(result$curve, ggplot2::aes(x = doy))
  
  # Include observed amplitudes only in the supplementary version.
  if (!is.null(observed)) {
    p <- p + ggplot2::geom_point(
      data = observed,
      mapping = ggplot2::aes(x = doy, y = observed_amplitude),
      inherit.aes = FALSE, colour = "grey45", alpha = 0.35, size = 0.8
    )
  }
  
  p +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = lower, ymax = upper), fill = "grey75", alpha = 0.40
    ) +
    ggplot2::geom_line(ggplot2::aes(y = fit), colour = "black", linewidth = 1.15) +
    temporal_month_scale() +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.04, 0.08))) +
    ggplot2::labs(x = "Month", y = y_label) +
    theme_temporal("manuscript")
}

# Label the smallest and largest diel amplitudes.
# Offsets change the label positions, not the extrema.
add_temporal_diel_extrema <- function(
    plot, result, unit, digits = 1,
    min_offset = c(25, 0.12), max_offset = c(25, -0.12)
) {
  curve <- result$curve
  min_i <- which.min(curve$fit)
  max_i <- which.max(curve$fit)
  y_span <- diff(range(curve$fit))
  
  # Extrema dates are undefined when the annual amplitude is effectively constant.
  dates <- result$metrics$estimate[
    result$metrics$metric %in% c("minimum_day", "maximum_day")
  ]
  if (all(!is.finite(dates)) ||
      y_span <= 100 * .Machine$double.eps * max(1, abs(curve$fit))) {
    return(plot + ggplot2::labs(subtitle = "Constant diel amplitude; annual extrema dates undefined"))
  }
  
  # Position labels relative to the minimum and maximum of the curve.
  extrema <- tibble::tibble(
    type = c("Minimum", "Maximum"),
    doy = c(curve$doy[min_i], curve$doy[max_i]),
    value = c(curve$fit[min_i], curve$fit[max_i]),
    dx = c(min_offset[1], max_offset[1]),
    dy = c(min_offset[2], max_offset[2])
  ) |>
    dplyr::mutate(
      label_x = pmax(15, pmin(350, doy + dx)),
      label_y = value + dy * y_span,
      label = paste0(type, "\n", sprintf("%.*f", digits, value), " ", unit,
                     "\n", format_temporal_day(doy))
    )
  
  # Connect the extrema to their labels.
  plot +
    ggplot2::geom_segment(
      data = extrema, ggplot2::aes(x = doy, y = value, xend = label_x, yend = label_y),
      inherit.aes = FALSE, colour = "grey55", linewidth = 0.35
    ) +
    ggplot2::geom_point(
      data = extrema, ggplot2::aes(x = doy, y = value),
      inherit.aes = FALSE, shape = 21, fill = "white", colour = "black",
      stroke = 0.6, size = 2
    ) +
    ggplot2::geom_label(
      data = extrema, ggplot2::aes(x = label_x, y = label_y, label = label),
      inherit.aes = FALSE, fill = "white", colour = "black", size = 3,
      fontface = "plain", lineheight = 1.1, linewidth = 0.0
    )
}

# Retain the existing diel panel interface and reuse the shared arrangement.
assemble_temporal_diel_panels <- function(p_hr, p_tb) {
  assemble_temporal_panels(p_hr, p_tb)
}

# Combined diel-amplitude manuscript figure.
make_temporal_diel_figure <- function(hr_result, tb_result) {
  hr <- plot_temporal_diel_amplitude(hr_result, "Diel heart-rate amplitude (bpm)")
  hr <- add_temporal_diel_extrema(
    plot = hr, result = hr_result, unit = "bpm", digits = 1,
    min_offset = c(-5, 0.13), max_offset = c(10, -0.20)
  )
  
  tb <- plot_temporal_diel_amplitude(tb_result, "Diel rumen-temperature amplitude (°C)")
  tb <- add_temporal_diel_extrema(
    plot = tb, result = tb_result, unit = "°C", digits = 3,
    min_offset = c(-60, 0.10), max_offset = c(0, -0.20)
  )
  
  assemble_temporal_diel_panels(hr, tb)
}

# Export the diel-amplitude manuscript figure.
save_temporal_diel_figure <- function(plot, folder = "outputs/temporal_figures") {
  # Prefer ragg when available, otherwise use the standard TIFF device.
  tiff_device <- if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_tiff
  } else {
    grDevices::tiff
  }
  
  save_temporal_manuscript_pair(
    plot, folder, stem = "diel_amplitude_annual_HR_TB",
    pdf_device = "pdf", tiff_device = tiff_device, useDingbats = FALSE
  )
}

# Supplementary diel-amplitude figure with descriptive observations.
make_temporal_diel_supplement_plot <- function(
    result, dat, y_label, min_hours = 18L, method = "smoothed", k_hour = 6L
) {
  observed <- summarise_observed_diel(
    dat, min_hours = min_hours, method = method, k_hour = k_hour
  )
  
  plot_temporal_diel_amplitude(result, y_label = y_label, observed = observed) +
    theme_temporal("supplement")
}


# 4. Annual-average diel rhythm -----------------------------------------------

# Plot the mean 24-hour trajectory with observations and labelled extrema.
plot_temporal_mean_diel <- function(dat, predictions, y_label, unit, digits = 1L) {
  observed <- summarise_temporal_mean_diel(dat)
  
  # Identify extrema without counting midnight twice.
  curve <- predictions |>
    dplyr::filter(Hour < 24)
  
  extrema <- curve[c(which.min(curve$fit), which.max(curve$fit)), ] |>
    dplyr::mutate(
      type = c("Minimum", "Maximum"),
      minutes = as.integer(round(Hour * 60)),
      time = sprintf("%02d:%02d", minutes %/% 60, minutes %% 60),
      label = paste0(type, "\n", sprintf("%.*f", digits, fit), " ", unit, "\n", time)
    )
  
  # Position labels away from the curve and plot boundaries.
  y_span <- diff(range(curve$fit))
  extrema <- extrema |>
    dplyr::mutate(
      label_x = pmax(3.5, pmin(20.5, Hour)),
      label_y = fit + c(-0.15, 0.15) * y_span
    )
  
  ggplot2::ggplot() +
    ggplot2::geom_point(
      data = observed, ggplot2::aes(Hour, y_obs),
      colour = "grey45", alpha = 0.5, size = 1.8
    ) +
    ggplot2::geom_ribbon(
      data = predictions, ggplot2::aes(x = Hour, ymin = lower, ymax = upper),
      fill = "grey75", alpha = 0.4
    ) +
    ggplot2::geom_line(
      data = predictions, ggplot2::aes(Hour, fit), linewidth = 1.1, colour = "black"
    ) +
    ggplot2::geom_segment(
      data = extrema, ggplot2::aes(x = Hour, y = fit, xend = label_x, yend = label_y),
      colour = "grey45", linewidth = 0.35
    ) +
    ggplot2::geom_point(
      data = extrema, ggplot2::aes(Hour, fit), size = 2, shape = 21, fill = "white"
    ) +
    ggplot2::geom_label(
      data = extrema, ggplot2::aes(x = label_x, y = label_y, label = label),
      size = 3, linewidth = 0, fill = "white"
    ) +
    ggplot2::scale_x_continuous(breaks = seq(0, 24, by = 4), limits = c(0, 24)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.18, 0.18))) +
    ggplot2::labs(x = "Hour of day (UTC)", y = y_label) +
    theme_temporal("mean_diel")
}

# Combine the annual-average HR and TB trajectories for the supplement.
make_temporal_mean_diel_figure <- function(hr_dat, tb_dat, hr_predictions, tb_predictions) {
  hr <- plot_temporal_mean_diel(
    dat = hr_dat, predictions = hr_predictions,
    y_label = "Stationary heart rate (bpm)", unit = "bpm", digits = 1L
  )
  tb <- plot_temporal_mean_diel(
    dat = tb_dat, predictions = tb_predictions,
    y_label = "Rumen temperature (°C)", unit = "°C", digits = 3L
  )
  
  patchwork::wrap_plots(hr, tb, ncol = 2) +
    patchwork::plot_annotation(tag_levels = "a")
}
