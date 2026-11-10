# =============================================================================
# TEMPORAL FIGURES AND FIGURE EXPORTS
# =============================================================================
# Retains the uploaded figure styling, annotation offsets and export settings.
# Edit label_x / label_y and phase-label positions inside the annual-figure function.
# The combined HR/TB manuscript figure is exported; it is not inserted in Quarto.
# Functions only: sourcing this file does not run analyses.

# 1. Combined HR/TB annual manuscript figure -----------------------

make_temporal_annual_figure <- function(hr_metrics, bt_metrics) {

  # Month labels
  month_breaks <- as.numeric(
    format(
      as.Date(paste0("2021-", sprintf("%02d", 1:12), "-15")),
      "%j"
    )
  )

  month_labels <- month.abb

  # Convert day of year to English date
  doy_to_date <- function(x) {
    date <- as.Date("2021-01-01") + ((round(x) - 1) %% 365)

    paste(
      format(date, "%d"),
      month.abb[as.integer(format(date, "%m"))]
    )
  }

  # Handle transitions crossing 31 December
  split_circular_band <- function(xmin, xmax) {

    while (xmin > 365) {
      xmin <- xmin - 365
      xmax <- xmax - 365
    }

    if (xmax <= 365) {
      tibble::tibble(xmin = xmin, xmax = xmax)
    } else {
      dplyr::bind_rows(
        tibble::tibble(xmin = xmin, xmax = 365),
        tibble::tibble(xmin = 1, xmax = xmax - 365)
      )
    }
  }

  # 1.1 Shared visual theme -------------------------------------------------
  publication_theme <- theme_classic(base_size = 11) +
    theme(
      axis.title = element_text(size = 11.5),
      axis.text = element_text(size = 10.2, colour = "black"),
      axis.line = element_line(linewidth = 0.48, colour = "black"),
      axis.ticks = element_line(linewidth = 0.42, colour = "black"),
      panel.grid.major.y = element_line(colour = "grey88", linewidth = 0.32),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(size = 11.5, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10.2, hjust = 0.5)
    )

  # 1.2 Heart-rate panel: data, bands and labels -----------------------------

  hr_curve <- hr_metrics$curve
  hr_span <- diff(range(c(hr_curve$lower, hr_curve$upper)))

  hr_bands <- bind_rows(
    split_circular_band(hr_metrics$spring_20, hr_metrics$spring_80) %>%
      mutate(label = "Spring activation"),
    split_circular_band(hr_metrics$post_20, hr_metrics$post_80) %>%
      mutate(label = "Post-peak decline"),
    split_circular_band(hr_metrics$winter_20, hr_metrics$winter_80) %>%
      mutate(label = "Winter downregulation")
  )

  hr_points <- tibble(
    doy = c(
      hr_metrics$minimum_day,
      hr_metrics$maximum_day,
      hr_metrics$turning_day
    ),
    fit = c(
      hr_metrics$minimum_value,
      hr_metrics$maximum_value,
      hr_metrics$turning_value
    ),
    label = c(
      paste0(
        "Winter minimum\n",
        round(hr_metrics$minimum_value, 1), " bpm; ",
        doy_to_date(hr_metrics$minimum_day)
      ),
      paste0(
        "Spring peak\n",
        round(hr_metrics$maximum_value, 1), " bpm; ",
        doy_to_date(hr_metrics$maximum_day)
      ),
      paste0(
        "Autumn shoulder\n",
        round(hr_metrics$turning_value, 1), " bpm; ",
        doy_to_date(hr_metrics$turning_day)
      )
    ),
    label_x = c(
      hr_metrics$minimum_day + 5,
      hr_metrics$maximum_day + 60,
      hr_metrics$turning_day + 70
    ),
    label_y = c(
      hr_metrics$minimum_value + 0.220 * hr_span,
      hr_metrics$maximum_value + 0.001 * hr_span,
      hr_metrics$turning_value + 0.105 * hr_span
    )
  )

  hr_phase_labels <- tibble(
    x = c(
      mean(c(hr_metrics$spring_20, hr_metrics$spring_80)) - 5,
      mean(c(hr_metrics$post_20, hr_metrics$post_80)) + 6,
      ((mean(c(hr_metrics$winter_20, hr_metrics$winter_80)) - 1) %% 365) + 1
    ),
    y = max(hr_curve$upper) + 0.095 * hr_span,
    label = c(
      paste0(
        "Spring activation\n",
        round(hr_metrics$spring_80 - hr_metrics$spring_20), " d"
      ),
      paste0(
        "Post-peak decline\n",
        round(hr_metrics$post_80 - hr_metrics$post_20), " d"
      ),
      paste0(
        "Winter downregulation\n",
        round(hr_metrics$winter_80 - hr_metrics$winter_20), " d"
      )
    )
  )

  p_hr_annual <- ggplot(hr_curve, aes(doy, fit)) +
    geom_rect(
      data = hr_bands,
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
      inherit.aes = FALSE,
      fill = "grey70",
      alpha = 0.18
    ) +
    geom_ribbon(aes(ymin = lower, ymax = upper), fill = "grey75", alpha = 0.40) +
    geom_line(linewidth = 1.10) +
    geom_point(data = hr_points, size = 2.6) +
    geom_segment(
      data = hr_points,
      aes(xend = label_x, yend = label_y),
      linewidth = 0.32,
      colour = "grey35"
    ) +
    geom_label(
      data = hr_points,
      aes(x = label_x, y = label_y, label = label),
      size = 3.2,
      lineheight = 0.93,
      fill = "white",
      alpha = 0.94,
      linewidth = 0
    ) +
    geom_text(
      data = hr_phase_labels,
      aes(x, y, label = label),
      inherit.aes = FALSE,
      size = 2.9,
      lineheight = 0.86,
      vjust = 1,
      fontface = "bold"
    ) +
    scale_x_continuous(
      breaks = month_breaks,
      labels = month_labels,
      limits = c(1, 365),
      expand = c(0.01, 0)
    ) +
    scale_y_continuous(
      name = "Heart rate (bpm)",
      expand = expansion(mult = c(0, 0))
    ) +
    labs(x = "Month") +
    coord_cartesian(
      ylim = c(
        min(hr_curve$lower) - 0.055 * hr_span,
        max(hr_curve$upper) + 0.13 * hr_span
      ),
      clip = "off"
    ) +
    publication_theme +
    theme(plot.margin = margin(10, 12, 10, 10))

  # 1.3 Temperature panel: data, bands and labels ----------------------------

  bt_curve <- bt_metrics$curve
  bt_span <- diff(range(c(bt_curve$lower, bt_curve$upper)))

  bt_bands <- bind_rows(
    split_circular_band(bt_metrics$spring_20, bt_metrics$spring_80) %>%
      mutate(label = "Spring transition"),
    split_circular_band(bt_metrics$autumn_20, bt_metrics$autumn_80) %>%
      mutate(label = "Autumn transition")
  )

  bt_points <- tibble(
    doy = c(bt_metrics$minimum_day, bt_metrics$maximum_day),
    fit = c(bt_metrics$minimum_value, bt_metrics$maximum_value),
    label = c(
      paste0(
        "Annual minimum\n",
        round(bt_metrics$minimum_value, 2), " °C; ",
        doy_to_date(bt_metrics$minimum_day)
      ),
      paste0(
        "Annual maximum\n",
        round(bt_metrics$maximum_value, 2), " °C; ",
        doy_to_date(bt_metrics$maximum_day)
      )
    ),
    label_x = c(bt_metrics$minimum_day + 20, bt_metrics$maximum_day + 15),
    label_y = c(
      bt_metrics$minimum_value + 0.28 * bt_span,
      bt_metrics$maximum_value - 0.3 * bt_span
    )
  )

  bt_phase_labels <- tibble(
    x = c(
      mean(c(bt_metrics$spring_20, bt_metrics$spring_80)),
      ((mean(c(bt_metrics$autumn_20, bt_metrics$autumn_80)) - 1) %% 365) + 1
    ),
    y = max(bt_curve$upper) + 0.095 * bt_span,
    label = c(
      paste0(
        "Spring transition\n",
        round(bt_metrics$spring_80 - bt_metrics$spring_20), " d"
      ),
      paste0(
        "Autumn transition\n",
        round(bt_metrics$autumn_80 - bt_metrics$autumn_20), " d"
      )
    )
  )

  p_bt_annual <- ggplot(bt_curve, aes(doy, fit)) +
    geom_rect(
      data = bt_bands,
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
      inherit.aes = FALSE,
      fill = "grey70",
      alpha = 0.18
    ) +
    geom_ribbon(aes(ymin = lower, ymax = upper), fill = "grey75", alpha = 0.40) +
    geom_line(linewidth = 1.10) +
    geom_point(data = bt_points, size = 2.6) +
    geom_segment(
      data = bt_points,
      aes(xend = label_x, yend = label_y),
      linewidth = 0.32,
      colour = "grey35"
    ) +
    geom_label(
      data = bt_points,
      aes(x = label_x, y = label_y, label = label),
      size = 3.2,
      lineheight = 0.93,
      fill = "white",
      alpha = 0.94,
      linewidth = 0
    ) +
    geom_text(
      data = bt_phase_labels,
      aes(x, y, label = label),
      inherit.aes = FALSE,
      size = 2.9,
      lineheight = 0.86,
      vjust = 1,
      fontface = "bold"
    ) +
    scale_x_continuous(
      breaks = month_breaks,
      labels = month_labels,
      limits = c(1, 365),
      expand = c(0.01, 0)
    ) +
    scale_y_continuous(
      name = "Rumen temperature (°C)",
      expand = expansion(mult = c(0, 0))
    ) +
    labs(x = "Month") +
    coord_cartesian(
      ylim = c(
        min(bt_curve$lower) - 0.055 * bt_span,
        max(bt_curve$upper) + 0.13 * bt_span
      ),
      clip = "off"
    ) +
    publication_theme +
    theme(plot.margin = margin(10, 12, 10, 10))

  # 1.4 Panel tags and final layout -----------------------------------------

  p_hr_annual <- p_hr_annual +
    labs(tag = "a") +
    theme(
      plot.tag = element_text(face = "bold", size = 14),
      plot.tag.position = c(0.02, 0.98)
    )

  p_bt_annual <- p_bt_annual +
    labs(tag = "b") +
    theme(
      plot.tag = element_text(face = "bold", size = 14),
      plot.tag.position = c(0.02, 0.98)
    )

  tag_theme <- ggplot2::theme(
    plot.tag = ggplot2::element_text(face = "bold", size = 14),
    plot.tag.position = c(0.01, 0.99)
  )

  fig_annual_core <- patchwork::wrap_plots(
    p_hr_annual + tag_theme,
    p_bt_annual + tag_theme,
    ncol = 2,
    widths = c(1, 1)
  )

  fig_annual <- patchwork::wrap_plots(
    patchwork::plot_spacer(),
    fig_annual_core,
    patchwork::plot_spacer(),
    ncol = 1,
    heights = c(0.15, 0.70, 0.15)
  )

  return(fig_annual)
}


# 2. Export the manuscript figure as PDF and TIFF ------------------

save_temporal_annual_figure <- function(plot) {

  out <- "outputs/temporal_figures"
  dir.create(out, recursive = TRUE, showWarnings = FALSE)

  pdf_file <- file.path(out, "seasonal_physiology.pdf")
  tiff_file <- file.path(out, "seasonal_physiology.tiff")

  ggplot2::ggsave(
    pdf_file,
    plot = plot,
    width = 297,
    height = 210,
    units = "mm",
    device = grDevices::cairo_pdf,
    bg = "white"
  )

  ggplot2::ggsave(
    tiff_file,
    plot = plot,
    width = 297,
    height = 210,
    units = "mm",
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )

  c(pdf_file, tiff_file)
}


# 3. Observed and fitted annual trajectories -----------------------

plot_obs <- function(dat, predictions, y_label) {

  # 1. Month labels
  month_breaks <- as.numeric(
    format(
      as.Date(paste0("2021-", sprintf("%02d", 1:12), "-15")),
      "%j"
    )
  )

  # 2. Observed daily values:
  # Median across animals within each hour,
  # then mean across available hours.
  obs_daily <- dat %>%
    group_by(doy, Hour) %>%
    summarise(
      y_hour_median = median(y, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    group_by(doy) %>%
    summarise(
      y_obs = mean(y_hour_median, na.rm = TRUE),
      n_hours = n_distinct(Hour),
      .groups = "drop"
    ) %>%
    filter(n_hours >= 18)

  # 3. Observations + model predictions
  p <- ggplot() +

    geom_point(
      data = obs_daily,
      aes(x = doy, y = y_obs),
      colour = "grey45",
      alpha = 0.35,
      size = 0.8
    ) +

    geom_ribbon(
      data = predictions,
      aes(x = doy, ymin = lower, ymax = upper),
      fill = "grey75",
      alpha = 0.40
    ) +

    geom_line(
      data = predictions,
      aes(x = doy, y = fit),
      colour = "black",
      linewidth = 1.15
    ) +

    scale_x_continuous(
      breaks = month_breaks,
      labels = month.abb,
      limits = c(1, 365),
      expand = c(0.01, 0)
    ) +

    scale_y_continuous(
      name = y_label,
      expand = expansion(mult = c(0.03, 0.06))
    ) +

    labs(x = "Month") +

    theme_classic(base_size = 13) +

    theme(
      axis.title = element_text(size = 13),
      axis.text = element_text(size = 11, colour = "black"),
      axis.line = element_line(linewidth = 0.5, colour = "black"),
      axis.ticks = element_line(linewidth = 0.4, colour = "black"),
      panel.grid.major.y = element_line(
        colour = "grey88", linewidth = 0.3
      ),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank()
    )

  return(p)
}


# 4. Export an observed-versus-fitted figure -----------------------

save_observed_plot <- function(plot, response) {

  out <- "outputs/temporal_figures"
  dir.create(out, recursive = TRUE, showWarnings = FALSE)

  path <- file.path(
    out,
    paste0("observed_fitted_", response, ".png")
  )

  ggplot2::ggsave(
    path,
    plot = plot,
    width = 7.2,
    height = 4.6,
    dpi = 600,
    bg = "white"
  )

  path
}
