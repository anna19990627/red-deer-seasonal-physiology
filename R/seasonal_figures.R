# =============================================================================
# SEASONAL FIGURES AND EXPORTS
# =============================================================================
# Input: seasonal annual predictions, contrasts, observed summaries and metrics.
# Draw feeding-, sex- and population-specific annual physiology figures,
# supplementary observed-data overlays and manuscript annotations.
# Standardised predictions and intervals come from seasonal_predictions.R;
# descriptive observation points come from seasonal_observations.R.

# 1. Shared plot appearance and calendar helpers -------------------------------

seasonal_plot_theme <- function() {
  
  ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_line(
        colour = "grey90", linewidth = 0.3
      ),
      panel.grid.major.x = ggplot2::element_blank(),
      legend.position = "top",
      strip.text = ggplot2::element_text(face = "bold"),
      axis.text = ggplot2::element_text(colour = "black")
    )
}

seasonal_month_breaks <- function() {
  
  # A non-leap year matches the model's 365-day annual prediction grid.
  as.integer(format(
    as.Date(sprintf("2001-%02d-15", 1:12)), "%j"
  ))
}

seasonal_format_day <- function(doy) {
  
  date <- as.Date("2001-01-01") + round(doy) - 1L
  
  paste(
    format(date, "%d"),
    month.abb[as.integer(format(date, "%m"))]
  )
}

seasonal_format_value <- function(value, response = c("HR", "TB")) {
  
  response <- match.arg(response)
  
  if (response == "HR") {
    sprintf("%.1f bpm", value)
  } else {
    sprintf("%.3f °C", value)
  }
}


# 2. Annual prediction curves --------------------------------------------------
# Plot conditional, standardised or population-specific fitted trajectories.

plot_seasonal_annual <- function(
    annual,
    focal = c(
      "feeding_all", "feeding_raetikon", "feeding",
      "sex_all", "sex", "population"
    ),
    y_label = "Heart rate (bpm)",
    observations = NULL
) {
  
  focal <- match.arg(focal)
  
  required <- c(
    "focal", "series_id", "doy", "fit", "lower", "upper",
    "group", "population", "winter_feeding"
  )
  missing <- setdiff(required, names(annual$curves))
  
  if (length(missing) > 0L) {
    stop("Missing annual curve columns: ", paste(missing, collapse = ", "))
  }
  
  d <- dplyr::filter(annual$curves, .data$focal == .env$focal)
  
  if (nrow(d) == 0L) {
    stop("No curves for focal = ", focal)
  }
  
  # Population panels display feeding regimes within observed populations.
  if (focal == "population") {
    
    p <- ggplot2::ggplot()
    
    if (!is.null(observations)) {
      p <- p + ggplot2::geom_point(
        data = observations,
        ggplot2::aes(x = doy, y = y_obs, colour = winter_feeding),
        alpha = 0.22,
        size = 0.55
      )
    }
    
    p <- p +
      ggplot2::geom_ribbon(
        data = d,
        ggplot2::aes(
          x = doy, ymin = lower, ymax = upper,
          fill = winter_feeding, group = series_id
        ),
        alpha = 0.18,
        colour = NA
      ) +
      ggplot2::geom_line(
        data = d,
        ggplot2::aes(
          x = doy, y = fit,
          colour = winter_feeding, group = series_id
        ),
        linewidth = 0.9
      ) +
      ggplot2::facet_wrap(~ population, scales = "free_y")
    
  } else {
    
    p <- ggplot2::ggplot()
    
    if (!is.null(observations)) {
      p <- p + ggplot2::geom_point(
        data = observations,
        ggplot2::aes(x = doy, y = y_obs, colour = group),
        alpha = 0.22,
        size = 0.55
      )
    }
    
    p <- p +
      ggplot2::geom_ribbon(
        data = d,
        ggplot2::aes(
          x = doy, ymin = lower, ymax = upper,
          fill = group, group = series_id
        ),
        alpha = 0.18,
        colour = NA
      ) +
      ggplot2::geom_line(
        data = d,
        ggplot2::aes(
          x = doy, y = fit,
          colour = group, group = series_id
        ),
        linewidth = 1.05
      )
  }
  
  p <- p +
    ggplot2::scale_x_continuous(
      breaks = seasonal_month_breaks(),
      labels = month.abb,
      limits = c(1, 365),
      expand = ggplot2::expansion(mult = c(0.005, 0.005))
    ) +
    ggplot2::labs(
      x = "Month", y = y_label, colour = NULL, fill = NULL
    ) +
    seasonal_plot_theme() +
    
    ggplot2::guides(fill = "none")
  
  if (focal %in% c("feeding", "feeding_all", "feeding_raetikon")) {
    
    feeding_colours <- c(Unfed = "#999999", Fed = "#009E73")
    
    p <- p +
      ggplot2::scale_colour_manual(values = feeding_colours) +
      ggplot2::scale_fill_manual(values = feeding_colours)
  }
  
  if (focal %in% c("sex", "sex_all")) {
    
    sex_colours <- c(Female = "#D55E00", Male = "#0072B2")
    
    p <- p +
      ggplot2::scale_colour_manual(values = sex_colours) +
      ggplot2::scale_fill_manual(values = sex_colours)
  }
  
  p
}


# 3. Annual contrast curves ----------------------------------------------------
# Contrast intervals are calculated from coefficient covariance.

plot_seasonal_contrast <- function(
    annual,
    focal = c(
      "feeding_all", "feeding_raetikon", "feeding", "sex_all", "sex"
    ),
    y_label = "Difference (response units)"
) {
  
  focal <- match.arg(focal)
  
  required <- c("focal", "doy", "fit", "lower", "upper")
  missing <- setdiff(required, names(annual$contrasts))
  
  if (length(missing) > 0L) {
    stop("Missing annual contrast columns: ", paste(missing, collapse = ", "))
  }
  
  d <- dplyr::filter(annual$contrasts, .data$focal == .env$focal)
  
  if (nrow(d) == 0L) {
    stop("No contrasts for focal = ", focal)
  }
  
  ggplot2::ggplot(d, ggplot2::aes(x = doy, y = fit)) +
    ggplot2::geom_hline(
      yintercept = 0, colour = "grey50", linetype = "dashed"
    ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = lower, ymax = upper),
      fill = "grey75", alpha = 0.6
    ) +
    ggplot2::geom_line(linewidth = 1.1, colour = "black") +
    ggplot2::scale_x_continuous(
      breaks = seasonal_month_breaks(),
      labels = month.abb,
      limits = c(1, 365),
      expand = ggplot2::expansion(mult = c(0.005, 0.005))
    ) +
    ggplot2::labs(x = "Month", y = y_label) +
    seasonal_plot_theme()
}


# 4. Feeding-regime minima annotations -----------------------------------------
# Locate annual minima on the already fitted all-population feeding curves.

feeding_minimum_annotations <- function(
    annual,
    response = c("HR", "TB"),
    offsets = NULL
) {
  
  response <- match.arg(response)
  
  required <- c("focal", "series_id", "doy", "fit", "lower", "upper")
  missing <- setdiff(required, names(annual$curves))
  
  if (length(missing) > 0L) {
    stop("Missing annual curve columns: ", paste(missing, collapse = ", "))
  }
  
  d <- annual$curves[
    annual$curves$focal == "feeding_all", , drop = FALSE
  ]
  
  if (nrow(d) == 0L || any(!is.finite(d$fit))) {
    stop("No finite all-population feeding curves.")
  }
  
  # Use confidence bounds for the display range; retain a safe fallback.
  span <- diff(range(c(d$lower, d$upper), finite = TRUE))
  
  if (!is.finite(span) || span <= 0) {
    span <- max(0.1, 0.05 * max(abs(d$fit)))
  }
  
  # For each group: c(horizontal offset in days, vertical fraction of span).
  if (is.null(offsets)) {
    offsets <- list(no = c(-38, 0.18), yes = c(38, 0.32))
  }
  
  for (id in c("no", "yes")) {
    if (length(offsets[[id]]) != 2L ||
        any(!is.finite(offsets[[id]]))) {
      stop("Provide finite horizontal/day and vertical/span offsets for no and yes.")
    }
  }
  
  anchors <- lapply(c("no", "yes"), function(id) {
    
    curve <- d[d$series_id == id, , drop = FALSE]
    curve <- curve[order(curve$doy), , drop = FALSE]
    
    if (!identical(as.integer(curve$doy), 1:365)) {
      stop("Expected one complete 365-day curve per feeding regime.")
    }
    
    # Earliest day wins when several calendar days share the same minimum.
    i <- which.min(curve$fit)
    group <- if (id == "yes") "Fed" else "Unfed"
    
    tibble::tibble(
      group = group,
      series_id = id,
      doy = curve$doy[i],
      value = curve$fit[i],
      label = paste0(
        group, " annual minimum\n",
        seasonal_format_value(curve$fit[i], response), " · ",
        seasonal_format_day(curve$doy[i])
      ),
      label_x = pmax(32, pmin(333, curve$doy[i] + offsets[[id]][1])),
      label_y = curve$fit[i] + offsets[[id]][2] * span
    )
  })
  
  anchors <- dplyr::bind_rows(anchors)
  
  # Separate close labels deterministically; anchors stay at the true minima.
  if (abs(diff(anchors$label_x)) < 70) {
    centre <- pmax(80, pmin(285, mean(anchors$label_x)))
    anchors$label_x <- centre + c(-45, 45)
  }
  
  anchors
}

add_seasonal_feeding_minima <- function(
    plot, annual, response, offsets = NULL
) {
  
  anchors <- feeding_minimum_annotations(annual, response, offsets)
  
  plot +
    ggplot2::geom_segment(
      data = anchors,
      ggplot2::aes(
        x = doy, y = value, xend = label_x, yend = label_y
      ),
      inherit.aes = FALSE,
      colour = "grey45",
      linewidth = 0.35
    ) +
    ggplot2::geom_point(
      data = anchors,
      ggplot2::aes(x = doy, y = value, colour = group),
      inherit.aes = FALSE,
      size = 2.5,
      show.legend = FALSE
    ) +
    ggplot2::geom_label(
      data = anchors,
      ggplot2::aes(x = label_x, y = label_y, label = label),
      inherit.aes = FALSE,
      fill = "white",
      colour = "black",
      linewidth = 0,
      alpha = 0.95,
      size = 2.9,
      lineheight = 0.95,
      label.padding = grid::unit(0.06, "lines")
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme(
      plot.margin = ggplot2::margin(14, 20, 10, 10)
    )
}


# 5. Sex-specific seasonal annotations -----------------------------------------
# Biological extrema and seasonal turning points follow the original windows.

seasonal_sex_annotation_data <- function(
    result, response = c("HR", "TB")
) {
  
  response <- match.arg(response)
  
  curves <- result$annual$curves |>
    dplyr::filter(.data$focal == "sex_all")
  
  female <- curves |>
    dplyr::filter(.data$series_id == "f") |>
    dplyr::arrange(doy)
  
  male <- curves |>
    dplyr::filter(.data$series_id == "m") |>
    dplyr::arrange(doy)
  
  if (!identical(as.integer(female$doy), 1:365) ||
      !identical(as.integer(male$doy), 1:365) ||
      any(!is.finite(c(female$fit, male$fit)))) {
    stop("Expected 365 finite female and male annual predictions.")
  }
  
  y_span <- diff(range(c(curves$lower, curves$upper), finite = TRUE))
  
  if (!is.finite(y_span) || y_span <= 0) {
    y_span <- max(0.1, 0.05 * max(abs(c(female$fit, male$fit))))
  }
  
  # Restrict selected local features to the same biologically defined windows.
  pick_extremum <- function(dat, start, end, type = "min") {
    
    first_day <- as.integer(
      as.Date(start) - as.Date("2001-01-01")
    ) + 1L
    
    last_day <- as.integer(
      as.Date(end) - as.Date("2001-01-01")
    ) + 1L
    
    idx <- which(dat$doy >= first_day & dat$doy <= last_day)
    
    if (length(idx) == 0L) {
      stop("No predictions within the specified seasonal window.")
    }
    
    if (type == "min") {
      idx[which.min(dat$fit[idx])]
    } else {
      idx[which.max(dat$fit[idx])]
    }
  }
  
  annotation <- function(dat, i, title, dx, dy, extra = NULL) {
    
    label <- paste0(
      title, "\n",
      seasonal_format_value(dat$fit[i], response), " · ",
      seasonal_format_day(dat$doy[i])
    )
    
    if (!is.null(extra)) {
      label <- paste0(label, "\n", extra)
    }
    
    tibble::tibble(
      group = as.character(dat$group[i]),
      doy = dat$doy[i],
      value = dat$fit[i],
      label = label,
      dx = dx,
      dy = dy
    )
  }
  
  if (response == "HR") {
    
    # Annual peaks plus female autumn shoulder and male rut-associated features.
    female_peak <- which.max(female$fit)
    male_peak <- which.max(male$fit)
    
    female_shoulder <- pick_extremum(
      female, "2001-08-20", "2001-10-15", "max"
    )
    
    male_dip <- pick_extremum(
      male, "2001-09-01", "2001-10-10", "min"
    )
    
    male_post_peak <- pick_extremum(
      male, "2001-10-11", "2001-11-15", "max"
    )
    
    recovery <- male$fit[male_post_peak] - male$fit[male_dip]
    
    annotations <- dplyr::bind_rows(
      annotation(
        female, female_peak, "Female annual peak", dx = -35, dy = 0.16
      ),
      annotation(
        female, female_shoulder, "Female autumn shoulder",
        dx = 5, dy = 0.20
      ),
      annotation(
        male, male_peak, "Male annual peak", dx = 50, dy = 0.10
      ),
      annotation(
        male, male_dip, "Male rut-associated dip",
        dx = -38, dy = -0.15
      ),
      annotation(
        male, male_post_peak, "Male post-rut peak",
        dx = 38, dy = 0.20,
        extra = sprintf("Recovery: +%.1f bpm", recovery)
      )
    )
    
  } else {
    
    # Annual extrema and male decline from the summer maximum to autumn low.
    female_min <- which.min(female$fit)
    female_max <- which.max(female$fit)
    male_min <- which.min(male$fit)
    male_max <- which.max(male$fit)
    
    male_summer_peak <- pick_extremum(
      male, "2001-06-01", "2001-08-15", "max"
    )
    
    male_autumn_low <- pick_extremum(
      male, "2001-09-01", "2001-10-15", "min"
    )
    
    male_drop <- male$fit[male_summer_peak] - male$fit[male_autumn_low]
    
    annotations <- dplyr::bind_rows(
      annotation(
        female, female_min, "Female annual minimum",
        dx = 20, dy = 0.48
      ),
      annotation(
        male, male_min, "Male annual minimum", dx = 35, dy = -0.13
      ),
      annotation(
        female, female_max, "Female annual maximum",
        dx = 85, dy = 0.18
      ),
      annotation(
        male, male_max, "Male annual maximum", dx = -42, dy = 0.17
      ),
      annotation(
        male, male_autumn_low, "Male autumn decline",
        dx = -15, dy = -0.20,
        extra = sprintf("Drop from summer: %.3f °C", male_drop)
      )
    )
  }
  
  # dx = horizontal days; dy = fraction of the overall prediction range.
  annotations |>
    dplyr::mutate(
      label_x = pmax(15, pmin(350, doy + dx)),
      label_y = value + dy * y_span
    )
}

add_seasonal_sex_annotations <- function(
    plot, result, response = c("HR", "TB")
) {
  
  annotations <- seasonal_sex_annotation_data(result, response)
  
  plot +
    ggplot2::geom_segment(
      data = annotations,
      ggplot2::aes(
        x = doy, y = value, xend = label_x, yend = label_y
      ),
      inherit.aes = FALSE,
      colour = "grey45",
      linewidth = 0.35
    ) +
    ggplot2::geom_point(
      data = annotations,
      ggplot2::aes(x = doy, y = value, colour = group),
      inherit.aes = FALSE,
      size = 2.5,
      show.legend = FALSE
    ) +
    ggplot2::geom_label(
      data = annotations,
      ggplot2::aes(x = label_x, y = label_y, label = label),
      inherit.aes = FALSE,
      fill = "white",
      alpha = 0.95,
      colour = "black",
      linewidth = 0,
      size = 2.9,
      lineheight = 0.95,
      label.padding = grid::unit(0.06, "lines")
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme(
      plot.margin = ggplot2::margin(14, 20, 10, 10)
    )
}


# 6. Combined annual HR/TB manuscript figure ----------------------------------

make_seasonal_annual_figure <- function(
    hr_metrics, tb_metrics,
    focal = "feeding",
    feeding_label_offsets = NULL
) {
  
  hr <- plot_seasonal_annual(
    hr_metrics$annual, focal, "Heart rate (bpm)"
  ) + ggplot2::labs(tag = "a")
  
  tb <- plot_seasonal_annual(
    tb_metrics$annual, focal, "Rumen temperature (°C)"
  ) + ggplot2::labs(tag = "b")
  
  # Only the standardised feeding and sex plots receive these labels.
  if (focal == "feeding_all") {
    
    hr <- add_seasonal_feeding_minima(
      hr, hr_metrics$annual, "HR", offsets = feeding_label_offsets
    )
    
    tb <- add_seasonal_feeding_minima(
      tb, tb_metrics$annual, "TB", offsets = feeding_label_offsets
    )
  }
  
  if (focal == "sex_all") {
    
    hr <- add_seasonal_sex_annotations(
      plot = hr, result = hr_metrics, response = "HR"
    )
    
    tb <- add_seasonal_sex_annotations(
      plot = tb, result = tb_metrics, response = "TB"
    )
  }
  
  tag_theme <- ggplot2::theme(
    plot.tag = ggplot2::element_text(face = "bold", size = 14),
    plot.tag.position = c(0.02, 0.98)
  )
  
  fig_annual_core <- patchwork::wrap_plots(
    hr + tag_theme,
    tb + tag_theme,
    ncol = 2,
    widths = c(1, 1)
  )
  
  patchwork::wrap_plots(
    patchwork::plot_spacer(),
    fig_annual_core,
    patchwork::plot_spacer(),
    ncol = 1,
    heights = c(0.15, 0.70, 0.15)
  )
}


# 7. Export combined manuscript figure ----------------------------------------
save_seasonal_annual_figure <- function(
    plot, stem = "seasonal_feeding_HR_TB"
) {
  
  folder <- "outputs/seasonal_figures"
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  
  pdf_file <- file.path(folder, paste0(stem, ".pdf"))
  tiff_file <- file.path(folder, paste0(stem, ".tiff"))
  
  ggplot2::ggsave(
    pdf_file,
    plot = plot,
    width = 297,
    height = 210,
    units = "mm",
    device = "pdf",
    bg = "white",
    useDingbats = FALSE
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


# 8. Observed data with model-standardised annual curves -----------------------
# Points describe measured animal-day medians, without population balancing.
# Lines and confidence ribbons are the existing standardised GAMM predictions,

plot_seasonal_standardised_supplement <- function(
    dat,
    annual,
    focal = c("feeding_all", "feeding_raetikon", "sex_all"),
    y_label = "Heart rate (bpm)"
) {
  
  focal <- match.arg(focal)
  
  # Verify that the annual prediction result contains the requested curves.
  if (is.null(annual$curves) ||
      !any(annual$curves$focal == focal)) {
    stop("No model-standardised predictions for focal = ", focal)
  }
  
  # The Rätikon observation subset must match the population used for
  # the modelled feeding curves. Otherwise use all observed populations.
  reference_population <- if (focal == "feeding_raetikon") {
    annual$reference$population
  } else {
    "raetikon"
  }
  
  observed <- summarise_seasonal_observations(
    dat = dat,
    focal = focal,
    reference_population = reference_population
  )
  
  # Reuse the smooth modelled curves, pointwise 95% ribbons and palette from
  # the main annual figure; add only transparent observed background points.
  plot_seasonal_annual(
    annual = annual,
    focal = focal,
    y_label = y_label,
    observations = observed
  ) +
    ggplot2::theme(
      axis.title = ggplot2::element_text(size = 13),
      axis.text = ggplot2::element_text(size = 11, colour = "black")
    )
}


# 9. Export observed-data supplementary plot -------------------------

save_seasonal_observed_plot <- function(
    plot, response, focal = "feeding"
) {
  
  folder <- "outputs/seasonal_figures"
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  
  path <- file.path(
    folder, paste0("observed_fitted_", response, "_", focal, ".png")
  )
  
  ggplot2::ggsave(
    path,
    plot = plot,
    width = 7.2,
    height = 4.6,
    units = "in",
    dpi = 400,
    bg = "white"
  )
  
  path
}
