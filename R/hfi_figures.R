# =============================================================================
# HFI FIGURES AND EXPORTS
# =============================================================================
# Input: standardised HFI predictions and model-adjusted hourly observations.
# Main: model-derived Low/High-HFI diel curves with pointwise 95% intervals.
# Supplement: the SAME curves and intervals with model-adjusted observations behind.
# Adjustments are calculated in hfi_observations.R for visualisation only.

# 1. Shared HFI figure formatting ----------------------------------------------
# Consistent colours, response labels and one legend for curves and ribbons.

hfi_group_colours <- function() {
  c("Low HFI" = "#0072B2", "High HFI" = "#D55E00")
}

hfi_response_label <- function(response) {
  labels <- c(
    HR = "Heart rate (bpm)",
    TB = "Rumen temperature (°C)",
    activity = "Activity (%)"
  )
  
  if (length(response) != 1L || is.na(response) ||
      !response %in% names(labels)) {
    stop("Unknown HFI response: ", paste(response, collapse = ", "))
  }
  
  unname(labels[[response]])
}

hfi_plot_theme <- function(base_size = 11) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      axis.title = ggplot2::element_text(size = base_size + 0.5),
      axis.text = ggplot2::element_text(
        size = base_size - 0.8, colour = "black"
      ),
      axis.line = ggplot2::element_line(
        linewidth = 0.48, colour = "black"
      ),
      axis.ticks = ggplot2::element_line(
        linewidth = 0.42, colour = "black"
      ),
      panel.grid.major.y = ggplot2::element_line(
        colour = "grey88", linewidth = 0.32
      ),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(
        size = base_size + 0.5, face = "bold", hjust = 0.5
      ),
      legend.position = "top",
      legend.title = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold")
    )
}

# Draw one colour legend for both HFI classes.

hfi_class_scales <- function() {
  colours <- hfi_group_colours()
  
  list(
    ggplot2::scale_colour_manual(
      values = colours, breaks = names(colours),
      labels = names(colours), drop = FALSE, name = NULL
    ),
    ggplot2::scale_fill_manual(
      values = colours, breaks = names(colours),
      labels = names(colours), drop = FALSE, guide = "none"
    )
  )
}

# 2. Standardised HFI diel plots ----------------------------------------------
# Both figure types use the identical standardised GAMM trajectory.
# The optional background points are model-adjusted animal-hour summaries.

plot_hfi_diel <- function(prediction, observations = NULL, y_label = NULL) {
  
  required <- c("Hour", "HFI_class", "fit", "lower", "upper")
  settings <- prediction$settings
  d <- prediction$predictions
  
  if (is.null(d) || is.null(settings$response) ||
      is.null(settings$season) || !all(required %in% names(d))) {
    stop("Incomplete standardised HFI prediction object.")
  }
  
  if (nrow(d) == 0L || anyNA(d[required]) ||
      any(!is.finite(d$Hour)) ||
      any(!is.finite(d$fit)) ||
      any(!is.finite(d$lower)) ||
      any(!is.finite(d$upper)) ||
      !all(as.character(d$HFI_class) %in% names(hfi_group_colours()))) {
    stop("Standardised HFI predictions contain invalid values.")
  }
  
  if (is.null(y_label)) {
    y_label <- hfi_response_label(settings$response)
  }
  if (!is.character(y_label) || length(y_label) != 1L ||
      is.na(y_label)) {
    stop("y_label must be a single text label.")
  }
  
  p <- ggplot2::ggplot()
  
  # Supplement only: draw model-adjusted hourly summaries behind the model.
  
  if (!is.null(observations)) {
    observed_required <- c("response", "season", "Hour", "HFI_class", "y_obs")
    missing <- setdiff(observed_required, names(observations))
    
    if (length(missing) > 0L || nrow(observations) == 0L ||
        !identical(unique(as.character(observations$response)), settings$response) ||
        !identical(unique(as.character(observations$season)), settings$season) ||
        anyNA(observations[observed_required]) ||
        any(!is.finite(observations$Hour)) ||
        any(!is.finite(observations$y_obs)) ||
        !all(as.character(observations$HFI_class) %in%
             names(hfi_group_colours()))) {
      stop("HFI observations do not match the prediction response/season.")
    }
    
    p <- p + ggplot2::geom_point(
      data = observations,
      mapping = ggplot2::aes(x = Hour, y = y_obs, colour = HFI_class),
      alpha = 0.38, size = 0.85, show.legend = FALSE
    )
  }
  
  # Main and supplement: identical standardised model line and confidence band.
  
  p +
    ggplot2::geom_ribbon(
      data = d,
      mapping = ggplot2::aes(
        x = Hour, ymin = lower, ymax = upper,
        fill = HFI_class, group = HFI_class
      ),
      alpha = 0.18, colour = NA, show.legend = FALSE
    ) +
    ggplot2::geom_line(
      data = d,
      mapping = ggplot2::aes(
        x = Hour, y = fit, colour = HFI_class, group = HFI_class
      ),
      linewidth = 1.05
    ) +
    hfi_class_scales() +
    ggplot2::guides(fill = "none") +
    ggplot2::scale_x_continuous(
      breaks = c(0, 6, 12, 18, 24), limits = c(0, 24),
      expand = ggplot2::expansion(mult = c(0.01, 0))
    ) +
    ggplot2::labs(
      x = "Hour of day", y = y_label, title = settings$season
    ) +
    hfi_plot_theme()
}

# Selected winter HFI contrasts for figure annotations ----------------

hfi_winter_label <- function(prediction) {
  
  d <- prediction$predictions
  contrast <- prediction$contrasts
  
  # Reuse the existing diel metric calculations.
  low <- d[d$HFI_class == "Low HFI", ]
  high <- d[d$HFI_class == "High HFI", ]
  
  low_metrics <- hfi_curve_summary(low$fit, low$Hour)
  high_metrics <- hfi_curve_summary(high$fit, high$Hour)
  
  diff_metrics <- hfi_curve_summary(
    contrast$fit, contrast$Hour
  )
  
  delta_amplitude <- high_metrics$amplitude -
    low_metrics$amplitude
  
  # Select the most relevant information for each response.
  switch(
    prediction$settings$response,
    
    activity = sprintf(
      "%s: %+.1f pp\n%s: %+.1f pp\n\u0394 amplitude: %+.1f pp",
      hfi_clock(diff_metrics$max_hour),
      diff_metrics$maximum,
      hfi_clock(diff_metrics$min_hour),
      diff_metrics$minimum,
      delta_amplitude
    ),
    
    HR = sprintf(
      "\u0394 mean: %+.1f bpm\n\u0394 amplitude: %+.1f bpm",
      diff_metrics$mean,
      delta_amplitude
    ),
    
    TB = sprintf(
      "\u0394 amplitude: %+.3f °C",
      delta_amplitude
    )
  )
}

# 3. Combined six-panel main and supplementary figures -------------------------
# Activity a/b, HR c/d, TB e/f; summer left, winter right.

make_hfi_combined_figure <- function(predictions, observations = NULL) {
  
  panel_order <- c(
    "activity_summer", "activity_winter",
    "hr_summer", "hr_winter",
    "tb_summer", "tb_winter"
  )
  
  if (is.null(predictions) ||
      !all(panel_order %in% names(predictions)) ||
      (!is.null(observations) &&
       !all(panel_order %in% names(observations)))) {
    stop("Both HFI figures need all six prediction inputs; supplement also needs observations.")
  }
  
  responses <- c("activity", "activity", "HR", "HR", "TB", "TB")
  seasons <- rep(c("Summer", "Winter"), 3L)
  
  panels <- lapply(seq_along(panel_order), function(i) {
    
    key <- panel_order[i]
    prediction <- predictions[[key]]
    
    if (is.null(prediction) ||
        !identical(prediction$settings$response, responses[i]) ||
        !identical(prediction$settings$season, seasons[i])) {
      stop("Incorrect response or season in HFI prediction panel: ", key)
    }
    
    observed_panel <- if (is.null(observations)) NULL else observations[[key]]
    
    p <- plot_hfi_diel(
      prediction,
      observations = observed_panel
    )
    
    # Highlight the most relevant winter HFI contrasts.
    if (seasons[i] == "Winter" && is.null(observations)) {
      
      p <- p +
        ggplot2::annotate(
          "label",
          x = 12,
          y = Inf,
          label = hfi_winter_label(prediction),
          vjust = 1.15,
          size = 3,
          fill = "white",
          linewidth = 0
        )
    }
    
    p +
      ggplot2::labs(
        title = if (i <= 2L) seasons[i] else NULL,
        x = if (i >= 5L) "Hour of day" else NULL,
        y = if (i %% 2L == 1L) hfi_response_label(responses[i]) else NULL
      ) +
      ggplot2::theme(
        axis.title = ggplot2::element_text(size = 10.8),
        axis.text = ggplot2::element_text(size = 9.3, colour = "black"),
        axis.line = ggplot2::element_line(linewidth = 0.38),
        axis.ticks = ggplot2::element_line(linewidth = 0.32),
        panel.grid.major.y = ggplot2::element_line(
          colour = "grey88", linewidth = 0.28
        ),
        plot.title = ggplot2::element_text(
          size = 11.5, face = "bold", hjust = 0.5
        ),
        legend.text = ggplot2::element_text(size = 9.2),
        legend.key.width = grid::unit(1.15, "cm"),
        plot.margin = ggplot2::margin(7, 8, 5, 7)
      )
  })
  
  patchwork::wrap_plots(
    panels, ncol = 2L, nrow = 3L, guides = "collect"
  ) +
    patchwork::plot_annotation(tag_levels = "a") &
    ggplot2::theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.margin = ggplot2::margin(t = 4),
      plot.tag = ggplot2::element_text(size = 11.5, face = "bold")
    )
}

# 4. Export the combined manuscript/supplement figures ------------------------

save_hfi_combined_figure <- function(
    plot, version = c("main", "supplement")
) {
  
  version <- match.arg(version)
  folder <- file.path("outputs", "combined_hfi_figures")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  
  stem <- file.path(folder, paste0("HFI_six_panel_", version))
  pdf_file <- paste0(stem, ".pdf")
  tiff_file <- paste0(stem, ".tiff")
  
  ggplot2::ggsave(
    filename = pdf_file, plot = plot,
    width = 210, height = 270, units = "mm",
    device = grDevices::cairo_pdf, bg = "white"
  )
  
  ggplot2::ggsave(
    filename = tiff_file, plot = plot,
    width = 210, height = 270, units = "mm",
    device = "tiff", dpi = 600, compression = "lzw", bg = "white"
  )
  
  c(pdf_file, tiff_file)
}

# 5. Export HFI model diagnostics ----------------------------------------------

save_hfi_diagnostics <- function(model, validation, response, season) {
  save_model_diagnostics(
    model, validation, file.path(response, season), analysis = "hfi"
  )
}
