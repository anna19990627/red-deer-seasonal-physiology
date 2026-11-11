
# =============================================================================
# TEMPORAL BASELINE | ANNUAL VARIATION IN DIEL AMPLITUDE
# =============================================================================
# Input: temporal GAMM (mgcv::bam) and corresponding HOURLY model data.
# This script defines functions only; it does not fit or refit GAMMs.
#
# 1. Model-derived daily diel amplitudes and uncertainty
# 2. Descriptive observed diel amplitudes (supplement)
# 3. Shared plotting style
# 4. Main manuscript figure (HR + TB)
# 5. Separate supplementary figures (HR / TB)
# 6. Export the manuscript figure
#
# Loaded automatically by tar_source("R") in _targets.R.


# 1. Model-derived diel amplitudes and confidence intervals --------------------

analyse_temporal_diel <- function(model, dat,
                                  n_draws = 2000L,
                                  seed = 12345L) {
  
  # 1.1 Input checks ----------------------------------------------------------
  
  required <- c("doy", "Hour", "population", "ID")
  missing <- setdiff(required, names(dat))
  
  if (length(missing) > 0L) {
    stop("Missing model-data columns: ", paste(missing, collapse = ", "))
  }
  
  if (nrow(dat) == 0L || length(n_draws) != 1L ||
      !is.finite(n_draws) || n_draws < 100L ||
      n_draws != floor(n_draws)) {
    stop("Expected nonempty data and an integer n_draws >= 100.")
  }
  
  population_levels <- levels(factor(dat$population))
  ID_levels <- levels(factor(dat$ID))
  
  if (!length(population_levels) || !length(ID_levels)) {
    stop("Population and ID must have valid factor levels.")
  }
  
  # 1.2 Prediction grid: 365 days x 96 quarter-hours -------------------------
  # Hour varies fastest, so each 24-h curve occupies 96 consecutive rows.
  
  hours <- seq(0, 23.75, by = 0.25)
  n_hours <- length(hours)
  n_days <- 365L
  n_draws <- as.integer(n_draws)
  
  grid <- tidyr::expand_grid(
    doy = seq_len(n_days),
    Hour = hours
  ) |>
    dplyr::mutate(
      population = factor(
        population_levels[1L],
        levels = population_levels
      ),
      ID = factor(
        ID_levels[1L],
        levels = ID_levels
      )
    )
  
  # 1.3 Linear predictor, excluding random intercepts ------------------------
  
  X_full <- stats::predict(
    model,
    newdata = as.data.frame(grid),
    type = "lpmatrix",
    discrete = FALSE
  )
  
  beta_full <- stats::coef(model)
  
  V_full <- tryCatch(
    stats::vcov(model, unconditional = TRUE),
    error = function(e) stats::vcov(model)
  )
  
  if (ncol(X_full) != length(beta_full)) {
    stop("Model coefficients and prediction matrix do not match.")
  }
  
  # Exclude population and individual random intercepts.
  # This is equivalent to setting their contributions to zero.
  
  keep <- !grepl(
    "^s\\((population|ID)\\)",
    colnames(X_full)
  )
  
  X <- X_full[, keep, drop = FALSE]
  beta <- beta_full[keep]
  V <- V_full[keep, keep, drop = FALSE]
  
  rm(X_full, V_full)
  
  # 1.4 Point-estimate diel amplitudes ----------------------------------------
  
  fitted_surface <- matrix(
    as.numeric(X %*% beta),
    nrow = n_hours,
    ncol = n_days
  )
  
  point_min_index <- apply(
    fitted_surface, 2L, which.min
  )
  
  point_max_index <- apply(
    fitted_surface, 2L, which.max
  )
  
  day_index <- seq_len(n_days)
  
  point_min <- fitted_surface[
    cbind(point_min_index, day_index)
  ]
  
  point_max <- fitted_surface[
    cbind(point_max_index, day_index)
  ]
  
  point_amplitude <- point_max - point_min
  
  # 1.5 Model-coefficient simulations ----------------------------------------
  # These are model-based simulations, not animal-level bootstraps.
  # Process one day at a time to limit memory usage.
  
  set.seed(seed)
  
  beta_draws <- t(MASS::mvrnorm(
    n = n_draws,
    mu = beta,
    Sigma = V
  ))
  
  # Store simulated daily amplitudes, extrema and clock times.
  
  amplitude_draws <- matrix(
    NA_real_, n_days, n_draws
  )
  
  min_value_draws <- matrix(
    NA_real_, n_days, n_draws
  )
  
  max_value_draws <- matrix(
    NA_real_, n_days, n_draws
  )
  
  min_hour_draws <- matrix(
    NA_real_, n_days, n_draws
  )
  
  max_hour_draws <- matrix(
    NA_real_, n_days, n_draws
  )
  
  draw_index <- seq_len(n_draws)
  
  for (day in seq_len(n_days)) {
    
    rows <- seq.int(
      (day - 1L) * n_hours + 1L,
      day * n_hours
    )
    
    daily_predictions <- X[
      rows, , drop = FALSE
    ] %*% beta_draws
    
    # Lowest and highest fitted values in each simulated diel curve.
    
    min_i <- max.col(
      -t(daily_predictions),
      ties.method = "first"
    )
    
    max_i <- max.col(
      t(daily_predictions),
      ties.method = "first"
    )
    
    min_y <- daily_predictions[
      cbind(min_i, draw_index)
    ]
    
    max_y <- daily_predictions[
      cbind(max_i, draw_index)
    ]
    
    min_value_draws[day, ] <- min_y
    max_value_draws[day, ] <- max_y
    
    min_hour_draws[day, ] <- hours[min_i]
    max_hour_draws[day, ] <- hours[max_i]
    
    amplitude_draws[day, ] <- max_y - min_y
  }
  
  if (any(!is.finite(amplitude_draws))) {
    stop("Non-finite simulated diel amplitudes.")
  }
  
  # 1.6 Pointwise 95% intervals for the annual trajectory --------------------
  
  daily_ci <- t(apply(
    amplitude_draws,
    1L,
    stats::quantile,
    probs = c(0.025, 0.975),
    names = FALSE
  ))
  
  curve <- tibble::tibble(
    doy = seq_len(n_days),
    fit = point_amplitude,
    lower = daily_ci[, 1L],
    upper = daily_ci[, 2L]
  )
  
  # 1.7 Annual extrema and associated physiological values -------------------
  
  weakest_day <- which.min(point_amplitude)
  strongest_day <- which.max(point_amplitude)
  
  # Reidentify the weakest and strongest day in each simulation.
  
  sim_weakest_day <- max.col(
    -t(amplitude_draws),
    ties.method = "first"
  )
  
  sim_strongest_day <- max.col(
    t(amplitude_draws),
    ties.method = "first"
  )
  
  # Each simulation must use its own selected weakest/strongest day.
  
  weak_index <- cbind(
    sim_weakest_day, draw_index
  )
  
  strong_index <- cbind(
    sim_strongest_day, draw_index
  )
  
  # Point estimates
  
  estimates <- c(
    
    mean_amplitude = mean(point_amplitude),
    
    minimum_amplitude = point_amplitude[weakest_day],
    minimum_day = weakest_day,
    
    weakest_daily_minimum_value = point_min[weakest_day],
    weakest_daily_minimum_hour = hours[
      point_min_index[weakest_day]
    ],
    
    weakest_daily_maximum_value = point_max[weakest_day],
    weakest_daily_maximum_hour = hours[
      point_max_index[weakest_day]
    ],
    
    maximum_amplitude = point_amplitude[strongest_day],
    maximum_day = strongest_day,
    
    strongest_daily_minimum_value = point_min[strongest_day],
    strongest_daily_minimum_hour = hours[
      point_min_index[strongest_day]
    ],
    
    strongest_daily_maximum_value = point_max[strongest_day],
    strongest_daily_maximum_hour = hours[
      point_max_index[strongest_day]
    ],
    
    amplitude_range =
      point_amplitude[strongest_day] -
      point_amplitude[weakest_day]
  )
  
  # Simulation-derived values
  
  metric_draws <- list(
    
    mean_amplitude = colMeans(amplitude_draws),
    
    minimum_amplitude = amplitude_draws[weak_index],
    minimum_day = sim_weakest_day,
    
    weakest_daily_minimum_value =
      min_value_draws[weak_index],
    
    weakest_daily_minimum_hour =
      min_hour_draws[weak_index],
    
    weakest_daily_maximum_value =
      max_value_draws[weak_index],
    
    weakest_daily_maximum_hour =
      max_hour_draws[weak_index],
    
    maximum_amplitude = amplitude_draws[strong_index],
    maximum_day = sim_strongest_day,
    
    strongest_daily_minimum_value =
      min_value_draws[strong_index],
    
    strongest_daily_minimum_hour =
      min_hour_draws[strong_index],
    
    strongest_daily_maximum_value =
      max_value_draws[strong_index],
    
    strongest_daily_maximum_hour =
      max_hour_draws[strong_index],
    
    amplitude_range =
      amplitude_draws[strong_index] -
      amplitude_draws[weak_index]
  )
  
  # 1.8 Circular confidence intervals for dates and clock times --------------
  
  # Dates wrap around the end of the year.
  date_interval <- function(draw_days, reference_day) {
    
    offsets <- (
      (draw_days - reference_day + 182.5) %% 365
    ) - 182.5
    
    ci <- unname(stats::quantile(
      offsets,
      c(0.025, 0.975)
    ))
    
    ((reference_day + ci - 1) %% 365) + 1
  }
  
  # Clock times wrap around midnight.
  clock_interval <- function(draw_hours, reference_hour) {
    
    offsets <- (
      (draw_hours - reference_hour + 12) %% 24
    ) - 12
    
    ci <- unname(stats::quantile(
      offsets,
      c(0.025, 0.975)
    ))
    
    (reference_hour + ci) %% 24
  }
  
  # 1.9 Assemble the summary metrics table -----------------------------------
  
  metrics <- dplyr::bind_rows(
    lapply(names(estimates), function(field) {
      
      draws <- metric_draws[[field]]
      estimate <- unname(estimates[[field]])
      
      ci <- if (field %in% c(
        "minimum_day", "maximum_day"
      )) {
        
        date_interval(draws, estimate)
        
      } else if (grepl("_hour$", field)) {
        
        clock_interval(draws, estimate)
        
      } else {
        
        unname(stats::quantile(
          draws, c(0.025, 0.975)
        ))
      }
      
      tibble::tibble(
        metric = field,
        estimate = estimate,
        lower_95 = ci[1L],
        upper_95 = ci[2L],
        n_draws = n_draws
      )
    })
  )
  
  # 1.10 Return results -------------------------------------------------------
  
  list(
    curve = curve,
    metrics = metrics,
    settings = list(
      interval_minutes = 15L,
      n_draws = n_draws,
      seed = seed,
      random_effects =
        "population and ID random intercepts excluded"
    )
  )
}


# 2. Observed diel amplitude for supplementary figures -------------------------

summarise_observed_diel <- function(
    dat,
    min_hours = 18L,
    method = c("smoothed", "raw"),
    k_hour = 6L
) {
  
  # Calculate pooled observed DOY x hour medians, as in the other
  # temporal supplementary plots.
  #
  # By default, a cyclic GAM is fitted to those 24 hourly medians
  # before calculating the diel amplitude.
  #
  # These are descriptive pooled values, not individual-day ranges.
  
  method <- match.arg(method)
  
  required <- c("doy", "Hour", "y")
  missing <- setdiff(required, names(dat))
  
  if (length(missing) > 0L) {
    stop("Missing observed-data columns: ",
         paste(missing, collapse = ", "))
  }
  
  if (length(min_hours) != 1L ||
      !is.finite(min_hours) ||
      min_hours < 2L || min_hours > 24L ||
      min_hours != floor(min_hours)) {
    stop("min_hours must be an integer from 2 to 24.")
  }
  
  if (length(k_hour) != 1L ||
      !is.finite(k_hour) ||
      k_hour < 4L ||
      k_hour > min_hours ||
      k_hour != floor(k_hour)) {
    stop("k_hour must be an integer between 4 and min_hours.")
  }
  
  # 2.1 Pooled observed hourly medians ----------------------------------------
  
  hourly <- dat |>
    dplyr::filter(
      is.finite(y),
      doy %in% 1:365,
      is.finite(Hour),
      Hour >= 0,
      Hour < 24
    ) |>
    dplyr::mutate(
      hour_bin = as.integer(floor(Hour)),
      hour = hour_bin + 0.5
    ) |>
    dplyr::group_by(doy, hour_bin, hour) |>
    dplyr::summarise(
      hourly_median = stats::median(y),
      n_records = dplyr::n(),
      .groups = "drop"
    )
  
  # 2.2 Calculate amplitude for each DOY -------------------------------------
  
  days <- split(hourly, hourly$doy)
  
  hours <- seq(0, 23.75, by = 0.25)
  
  purrr::map_dfr(days, function(day) {
    
    if (nrow(day) < min_hours) {
      return(NULL)
    }
    
    if (method == "raw") {
      
      # Unsmoothed maximum minus minimum
      amplitude <- diff(range(day$hourly_median))
      
    } else {
      
      # Smooth observed hourly medians over the 24-h cycle
      smooth <- mgcv::gam(
        hourly_median ~ s(hour, bs = "cc", k = k_hour),
        data = as.data.frame(day),
        knots = list(hour = c(0, 24)),
        method = "REML"
      )
      
      smoothed <- as.numeric(stats::predict(
        smooth,
        newdata = data.frame(hour = hours)
      ))
      
      amplitude <- diff(range(smoothed))
    }
    
    tibble::tibble(
      doy = day$doy[1L],
      observed_amplitude = amplitude,
      n_hours = nrow(day),
      n_records = sum(day$n_records)
    )
  }) |>
    dplyr::arrange(doy)
}


# 3. Shared plotting style -----------------------------------------------------

plot_temporal_diel_amplitude <- function(
    result,
    y_label,
    observed = NULL
) {
  
  month_breaks <- as.integer(format(
    as.Date(sprintf("2001-%02d-15", 1:12)),
    "%j"
  ))
  
  p <- ggplot2::ggplot(
    result$curve,
    ggplot2::aes(x = doy)
  )
  
  # 3.1 Observed points (supplement only) -------------------------------------
  
  if (!is.null(observed)) {
    
    p <- p + ggplot2::geom_point(
      data = observed,
      mapping = ggplot2::aes(
        x = doy,
        y = observed_amplitude
      ),
      inherit.aes = FALSE,
      colour = "grey45",
      alpha = 0.35,
      size = 0.8
    )
  }
  
  # 3.2 Model predictions and confidence interval ----------------------------
  
  p +
    ggplot2::geom_ribbon(
      ggplot2::aes(
        ymin = lower,
        ymax = upper
      ),
      fill = "grey75",
      alpha = 0.40
    ) +
    ggplot2::geom_line(
      ggplot2::aes(y = fit),
      colour = "black",
      linewidth = 1.15
    ) +
    ggplot2::scale_x_continuous(
      breaks = month_breaks,
      labels = month.abb,
      limits = c(1, 365),
      expand = ggplot2::expansion(
        mult = c(0.01, 0.01)
      )
    ) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(
        mult = c(0.04, 0.08)
      )
    ) +
    ggplot2::labs(
      x = "Month",
      y = y_label
    ) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(
      axis.title = ggplot2::element_text(
        size = 11.5
      ),
      axis.text = ggplot2::element_text(
        size = 10.2,
        colour = "black"
      ),
      axis.line = ggplot2::element_line(
        linewidth = 0.48,
        colour = "black"
      ),
      axis.ticks = ggplot2::element_line(
        linewidth = 0.42,
        colour = "black"
      ),
      panel.grid.major.y = ggplot2::element_line(
        colour = "grey88",
        linewidth = 0.32
      ),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )
}


# 4. Annotate annual minimum and maximum diel amplitude --------

add_temporal_diel_extrema <- function(
    plot, result, unit, digits = 1,
    min_offset = c(25, 0.12),
    max_offset = c(25, -0.12)
) {
  
  curve <- result$curve
  
  # 4.1 Identify annual extrema -------------------------------
  
  min_i <- which.min(curve$fit)
  max_i <- which.max(curve$fit)
  
  y_span <- diff(range(curve$fit))
  
  # 4.2 Convert day of year to English calendar date ----------
  
  format_day <- function(doy) {
    
    date <- as.Date("2001-01-01") + doy - 1L
    
    paste(
      format(date, "%d"),
      month.abb[as.integer(format(date, "%m"))]
    )
  }
  
  # 4.3 Prepare labels and positions --------------------------
  
  extrema <- tibble::tibble(
    type = c("Minimum", "Maximum"),
    
    doy = c(
      curve$doy[min_i],
      curve$doy[max_i]
    ),
    
    value = c(
      curve$fit[min_i],
      curve$fit[max_i]
    ),
    
    dx = c(min_offset[1], max_offset[1]),
    dy = c(min_offset[2], max_offset[2])
  ) |>
    dplyr::mutate(
      label_x = pmax(15, pmin(350, doy + dx)),
      label_y = value + dy * y_span,
      
      label = paste0(
        type, "\n",
        sprintf("%.*f", digits, value), " ", unit, "\n",
        format_day(doy)
      )
    )
  
  # 4.4 Add connectors, markers and labels --------------------
  
  plot +
    ggplot2::geom_segment(
      data = extrema,
      ggplot2::aes(
        x = doy, y = value,
        xend = label_x, yend = label_y
      ),
      inherit.aes = FALSE,
      colour = "grey55",
      linewidth = 0.35
    ) +
    
    ggplot2::geom_point(
      data = extrema,
      ggplot2::aes(x = doy, y = value),
      inherit.aes = FALSE,
      shape = 21,
      fill = "white",
      colour = "black",
      stroke = 0.6,
      size = 2
    ) +
    
    ggplot2::geom_label(
      data = extrema,
      ggplot2::aes(
        x = label_x,
        y = label_y,
        label = label
      ),
      inherit.aes = FALSE,
      fill = "white",
      colour = "black",
      size = 3,
      fontface = "plain",
      lineheight = 1.1,
      linewidth = 0.0
    )
}

# 4. Main manuscript figure: HR + TB ------------------------------------------

assemble_temporal_diel_panels <- function(p_hr, p_tb) {
  
  tag_theme <- ggplot2::theme(
    plot.tag = ggplot2::element_text(
      face = "bold",
      size = 14
    ),
    plot.tag.position = c(0.02, 0.98)
  )
  
  # 4.1 Combine plots horizontally -------------------------------------------
  
  fig_annual_core <- patchwork::wrap_plots(
    p_hr + ggplot2::labs(tag = "a") + tag_theme,
    p_tb + ggplot2::labs(tag = "b") + tag_theme,
    ncol = 2,
    widths = c(1, 1)
  )
  
  # 4.2 Match the layout of the other manuscript figures ---------------------
  
  patchwork::wrap_plots(
    patchwork::plot_spacer(),
    fig_annual_core,
    patchwork::plot_spacer(),
    ncol = 1,
    heights = c(0.15, 0.70, 0.15)
  )
}


# 5. Main manuscript figure: HR + TB --------------------------

make_temporal_diel_figure <- function(hr_result, tb_result) {
  
  # 5.1 Heart rate --------------------------------------------
  
  hr <- plot_temporal_diel_amplitude(
    hr_result,
    "Diel heart-rate amplitude (bpm)"
  )
  
  hr <- add_temporal_diel_extrema(
    plot = hr,
    result = hr_result,
    unit = "bpm",
    digits = 1,
    min_offset = c(-5, 0.13),
    max_offset = c(10, -0.20)
  )
  
  # 5.2 Rumen temperature ------------------------------------
  
  tb <- plot_temporal_diel_amplitude(
    tb_result,
    "Diel rumen-temperature amplitude (°C)"
  )
  
  tb <- add_temporal_diel_extrema(
    plot = tb,
    result = tb_result,
    unit = "°C",
    digits = 3,
    min_offset = c(-60, 0.10),
    max_offset = c(0, -0.20)
  )
  
  # 5.3 Combine panels ---------------------------------------
  
  assemble_temporal_diel_panels(hr, tb)
}



# 5. Supplementary figures: separate HR and TB -------------------------------

make_temporal_diel_supplement_plot <- function(
    result,
    dat,
    y_label,
    min_hours = 18L,
    method = "smoothed",
    k_hour = 6L
) {
  
  # 5.1 Calculate descriptive observed amplitudes ----------------------------
  
  observed <- summarise_observed_diel(
    dat,
    min_hours = min_hours,
    method = method,
    k_hour = k_hour
  )
  
  # 5.2 Plot observations with model predictions ------------------------------
  
  plot_temporal_diel_amplitude(
    result,
    y_label = y_label,
    observed = observed
  ) +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      axis.title = ggplot2::element_text(
        size = 13
      ),
      axis.text = ggplot2::element_text(
        size = 11,
        colour = "black"
      ),
      axis.line = ggplot2::element_line(
        linewidth = 0.5,
        colour = "black"
      ),
      axis.ticks = ggplot2::element_line(
        linewidth = 0.4,
        colour = "black"
      ),
      panel.grid.major.y = ggplot2::element_line(
        colour = "grey88",
        linewidth = 0.3
      ),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )
}


# 6. Export clean manuscript figure -----------------------------------------

save_temporal_diel_figure <- function(
    plot,
    folder = "outputs/temporal_figures"
) {
  
  dir.create(
    folder,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  pdf_file <- file.path(
    folder,
    "diel_amplitude_annual_HR_TB.pdf"
  )
  
  tiff_file <- file.path(
    folder,
    "diel_amplitude_annual_HR_TB.tiff"
  )
  
  # 6.1 Vector PDF -----------------------------------------------------------
  
  ggplot2::ggsave(
    filename = pdf_file,
    plot = plot,
    width = 297,
    height = 210,
    units = "mm",
    device = "pdf",
    useDingbats = FALSE,
    bg = "white"
  )
  
  # 6.2 High-resolution TIFF -------------------------------------------------
  
  if (requireNamespace("ragg", quietly = TRUE)) {
    
    ggplot2::ggsave(
      filename = tiff_file,
      plot = plot,
      device = ragg::agg_tiff,
      width = 297,
      height = 210,
      units = "mm",
      dpi = 600,
      compression = "lzw",
      bg = "white"
    )
    
    return(c(pdf_file, tiff_file))
  }
  
  message(
    "'ragg' is not installed; only the PDF was exported."
  )
  
  pdf_file
}

