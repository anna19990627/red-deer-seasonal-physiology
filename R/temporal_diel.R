# =============================================================================
# TEMPORAL DIEL AMPLITUDE AND UNCERTAINTY
# =============================================================================
# Input: fitted temporal GAMMs and their corresponding hourly HR/TB datasets.
# Estimate daily max-minus-min amplitudes and model-based uncertainty.
# Observed amplitudes are descriptive summaries, not model-adjusted predictions.

# 1. Model-predicted diel amplitude --------------------------------------------
# Predict at 15-minute intervals for all 365 days, then simulate uncertainty.

analyse_temporal_diel <- function(
    model,
    dat,
    n_draws = 2000L,
    seed = 12345L
) {
  
  # Check that the model data and simulation settings are usable.
  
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
  
  # These factor levels are placeholders; random intercepts are excluded.
  population_levels <- levels(factor(dat$population))
  ID_levels <- levels(factor(dat$ID))
  
  if (!length(population_levels) || !length(ID_levels)) {
    stop("Population and ID must have valid factor levels.")
  }
  
  # Prediction grid: 365 days × 96 quarter-hour times (15-minute spacing).
  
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
  
  # X links prediction points to coefficients; V describes their uncertainty.
  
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
  
  # Focus on the shared temporal pattern, not any particular animal or population.
  
  keep <- !grepl(
    "^s\\((population|ID)\\)",
    colnames(X_full)
  )
  
  X <- X_full[, keep, drop = FALSE]
  beta <- beta_full[keep]
  V <- V_full[keep, keep, drop = FALSE]
  
  rm(X_full, V_full)
  
  # Reshape predictions into a 96-times-by-365-days matrix and find
  # the maximum minus minimum within each day.
  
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
  
  # Select each day's minimum and maximum by row/column index.
  day_index <- seq_len(n_days)
  
  point_min <- fitted_surface[
    cbind(point_min_index, day_index)
  ]
  
  point_max <- fitted_surface[
    cbind(point_max_index, day_index)
  ]
  
  point_amplitude <- point_max - point_min
  
  # Draw plausible coefficients, without refitting the GAMM or resampling animals.
  
  set.seed(seed)
  
  beta_draws <- t(MASS::mvrnorm(
    n = n_draws,
    mu = beta,
    Sigma = V
  ))
  
  # Store simulated daily minima, maxima, times and amplitudes.
  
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
  
  # Work through days separately to keep memory use manageable.
  for (day in seq_len(n_days)) {
    
    rows <- seq.int(
      (day - 1L) * n_hours + 1L,
      day * n_hours
    )
    
    daily_predictions <- X[
      rows, , drop = FALSE
    ] %*% beta_draws
    
    # For each simulated curve, locate the lowest and highest clock time.
    # max.col() works by row, so transpose the daily prediction matrix.
    
    min_i <- max.col(
      -t(daily_predictions),
      ties.method = "first"
    )
    
    max_i <- max.col(
      t(daily_predictions),
      ties.method = "first"
    )
    
    # Read the values at the selected times and store that day's results.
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
  
  # Pointwise 95% intervals for diel amplitude on each calendar day.
  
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
  
  # The weakest/strongest day is where the fitted diel amplitude is smallest/largest.
  
  weakest_day <- which.min(point_amplitude)
  strongest_day <- which.max(point_amplitude)
  
  # Re-select these days for every simulated curve; their dates can move.
  
  sim_weakest_day <- max.col(
    -t(amplitude_draws),
    ties.method = "first"
  )
  
  sim_strongest_day <- max.col(
    t(amplitude_draws),
    ties.method = "first"
  )
  
  # Link each simulated extrema day to its corresponding coefficient draw.
  
  weak_index <- cbind(
    sim_weakest_day, draw_index
  )
  
  strong_index <- cbind(
    sim_strongest_day, draw_index
  )
  
  # Point estimates from the fitted curve.
  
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
  
  # Matching estimates from the simulated curves for confidence intervals.
  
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
  
  # Circular intervals avoid false separation at 31 Dec/1 Jan or midnight.
  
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
  
  # Report point estimates and their 95% simulation intervals in one table.
  
  metrics <- dplyr::bind_rows(
    lapply(names(estimates), function(field) {
      
      draws <- metric_draws[[field]]
      estimate <- unname(estimates[[field]])
      
      # Choose a circular interval for dates/times; ordinary quantiles otherwise.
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
  
  # A nearly constant annual amplitude has no unique extrema dates.
  if (diff(range(point_amplitude)) <=
      100 * .Machine$double.eps * max(1, abs(fitted_surface))) {
    undefined <- metrics$metric %in% c("minimum_day", "maximum_day") |
      grepl("^(weakest|strongest)_daily_", metrics$metric)
    metrics[undefined, c("estimate", "lower_95", "upper_95")] <- NA_real_
  }
  
  # Provide the annual amplitude curve, summary metrics and analysis settings.
  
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

# 2. Descriptive observed diel amplitude ---------------------------------------
# Pool observed hourly medians across animals and years for supplementary plots.

summarise_observed_diel <- function(
    dat,
    min_hours = 18L,
    method = c("smoothed", "raw"),
    k_hour = 6L
) {
  
  # Validate the requested smoothing method and required input columns.
  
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
  
  # Pool observations by day of year and clock hour across animals and years.
  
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
  
  # Require at least min_hours observed hours per day of year.
  
  days <- split(hourly, hourly$doy)
  
  # The optional smoother is evaluated every 15 minutes.
  hours <- seq(0, 23.75, by = 0.25)
  
  purrr::map_dfr(days, function(day) {
    
    if (nrow(day) < min_hours) {
      return(NULL)
    }
    
    if (method == "raw") {
      
      amplitude <- diff(range(day$hourly_median))
      
    } else {
      
      # A small cyclic GAM smooths the 24-hour descriptive profile.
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
    
    # Keep the amplitude and its observation count for this calendar day.
    tibble::tibble(
      doy = day$doy[1L],
      observed_amplitude = amplitude,
      n_hours = nrow(day),
      n_records = sum(day$n_records)
    )
  }) |>
    dplyr::arrange(doy)
}
