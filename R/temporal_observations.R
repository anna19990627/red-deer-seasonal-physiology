# =============================================================================
# TEMPORAL OBSERVATIONS FOR SUPPLEMENTARY FIGURES
# =============================================================================
# Input: hourly HR or TB observations prepared for the temporal GAMM.
# Summarise measured animal-hours as descriptive background points.
# The points are descriptive summaries, whereas the model curve averages all 24 
# clock hours and excludes random intercepts.

# 1. Descriptive annual observations ------------------------------------------
# Pool the observed values within hour-of-day bins, then give each represented
# hour equal weight when summarising a day of year. 

summarise_temporal_observations <- function(dat, min_hours = 18) {
  
  # Validate the columns used to construct the descriptive annual points.
  required <- c("y", "doy", "Hour")
  missing <- setdiff(required, names(dat))
  
  if (length(missing) > 0) {
    stop("Missing temporal observation columns: ", paste(missing, collapse = ", "))
  }
  
  if (nrow(dat) == 0 || !is.numeric(dat$y) ||
      !is.numeric(dat$doy) || !is.numeric(dat$Hour)) {
    stop("Expected nonempty temporal data with numeric y, doy and Hour.")
  }
  
  if (length(min_hours) != 1 || !is.finite(min_hours) ||
      min_hours < 1 || min_hours > 24 || min_hours != floor(min_hours)) {
    stop("min_hours must be an integer from 1 to 24.")
  }
  
  # Use the actual observations. One year-day/clock-hour can include records
  # from multiple animals and years.
  hourly <- dat |>
    dplyr::filter(
      is.finite(y),
      doy %in% 1:365,
      is.finite(Hour),
      Hour >= 0,
      Hour < 24
    ) |>
    dplyr::mutate(hour_bin = as.integer(floor(Hour))) |>
    dplyr::group_by(doy, hour_bin) |>
    dplyr::summarise(
      hourly_median = stats::median(y),
      n_records = dplyr::n(),
      .groups = "drop"
    )
  
  if (nrow(hourly) == 0L) {
    stop("No valid temporal observations for the annual overlay.")
  }
  
  # Average the available hourly medians and require broad diel coverage.
  # These values are observational summaries.
  observed <- hourly |>
    dplyr::group_by(doy) |>
    dplyr::summarise(
      y_obs = mean(hourly_median),
      n_hours = dplyr::n(),
      n_records = sum(n_records),
      .groups = "drop"
    ) |>
    dplyr::filter(n_hours >= min_hours) |>
    dplyr::arrange(doy)
  
  if (nrow(observed) == 0L) {
    stop("No days meet the minimum observed-hour requirement.")
  }
  
  observed
}

# 2. Descriptive annual-average diel observations -------------------

summarise_temporal_mean_diel <- function(dat) {
  
  # Pool observations within each day-of-year and hourly bin.
  dat |>
    dplyr::filter(
      is.finite(y),
      doy %in% 1:365,
      is.finite(Hour),
      Hour >= 0,
      Hour < 24
    ) |>
    dplyr::mutate(
      Hour = as.integer(floor(Hour))
    ) |>
    dplyr::group_by(doy, Hour) |>
    dplyr::summarise(
      hourly_median = stats::median(y),
      n_records = dplyr::n(),
      .groups = "drop"
    ) |>
    
    # Give each represented day of year equal weight per hour.
    dplyr::group_by(Hour) |>
    dplyr::summarise(
      y_obs = mean(hourly_median),
      n_days = dplyr::n(),
      n_records = sum(n_records),
      .groups = "drop"
    ) |>
    dplyr::arrange(Hour)
}