# =============================================================================
# ANNUAL EXTREMA AND TRANSITION METRICS
# =============================================================================
# Definitions are retained from the uploaded code, including the autumn shoulder
# search between 1 September and 20 October. These are point estimates.
# Uncertainty simulations are in temporal_uncertainty.R.
# Functions only: sourcing this file does not run analyses.

# 1. Interpolate a threshold-crossing date -------------------------

temporal_crossing <- function(x, y, threshold, direction) {

  i <- if (direction == "up") {
    which(y >= threshold)[1]
  } else {
    which(y <= threshold)[1]
  }

  if (is.na(i)) return(NA_real_)
  if (i == 1) return(x[1])

  x0 <- x[i - 1]
  x1 <- x[i]
  y0 <- y[i - 1]
  y1 <- y[i]

  if (abs(y1 - y0) < .Machine$double.eps) return(x1)

  x0 + (threshold - y0) * (x1 - x0) / (y1 - y0)
}


# 2. Approximate the daily slope -----------------------------------

temporal_slope <- function(y) {
  n <- length(y)

  c(
    y[2] - y[1],
    (y[3:n] - y[1:(n - 2)]) / 2,
    y[n] - y[n - 1]
  )
}


# 3. Extract HR or TB annual metrics -------------------------------

extract_temporal_metrics <- function(pred, response = c("HR", "TB")) {

  response <- match.arg(response)

  pred <- pred[order(pred$doy), ]
  doy <- pred$doy
  fit <- pred$fit
  n <- length(fit)

  if (n != 365 || !identical(as.integer(doy), 1:365) ||
      any(!is.finite(fit))) {
    stop("Expected 365 valid annual predictions.")
  }

  # 1. Annual minimum and maximum
  min_i <- which.min(fit)
  max_i <- min_i - 1 + which.max(fit[min_i:n])

  if (max_i <= min_i) {
    stop("Annual maximum not found after minimum.")
  }

  minimum <- fit[min_i]
  maximum <- fit[max_i]
  amplitude <- maximum - minimum

  # 2. Spring transition (20–80%)
  spring <- min_i:max_i

  spring_20 <- temporal_crossing(
    doy[spring], fit[spring],
    minimum + 0.20 * amplitude, "up"
  )

  spring_80 <- temporal_crossing(
    doy[spring], fit[spring],
    minimum + 0.80 * amplitude, "up"
  )

  # Shared results
  result <- list(
    curve = pred,
    minimum_day = doy[min_i],
    minimum_value = minimum,
    maximum_day = doy[max_i],
    maximum_value = maximum,
    amplitude = amplitude,
    spring_20 = spring_20,
    spring_80 = spring_80,
    spring_duration = spring_80 - spring_20,
    reduction_percent = 100 * amplitude / maximum
  )

  # 3. Heart-rate-specific transitions
  if (response == "HR") {

    # Identify the autumn shoulder:
    # the flattest part of the curve before winter decline.

    slope <- temporal_slope(fit)

    autumn_start <- as.integer(
      as.Date("2001-09-01") - as.Date("2001-01-01")
    ) + 1L

    autumn_end <- as.integer(
      as.Date("2001-10-20") - as.Date("2001-01-01")
    ) + 1L

    autumn_days <- which(
      doy >= autumn_start & doy <= autumn_end
    )

    # Find the day with slope closest to zero
    turn_i <- autumn_days[
      which.min(abs(slope[autumn_days]))
    ]

    # Post-peak decline
    post <- max_i:turn_i
    post_drop <- maximum - fit[turn_i]

    post_20 <- temporal_crossing(
      doy[post], fit[post],
      maximum - 0.20 * post_drop, "down"
    )

    post_80 <- temporal_crossing(
      doy[post], fit[post],
      maximum - 0.80 * post_drop, "down"
    )

    # Winter decline crosses the calendar-year boundary
    winter_doy <- c(doy[turn_i:n], doy[1:min_i] + 365)
    winter_fit <- c(fit[turn_i:n], fit[1:min_i])

    winter_drop <- fit[turn_i] - minimum

    winter_20 <- temporal_crossing(
      winter_doy, winter_fit,
      fit[turn_i] - 0.20 * winter_drop, "down"
    )

    winter_80 <- temporal_crossing(
      winter_doy, winter_fit,
      fit[turn_i] - 0.80 * winter_drop, "down"
    )

    result$turning_day <- doy[turn_i]
    result$turning_value <- fit[turn_i]
    result$post_20 <- post_20
    result$post_80 <- post_80
    result$post_duration <- post_80 - post_20
    result$winter_20 <- winter_20
    result$winter_80 <- winter_80
    result$winter_duration <- winter_80 - winter_20
  }

  # 4. Rumen-temperature-specific autumn transition
  if (response == "TB") {

    autumn_doy <- c(doy[max_i:n], doy[1:min_i] + 365)
    autumn_fit <- c(fit[max_i:n], fit[1:min_i])

    autumn_20 <- temporal_crossing(
      autumn_doy, autumn_fit,
      maximum - 0.20 * amplitude, "down"
    )

    autumn_80 <- temporal_crossing(
      autumn_doy, autumn_fit,
      maximum - 0.80 * amplitude, "down"
    )

    result$autumn_20 <- autumn_20
    result$autumn_80 <- autumn_80
    result$autumn_duration <- autumn_80 - autumn_20
    result$elevated_phase_duration <- autumn_20 - spring_80
    result$low_phase_duration <- 365 + spring_20 - autumn_80
  }

  result
}
