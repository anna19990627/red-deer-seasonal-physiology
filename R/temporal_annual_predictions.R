# =============================================================================
# ANNUAL PREDICTIONS AND TEMPORAL METRICS
# =============================================================================
# Input: fitted temporal GAMMs and their corresponding HR/TB datasets.
# Predict annual curves, extract extrema and transitions, and estimate uncertainty.
# Model predictions average 24 hours equally and exclude random intercepts.

# 1. Annual predictions and pointwise intervals --------------------------------
# Return the daily prediction matrix as well when return_X = TRUE.

predict_temporal_annual <- function(model, dat, return_X = FALSE) {
  
  # Create a prediction grid for every hour of the year.
  # Population and ID are placeholders required for prediction.
  grid <- tidyr::expand_grid(
    doy = 1:365,
    Hour = 0:23
  ) |>
    dplyr::mutate(
      population = factor(
        levels(factor(dat$population))[1],
        levels = levels(factor(dat$population))
      ),
      ID = factor(
        levels(factor(dat$ID))[1],
        levels = levels(factor(dat$ID))
      )
    )
  
  # Create the prediction matrix linking model coefficients to predictions.
  X <- predict(
    model,
    newdata = grid,
    type = "lpmatrix"
  )
  
  # Exclude population and individual random effects.
  re_cols <- grepl(
    "^s\\((population|ID)\\)",
    colnames(X)
  )
  X[, re_cols] <- 0
  
  # Average all 24 hours equally to obtain one prediction per day.
  X_daily <- rowsum(
    X,
    group = grid$doy,
    reorder = TRUE
  ) / 24
  
  # Calculate daily predictions and pointwise 95% confidence intervals.
  predictions <- dplyr::bind_cols(
    tibble::tibble(doy = 1:365),
    linear_estimates(X_daily, model)
  )
  
  # Return the prediction matrix when needed for coefficient simulations.
  if (return_X) {
    return(list(predictions = predictions, X = X_daily))
  }
  
  predictions
}

# 2. Helpers for annual metrics ------------------------------------------------

# Estimate the first threshold crossing by linear interpolation
# between consecutive daily predictions.
temporal_crossing <- function(x, y, threshold, direction) {
  
  # Find the first prediction that reaches or passes the threshold.
  i <- if (direction == "up") {
    which(y >= threshold)[1]
  } else {
    which(y <= threshold)[1]
  }
  
  if (is.na(i)) return(NA_real_)
  if (i == 1) return(x[1])
  
  # Extract the predictions immediately before and after the crossing.
  x0 <- x[i - 1]
  x1 <- x[i]
  y0 <- y[i - 1]
  y1 <- y[i]
  
  if (abs(y1 - y0) < .Machine$double.eps) return(x1)
  
  # Interpolate the day on which the threshold is reached.
  x0 + (threshold - y0) * (x1 - x0) / (y1 - y0)
}

# Estimate how quickly the fitted trajectory changes on each day.
# Use one-sided differences at the beginning and end of the year.
temporal_slope <- function(y) {
  n <- length(y)
  
  c(
    y[2] - y[1],
    (y[3:n] - y[1:(n - 2)]) / 2,
    y[n] - y[n - 1]
  )
}

# 3. Annual extrema and seasonal transitions -----------------------------------
# HR and TB use different definitions for the declining phases.

extract_temporal_metrics <- function(pred, response = c("HR", "TB")) {
  
  response <- match.arg(response)
  
  # Ensure that one valid prediction is available for each day of the year.
  pred <- pred[order(pred$doy), ]
  doy <- pred$doy
  fit <- pred$fit
  n <- length(fit)
  
  if (n != 365 || !identical(as.integer(doy), 1:365) ||
      any(!is.finite(fit))) {
    stop("Expected 365 valid annual predictions.")
  }
  
  # Return missing timing and transition metrics if the annual curve is flat.
  unavailable <- function(reason, constant = FALSE) {
    fields <- c(
      "minimum_day", "minimum_value", "maximum_day", "maximum_value",
      "amplitude", "spring_20", "spring_80", "spring_duration",
      "reduction_percent",
      if (response == "HR")
        c("turning_day", "turning_value", "post_20", "post_80",
          "post_duration", "winter_20", "winter_80", "winter_duration")
      else
        c("autumn_20", "autumn_80", "autumn_duration",
          "elevated_phase_duration", "low_phase_duration")
    )
    
    result <- c(
      list(curve = pred),
      setNames(as.list(rep(NA_real_, length(fields))), fields)
    )
    
    if (constant) {
      result$minimum_value <- result$maximum_value <- mean(fit)
      result$amplitude <- 0
      result$reduction_percent <- if (mean(fit) != 0) 0 else NA_real_
    }
    result$metric_status <- reason
    result
  }
  
  if (diff(range(fit)) <= 100 * .Machine$double.eps * max(1, abs(fit))) {
    return(unavailable("No annual variation: extrema dates and phases undefined", TRUE))
  }
  
  
  # Reorder the annual cycle so that it starts and ends at the annual minimum.
  min_i <- which.min(fit)
  
  cycle_doy <- seq.int(min_i, min_i + n)
  cycle_index <- ((cycle_doy - 1L) %% n) + 1L
  cycle_fit <- fit[cycle_index]
  
  peak_i <- which.max(cycle_fit)
  
  minimum <- cycle_fit[1L]
  maximum <- cycle_fit[peak_i]
  amplitude <- maximum - minimum
  
  # Find the 20% and 80% crossings between two points in the cycle.
  transition <- function(start_i, end_i) {
    
    i <- seq.int(start_i, end_i)
    
    from <- cycle_fit[start_i]
    to <- cycle_fit[end_i]
    change <- to - from
    
    direction <- if (change > 0) "up" else "down"
    
    vapply(
      c(0.20, 0.80),
      function(p) {
        temporal_crossing(
          cycle_doy[i], cycle_fit[i],
          from + p * change, direction
        )
      },
      numeric(1)
    )
  }
  
  # Spring transition: 20–80% of the annual rise.
  spring <- transition(1L, peak_i)
  
  result <- list(
    curve = pred,
    minimum_day = doy[min_i],
    minimum_value = minimum,
    maximum_day = doy[cycle_index[peak_i]],
    maximum_value = maximum,
    amplitude = amplitude,
    spring_20 = spring[1],
    spring_80 = spring[2],
    spring_duration = spring[2] - spring[1],
    reduction_percent = 100 * amplitude / maximum
  )
  
  # Heart rate: post-peak decline and winter downregulation.
  if (response == "HR") {
    
    # Autumn shoulder: the flattest day between 1 September and 20 October.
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
    
    turn_i <- autumn_days[
      which.min(abs(slope[autumn_days]))
    ]
    
    turn_position <- match(turn_i, cycle_index)
    
    # The shoulder must occur between the peak and the next minimum.
    valid_turn <- turn_position > peak_i &&
      turn_position < length(cycle_doy) &&
      fit[turn_i] > minimum &&
      fit[turn_i] < maximum
    
    if (valid_turn) {
      
      post <- transition(peak_i, turn_position)
      winter <- transition(turn_position, length(cycle_doy))
      
      result$turning_day <- doy[turn_i]
      result$turning_value <- fit[turn_i]
      
      result$post_20 <- post[1]
      result$post_80 <- post[2]
      result$post_duration <- post[2] - post[1]
      
      result$winter_20 <- winter[1]
      result$winter_80 <- winter[2]
      result$winter_duration <- winter[2] - winter[1]
      
    } else {
      
      result$turning_day <- NA_real_
      result$turning_value <- NA_real_
      
      result$post_20 <- NA_real_
      result$post_80 <- NA_real_
      result$post_duration <- NA_real_
      
      result$winter_20 <- NA_real_
      result$winter_80 <- NA_real_
      result$winter_duration <- NA_real_
      
      result$metric_status <- "No valid autumn shoulder"
    }
  }
  
  # Rumen temperature: autumn decline and warm/cool phases.
  if (response == "TB") {
    
    autumn <- transition(peak_i, length(cycle_doy))
    
    result$autumn_20 <- autumn[1]
    result$autumn_80 <- autumn[2]
    result$autumn_duration <- autumn[2] - autumn[1]
    
    result$elevated_phase_duration <- autumn[1] - spring[2]
    result$low_phase_duration <- spring[1] + n - autumn[2]
  }
  
  result
}


# 4. Uncertainty in annual metrics ---------------------------------------------

# Calculates 95% confidence intervals for the annual metrics.
# Simulate model coefficients and recalculate each metric.
# Generates 2,000 plausible curves based on the uncertainty of the model coefficients

simulate_temporal_metrics <- function(
    model, dat, point_metrics, response,
    n_draws = 2000L, seed = 12345L
) {
  
  # Get the prediction matrix used for the annual trajectory.
  pred <- predict_temporal_annual(
    model, dat, return_X = TRUE
  )
  X <- pred$X
  
  # Extract model coefficients and their covariance matrix.
  beta <- coef(model)
  V <- model_covariance(model)
  
  # Draw plausible coefficient sets from their estimated covariance.
  set.seed(seed)
  beta_draws <- MASS::mvrnorm(
    n = n_draws,
    mu = beta,
    Sigma = V
  )
  
  # Generate an annual trajectory for each simulated coefficient set.
  simulated_curves <- X %*% t(beta_draws)
  
  # Select the numerical metrics for which confidence intervals are required.
  fields <- names(point_metrics)[
    vapply(
      point_metrics,
      function(x) is.numeric(x) && length(x) == 1L,
      logical(1)
    )
  ]
  
  # Recalculate the annual metrics for each simulated trajectory.
  simulated_metrics <- vapply(
    seq_len(n_draws),
    function(i) {
      
      result <- tryCatch(
        extract_temporal_metrics(
          tibble::tibble(
            doy = 1:365,
            fit = simulated_curves[, i]
          ),
          response
        ),
        error = function(e) NULL
      )
      
      if (is.null(result)) {
        return(rep(NA_real_, length(fields)))
      }
      
      vapply(
        fields,
        function(name) as.numeric(result[[name]]),
        numeric(1)
      )
    },
    numeric(length(fields))
  )
  
  
  # Treat dates as circular variables to account for the year boundary.
  # Use ordinary quantiles for values, amplitudes and durations.
  date_fields <- c(
    "minimum_day", "maximum_day", "turning_day",
    "spring_20", "spring_80",
    "post_20", "post_80",
    "winter_20", "winter_80",
    "autumn_20", "autumn_80"
  )
  
  estimates <- vapply(
    fields,
    function(name) as.numeric(point_metrics[[name]]),
    numeric(1)
  )
  
  bounds <- vapply(
    seq_along(fields),
    function(i) {
      
      draws <- simulated_metrics[i, ]
      draws <- draws[is.finite(draws)]
      estimate <- estimates[i]
      
      if (!length(draws) || !is.finite(estimate)) {
        return(c(NA_real_, NA_real_))
      }
      
      if (fields[i] %in% date_fields) {
        
        offsets <- ((draws - estimate + 182.5) %% 365) - 182.5
        
        ci <- stats::quantile(
          offsets, c(0.025, 0.975), names = FALSE
        )
        
        ((estimate + ci - 1) %% 365) + 1
        
      } else {
        
        stats::quantile(
          draws, c(0.025, 0.975), names = FALSE
        )
        
      }
    },
    numeric(2)
  )
  # Collect metric estimates, 95% confidence intervals and simulation counts.
  intervals <- tibble::tibble(
    field = fields,
    estimate = estimates,
    lower_95 = bounds[1, ],
    upper_95 = bounds[2, ],
    n_valid = rowSums(is.finite(simulated_metrics)),
    n_draws = n_draws
  )
  
  # Flag metrics with too few valid simulations for a reliable interval.
  if (any(intervals$n_valid < 0.9 * n_draws)) {
    warning("More than 10% of simulations failed for some metrics.")
  }
  
  intervals
}
