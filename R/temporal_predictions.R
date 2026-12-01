# =============================================================================
# ANNUAL PREDICTIONS AND TEMPORAL METRICS
# =============================================================================
# Input: fitted temporal GAMMs and their corresponding HR/TB datasets.
# Predict annual curves, extract extrema and transitions, and estimate uncertainty.
# Model predictions average 24 hours equally and exclude random intercepts.

# 1. Annual predictions and pointwise intervals --------------------------------
# Return the daily prediction matrix as well when return_X = TRUE.

predict_temporal_annual <- function(model, dat, return_X = FALSE) {
  
  # Predict every clock hour on all 365 days. Factor levels are placeholders;
  # their population and animal effects will be excluded below.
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
  
  # The linear predictor matrix X links each prediction to model coefficients.
  X <- predict(
    model,
    newdata = grid,
    type = "lpmatrix"
  )
  
  # Remove population and individual random-intercept contributions.
  re_cols <- grepl(
    "^s\\((population|ID)\\)",
    colnames(X)
  )
  X[, re_cols] <- 0
  
  # Average the 24 hours equally for each day. With the identity link,
  # averaging X gives the same result as averaging the hourly predictions.
  X_daily <- rowsum(
    X,
    group = grid$doy,
    reorder = TRUE
  ) / 24
  
  # Calculate fitted values and their pointwise standard errors,
  # including smoothing-parameter uncertainty where available.
  beta <- coef(model)
  Vb <- model_covariance(model, unconditional = TRUE)
  
  fit <- as.numeric(X_daily %*% beta)
  
  se <- sqrt(pmax(
    0,
    rowSums((X_daily %*% Vb) * X_daily)
  ))
  
  predictions <- tibble::tibble(
    doy = 1:365,
    fit = fit,
    se = se,
    lower = fit - 1.96 * se,
    upper = fit + 1.96 * se
  )
  
  # Simulations need X_daily; plotting usually needs only the summary table.
  if (return_X) {
    return(list(predictions = predictions, X = X_daily))
  }
  
  predictions
}

# 2. Helpers for annual metrics ------------------------------------------------
# Find threshold crossings between days and approximate daily slopes.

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
  
  # Expect one valid fitted value for each day in the common 365-day year.
  pred <- pred[order(pred$doy), ]
  doy <- pred$doy
  fit <- pred$fit
  n <- length(fit)
  
  if (n != 365 || !identical(as.integer(doy), 1:365) ||
      any(!is.finite(fit))) {
    stop("Expected 365 valid annual predictions.")
  }
  
  # A flat annual curve has no meaningful extrema dates or transition periods.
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
  
  
  # Start at the annual minimum and follow one complete annual cycle.
  # Day numbers can exceed 365 to preserve chronological order.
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
    
    # Retain the original autumn shoulder definition:
    # the flattest day between 1 September and 20 October.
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
# Simulate model coefficients and recalculate each metric; no model refitting.

simulate_temporal_metrics <- function(
    model, dat, point_metrics, response,
    n_draws = 2000L, seed = 12345L
) {
  
  # Get the same averaged model matrix used for the reported annual curve.
  pred <- predict_temporal_annual(
    model, dat, return_X = TRUE
  )
  X <- pred$X
  
  # Include smoothing-parameter uncertainty when the model supports it.
  beta <- coef(model)
  V <- tryCatch(
    vcov(model, unconditional = TRUE),
    error = function(e) vcov(model)
  )
  
  # Draw plausible coefficient sets from their estimated covariance.
  set.seed(seed)
  beta_draws <- MASS::mvrnorm(
    n = n_draws,
    mu = beta,
    Sigma = V
  )
  
  # Predict all 365 days for every simulated coefficient set.
  simulated_curves <- X %*% t(beta_draws)
  
  # Keep scalar metrics; the full curve itself is not a table column.
  fields <- names(point_metrics)[
    vapply(
      point_metrics,
      function(x) is.numeric(x) && length(x) == 1L,
      logical(1)
    )
  ]
  
  # Recalculate every metric for each simulated curve.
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
  
  
  # Calendar dates require circular intervals.
  # Values, amplitudes and durations use ordinary quantiles.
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

# 5. Annual-average diel predictions --------------------------------

predict_temporal_mean_diel <- function(model, dat) {
  
  hours <- seq(0, 24, by = 0.25)
  
  # Predict each clock time across all 365 days.
  grid <- tidyr::expand_grid(
    Hour = hours,
    doy = 1:365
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
  
  X <- stats::predict(
    model,
    newdata = grid,
    type = "lpmatrix",
    discrete = FALSE
  )
  
  # Exclude population and individual random intercepts.
  re_cols <- grepl(
    "^s\\((population|ID)\\)",
    colnames(X)
  )
  
  X[, re_cols] <- 0
  
  # Average predictions equally across the annual cycle.
  X_hourly <- rowsum(
    X,
    group = match(grid$Hour, hours),
    reorder = TRUE
  ) / 365
  
  dplyr::bind_cols(
    tibble::tibble(Hour = hours),
    linear_estimates(X_hourly, model)
  )
}