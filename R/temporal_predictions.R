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
  
  # Calculate fitted values and their pointwise standard errors.
  beta <- coef(model)
  Vb <- vcov(model)
  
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
  
  # Use the minimum followed by the next maximum in calendar order.
  min_i <- which.min(fit)
  max_i <- min_i - 1 + which.max(fit[min_i:n])
  
  if (max_i <= min_i) {
    return(unavailable("Chronological maximum after minimum unavailable; private review required"))
  }
  
  minimum <- fit[min_i]
  maximum <- fit[max_i]
  amplitude <- maximum - minimum
  
  # Spring transition: the period over which 20–80% of the rise occurs.
  spring <- min_i:max_i
  
  spring_20 <- temporal_crossing(
    doy[spring], fit[spring],
    minimum + 0.20 * amplitude, "up"
  )
  
  spring_80 <- temporal_crossing(
    doy[spring], fit[spring],
    minimum + 0.80 * amplitude, "up"
  )
  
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
  
  # Heart rate: separate post-peak decline and winter downregulation.
  if (response == "HR") {
    
    # Define the autumn shoulder as the flattest day from 1 Sep to 20 Oct.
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
    
    # Measure the decline between the spring peak and autumn shoulder.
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
    
    # Continue the winter decline across 31 December into the next year.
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
  
  # Rumen temperature: define the autumn decline and warm/cool phases.
  if (response == "TB") {
    
    # Extend the calendar to allow an autumn-to-winter transition.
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
  
  # Use the 2.5th and 97.5th percentiles of valid draws as intervals.
  get_quantile <- function(x, probability) {
    x <- x[is.finite(x)]
    if (length(x) == 0) return(NA_real_)
    unname(quantile(x, probability))
  }
  
  intervals <- tibble::tibble(
    field = fields,
    estimate = vapply(
      fields,
      function(name) as.numeric(point_metrics[[name]]),
      numeric(1)
    ),
    lower_95 = apply(
      simulated_metrics, 1, get_quantile,
      probability = 0.025
    ),
    upper_95 = apply(
      simulated_metrics, 1, get_quantile,
      probability = 0.975
    ),
    n_valid = rowSums(is.finite(simulated_metrics)),
    n_draws = n_draws
  )
  
  # Flag metrics with too few valid simulations for a reliable interval.
  if (any(intervals$n_valid < 0.9 * n_draws)) {
    warning("More than 10% of simulations failed for some metrics.")
  }
  
  intervals
}
