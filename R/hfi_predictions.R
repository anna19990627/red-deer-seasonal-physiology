# =============================================================================
# HFI DIEL PREDICTIONS AND METRICS
# =============================================================================
# Input: fitted HFI GAMMs and the matching hourly HR, TB or activity records.
# Predict Low/High-HFI diel curves, calculate contrasts and biological metrics,
# and estimate uncertainty by simulating model coefficients.
# Predictions give equal weight to both sexes and all observed season days;
# population and individual random intercepts are excluded.

# 1. Standardised diel predictions and pointwise intervals ---------------------
# Retain the same prediction and contrast output structure used by HFI figures.

predict_hfi_diel <- function(model, dat) {

  # Read response/season settings saved with the final fitted model.

  settings <- attr(model, "hfi_settings")
  if (is.null(settings) ||
      !all(c("response", "season") %in% names(settings))) {
    stop("HFI model settings are missing or incomplete.")
  }

  dat <- prepare_hfi_model_data(
    dat, response = settings$response, season = settings$season
  )

  # Use 96 quarter-hour times, ending at 23:45. For a cyclic diel smooth,
  # 24:00 = 00:00 --> should not be counted a second time

  hours <- seq(0, 23.75, by = 0.25)
  season_days <- sort(unique(dat$season_day))
  HFI_levels <- c("Low HFI", "High HFI")
  sex_levels <- c("f", "m")

  # Predict both HFI classes for every observed season day and both sexes.

  grid <- tidyr::expand_grid(
    HFI_class = HFI_levels,
    Hour = hours,
    season_day = season_days,
    sex = sex_levels
  ) |>
    dplyr::mutate(
      HFI_class = factor(
        HFI_class, levels = levels(dat$HFI_class)
      ),
      HFI_by = ordered(
        as.character(HFI_class), levels = levels(dat$HFI_by)
      ),
      sex = factor(sex, levels = levels(dat$sex)),
      population = factor(
        levels(dat$population)[1L], levels = levels(dat$population)
      ),
      ID = factor(levels(dat$ID)[1L], levels = levels(dat$ID))
    )

  if (anyNA(grid[c("HFI_class", "HFI_by", "sex", "population", "ID")])) {
    stop("HFI prediction grid contains invalid factor levels.")
  }

  # The lpmatrix includes the ordered-factor HFI deviation from the new M2.
  # Zero the population and ID columns.

  X <- stats::predict(
    model,
    newdata = as.data.frame(grid),
    type = "lpmatrix",
    discrete = FALSE
  )

  if (ncol(X) != length(stats::coef(model)) ||
      any(!is.finite(X))) {
    stop("HFI prediction matrix is incompatible with the fitted model.")
  }

  random_cols <- grepl("^s\\((population|ID)\\)", colnames(X))
  X[, random_cols] <- 0

  # Average linear-predictor rows for each HFI class x clock time.
  # With the Gaussian identity link, this equals averaging predictions.
  # Equal cell counts ensure each sex and season day contributes equally.

  n_hours <- length(hours)
  group_id <- (
    match(as.character(grid$HFI_class), HFI_levels) - 1L
  ) * n_hours + match(grid$Hour, hours)

  group_count <- tabulate(group_id, nbins = 2L * n_hours)
  expected_count <- length(season_days) * length(sex_levels)

  if (any(group_count != expected_count)) {
    stop("Incomplete standardisation grid for the HFI diel predictions.")
  }

  X_average <- rowsum(X, group = group_id, reorder = TRUE)
  X_average <- sweep(X_average, 1L, group_count, "/")

  keys <- tidyr::expand_grid(
    HFI_class = HFI_levels,
    Hour = hours
  )

  predictions <- dplyr::bind_cols(
    keys,
    linear_estimates(X_average, model)
  ) |>
    dplyr::mutate(
      response = settings$response,
      season = settings$season,
      .before = 1
    )

  # The High-minus-Low contrast must use the difference between model matrices.

  low <- which(keys$HFI_class == "Low HFI")
  high <- which(keys$HFI_class == "High HFI")

  if (!identical(keys$Hour[low], keys$Hour[high])) {
    stop("Low- and High-HFI prediction times are not aligned.")
  }

  X_contrasts <- X_average[high, , drop = FALSE] -
    X_average[low, , drop = FALSE]

  contrasts <- dplyr::bind_cols(
    tibble::tibble(Hour = hours),
    linear_estimates(X_contrasts, model)
  ) |>
    dplyr::mutate(
      response = settings$response,
      season = settings$season,
      contrast = "High minus Low HFI",
      .before = 1
    )

  return(list(
    predictions = predictions,
    contrasts = contrasts,
    X = X_average,
    X_contrasts = X_contrasts,
    settings = settings,
    selected_model_id = attr(model, "selected_model_id"),
    standardisation = list(
      sexes = sex_levels,
      season_days = season_days,
      rule = paste(
        "Equal sexes and unique observed season days in both HFI classes;",
        "population/ID random intercepts excluded"
      )
    )
  ))
}

# 2. Helpers for diel metrics --------------------------------------------------
# Compute extrema on a 24-hour circle without counting midnight twice.

hfi_clock <- function(hour) {

  # Express decimal hours as HH:MM.

  minutes <- round((hour %% 24) * 60) %% 1440
  value <- sprintf(
    "%02d:%02d",
    as.integer(minutes %/% 60),
    as.integer(minutes %% 60)
  )
  value[!is.finite(hour)] <- NA_character_
  value
}

hfi_curve_summary <- function(values, hours) {

  # Columns are individual fitted/simulated curves; rows are clock times.
  # For every curve, choose the minimum and maximum anew.

  values <- as.matrix(values)

  if (nrow(values) != length(hours) ||
      nrow(values) < 2L ||
      any(!is.finite(values))) {
    stop("Expected a finite diel curve matrix aligned with the clock times.")
  }

  n_curves <- ncol(values)
  min_index <- max.col(-t(values), ties.method = "first")
  max_index <- max.col(t(values), ties.method = "first")

  minimum <- values[cbind(min_index, seq_len(n_curves))]
  maximum <- values[cbind(max_index, seq_len(n_curves))]
  amplitude <- maximum - minimum

  # Flat curves have no unique extrema times. 

  scale <- apply(abs(values), 2, max)
  flat <- amplitude <= 100 * .Machine$double.eps * pmax(1, scale)

  min_hour <- hours[min_index]
  max_hour <- hours[max_index]
  min_hour[flat] <- NA_real_
  max_hour[flat] <- NA_real_

  list(
    minimum = minimum,
    maximum = maximum,
    mean = colMeans(values),
    amplitude = amplitude,
    min_hour = min_hour,
    max_hour = max_hour,
    flat = flat
  )
}

# 3. Point estimates for HFI diel metrics -------------------------------------

extract_hfi_metrics <- function(model, prediction) {

  # Confirm that the summary and prediction matrices match the fitted model.

  required <- c("predictions", "contrasts", "X", "X_contrasts", "settings")
  if (!all(required %in% names(prediction))) {
    stop("Incomplete HFI prediction object.")
  }

  curves <- prediction$predictions
  contrast <- prediction$contrasts
  classes <- c("Low HFI", "High HFI")
  hours <- seq(0, 23.75, by = 0.25)

  expected_classes <- rep(classes, each = length(hours))
  expected_hours <- rep(hours, times = length(classes))

  if (nrow(curves) != 2L * length(hours) ||
      nrow(contrast) != length(hours) ||
      nrow(prediction$X) != nrow(curves) ||
      nrow(prediction$X_contrasts) != nrow(contrast) ||
      ncol(prediction$X) != length(stats::coef(model)) ||
      ncol(prediction$X_contrasts) != length(stats::coef(model)) ||
      !identical(as.character(curves$HFI_class), expected_classes) ||
      !isTRUE(all.equal(curves$Hour, expected_hours)) ||
      !isTRUE(all.equal(contrast$Hour, hours)) ||
      any(!is.finite(curves$fit)) ||
      any(!is.finite(contrast$fit))) {
    stop("HFI predictions and matrices must contain aligned 15-minute curves.")
  }

  # Verify that the supplied fitted model generated these predictions.
  # This prevents accidentally pairing an annual curve with another GAMM.

  beta <- stats::coef(model)
  if (!isTRUE(all.equal(
    as.numeric(prediction$X %*% beta),
    as.numeric(curves$fit),
    tolerance = 1e-7
  )) || !isTRUE(all.equal(
    as.numeric(prediction$X_contrasts %*% beta),
    as.numeric(contrast$fit),
    tolerance = 1e-7
  ))) {
    stop("HFI curves are inconsistent with the supplied fitted model.")
  }

  # The maximum High-minus-Low contrast is the maximum *hourwise difference*

  low_rows <- which(as.character(curves$HFI_class) == "Low HFI")
  high_rows <- which(as.character(curves$HFI_class) == "High HFI")

  low <- hfi_curve_summary(
    matrix(curves$fit[low_rows], ncol = 1L), hours
  )
  high <- hfi_curve_summary(
    matrix(curves$fit[high_rows], ncol = 1L), hours
  )
  diff <- hfi_curve_summary(
    matrix(contrast$fit, ncol = 1L), hours
  )

  response <- prediction$settings$response
  season <- prediction$settings$season
  units <- c(HR = "bpm", TB = "degrees C", activity = "%")

  if (length(response) != 1L || !response %in% names(units)) {
    stop("Unknown HFI response in the prediction settings.")
  }

  one_metric <- function(metric, estimate, hour = NA_real_,
                         HFI_class = NA_character_, contrast_metric = FALSE) {

    unit <- if (response == "activity" &&
                (contrast_metric || metric == "Diel amplitude")) {
      "percentage points"
    } else {
      unname(units[[response]])
    }

    tibble::tibble(
      response = response,
      season = season,
      HFI_class = HFI_class,
      metric = metric,
      hour = as.numeric(hour),
      time = hfi_clock(hour),
      estimate = as.numeric(estimate),
      standard_error = NA_real_,
      lower = NA_real_,
      upper = NA_real_,
      unit = unit,
      uncertainty = "Point estimate; interval calculated separately",
      hour_lower_95 = NA_real_,
      hour_upper_95 = NA_real_,
      time_lower_95 = NA_character_,
      time_upper_95 = NA_character_,
      n_draws = NA_integer_
    )
  }

  class_metrics <- dplyr::bind_rows(lapply(classes, function(class) {
    s <- if (class == "Low HFI") low else high

    dplyr::bind_rows(
      one_metric("Daily minimum", s$minimum, s$min_hour, class),
      one_metric("Daily maximum", s$maximum, s$max_hour, class),
      one_metric("24-h mean", s$mean, HFI_class = class),
      one_metric("Diel amplitude", s$amplitude, HFI_class = class)
    )
  }))

  contrasts <- dplyr::bind_rows(
    one_metric("24-h mean difference", diff$mean, contrast_metric = TRUE),
    one_metric("Maximum hourly difference", diff$maximum,
               diff$max_hour, contrast_metric = TRUE),
    one_metric("Minimum hourly difference", diff$minimum,
               diff$min_hour, contrast_metric = TRUE),
    one_metric("Difference in diel amplitude",
               high$amplitude - low$amplitude, contrast_metric = TRUE)
  )

  return(list(
    class_metrics = class_metrics,
    contrasts = contrasts,
    selected_model_id = prediction$selected_model_id,
    uncertainty = "Point estimates only; run simulate_hfi_metrics() for 95% intervals"
  ))
}

# 4. Uncertainty in HFI metrics ------------------------------------------------
# Simulate coefficients once and retain their covariance across HFI classes.
# Each draw gets new extrema.

hfi_clock_interval <- function(draw_hours, reference_hour) {

  if (!is.finite(reference_hour)) {
    return(c(NA_real_, NA_real_))
  }

  draw_hours <- draw_hours[is.finite(draw_hours)]
  if (length(draw_hours) == 0L) {
    return(c(NA_real_, NA_real_))
  }

  # Circular offsets prevent, for example, 23:45 and 00:15 from being
  # mistaken for observations almost 24 hours apart.

  offsets <- ((draw_hours - reference_hour + 12) %% 24) - 12
  ci <- unname(stats::quantile(offsets, c(0.025, 0.975)))
  (reference_hour + ci) %% 24
}

simulate_hfi_metrics <- function(
    model, prediction,
    point_metrics = extract_hfi_metrics(model, prediction),
    n_draws = 2000L, seed = 12345L
) {

  # Require one complete fitted curve per HFI class and a valid draw count.

  if (length(n_draws) != 1L || !is.finite(n_draws) ||
      n_draws < 100L || n_draws > .Machine$integer.max ||
      n_draws != floor(n_draws) ||
      length(seed) != 1L || !is.finite(seed) ||
      seed < 0 || seed > .Machine$integer.max || seed != floor(seed)) {
    stop("Expected n_draws >= 100 and a nonnegative integer seed.")
  }

  n_draws <- as.integer(n_draws)
  hours <- seq(0, 23.75, by = 0.25)
  n_hours <- length(hours)

  if (nrow(prediction$X) != 2L * n_hours ||
      nrow(prediction$X_contrasts) != n_hours ||
      ncol(prediction$X) != length(stats::coef(model)) ||
      ncol(prediction$X_contrasts) != length(stats::coef(model)) ||
      nrow(point_metrics$class_metrics) != 8L ||
      nrow(point_metrics$contrasts) != 4L) {
    stop("HFI metric simulation requires aligned curves and point estimates.")
  }

  # Include smoothing-parameter uncertainty when the fitted model supports it.
  # Use the same coefficient draw for Low and High HFI.

  beta <- stats::coef(model)
  V <- tryCatch(
    stats::vcov(model, unconditional = TRUE),
    error = function(e) stats::vcov(model)
  )

  if (!identical(dim(V), c(length(beta), length(beta))) ||
      any(!is.finite(V))) {
    stop("Invalid HFI coefficient covariance matrix.")
  }

  set.seed(seed)
  beta_draws <- MASS::mvrnorm(
    n = n_draws,
    mu = beta,
    Sigma = V
  )

  # Evaluate all simulated diel curves at the same quarter-hour times.

  X_low <- prediction$X[seq_len(n_hours), , drop = FALSE]
  X_high <- prediction$X[n_hours + seq_len(n_hours), , drop = FALSE]

  low <- hfi_curve_summary(
    X_low %*% t(beta_draws), hours
  )
  high <- hfi_curve_summary(
    X_high %*% t(beta_draws), hours
  )
  diff <- hfi_curve_summary(
    prediction$X_contrasts %*% t(beta_draws), hours
  )

  # Each metric distribution is calculated from the reselected simulated extrema.

  class_draws <- list(
    "Low HFI" = list(
      "Daily minimum" = low$minimum,
      "Daily maximum" = low$maximum,
      "24-h mean" = low$mean,
      "Diel amplitude" = low$amplitude
    ),
    "High HFI" = list(
      "Daily minimum" = high$minimum,
      "Daily maximum" = high$maximum,
      "24-h mean" = high$mean,
      "Diel amplitude" = high$amplitude
    )
  )

  class_hours <- list(
    "Low HFI" = list(
      "Daily minimum" = low$min_hour,
      "Daily maximum" = low$max_hour
    ),
    "High HFI" = list(
      "Daily minimum" = high$min_hour,
      "Daily maximum" = high$max_hour
    )
  )

  contrast_draws <- list(
    "24-h mean difference" = diff$mean,
    "Maximum hourly difference" = diff$maximum,
    "Minimum hourly difference" = diff$minimum,
    "Difference in diel amplitude" = high$amplitude - low$amplitude
  )

  contrast_hours <- list(
    "Maximum hourly difference" = diff$max_hour,
    "Minimum hourly difference" = diff$min_hour
  )

  # Add simulation SD and percentile intervals, estimate column or 
  # class_metrics/contrasts return structure.

  add_intervals <- function(rows, value_draws, clock_draws = list(),
                            by_class = FALSE) {

    for (i in seq_len(nrow(rows))) {
      class <- as.character(rows$HFI_class[i])
      metric <- rows$metric[i]

      draws <- if (by_class) value_draws[[class]][[metric]]
               else value_draws[[metric]]
      hours_drawn <- if (by_class) clock_draws[[class]][[metric]]
                     else clock_draws[[metric]]

      if (length(draws) != n_draws || any(!is.finite(draws))) {
        stop("Non-finite or missing simulated HFI metric: ", metric)
      }

      ci <- unname(stats::quantile(draws, c(0.025, 0.975)))

      rows$standard_error[i] <- stats::sd(draws)
      rows$lower[i] <- ci[1L]
      rows$upper[i] <- ci[2L]
      rows$n_draws[i] <- n_draws
      rows$uncertainty[i] <- "Coefficient simulation; extrema reselected per draw"

      if (is.finite(rows$hour[i])) {
        
        if (length(hours_drawn) != n_draws ||
            any(!is.finite(hours_drawn))) {
          stop("Missing or invalid simulated clock times: ", metric)
        }
        clock_ci <- hfi_clock_interval(hours_drawn, rows$hour[i])
        rows$hour_lower_95[i] <- clock_ci[1L]
        rows$hour_upper_95[i] <- clock_ci[2L]
        rows$time_lower_95[i] <- hfi_clock(clock_ci[1L])
        rows$time_upper_95[i] <- hfi_clock(clock_ci[2L])
      }
    }

    rows
  }

  class_metrics <- add_intervals(
    point_metrics$class_metrics, class_draws, class_hours, by_class = TRUE
  )

  contrasts <- add_intervals(
    point_metrics$contrasts, contrast_draws, contrast_hours
  )

  return(list(
    class_metrics = class_metrics,
    contrasts = contrasts,
    selected_model_id = prediction$selected_model_id,
    uncertainty = paste(
      "95% simulation intervals from model coefficient covariance;",
      "extrema reselected in each draw; circular clock-time intervals"
    ),
    n_draws = n_draws,
    seed = seed
  ))
}
