# =============================================================================
# SEASONAL PREDICTIONS AND METRICS
# =============================================================================
# Predict annual trajectories for feeding regime and sex from one balanced grid.
# Give populations and the non-focal group equal weight, exclude individual
# random effects, and calculate contrasts and simulation-based uncertainty.
# Keep a support table to identify unobserved population/feeding/sex combinations.

# 1. Prepare the prediction grid and matrix ------------------------------------

prepare_seasonal_prediction_grid <- function(grid, dat) {
  required <- c(
    "ID", "population", "winter_feeding", "sex",
    "population_by", "feeding_by", "sex_by"
  )
  missing <- setdiff(required, names(dat))
  if (length(missing) > 0L) {
    stop("Missing seasonal prediction columns: ", paste(missing, collapse = ", "))
  }
  
  factor_columns <- setdiff(required, "ID")
  if (!all(vapply(dat[factor_columns], is.factor, logical(1)))) {
    stop("Population, feeding, sex and their by-variables must be factors.")
  }
  
  ID_levels <- levels(factor(dat$ID))
  if (length(ID_levels) == 0L) {
    stop("No valid ID factor levels for seasonal prediction.")
  }
  
  # Match the model factor levels; ID is only a placeholder.
  result <- grid |>
    dplyr::mutate(
      population = factor(population, levels = levels(dat$population)),
      winter_feeding = factor(winter_feeding, levels = levels(dat$winter_feeding)),
      sex = factor(sex, levels = levels(dat$sex)),
      population_by = ordered(
        as.character(population), levels = levels(dat$population_by)
      ),
      feeding_by = ordered(
        as.character(winter_feeding), levels = levels(dat$feeding_by)
      ),
      sex_by = ordered(as.character(sex), levels = levels(dat$sex_by)),
      ID = factor(ID_levels[1L], levels = ID_levels)
    )
  
  if (anyNA(result[required])) {
    stop("Prediction grid contains unknown or missing model factor levels.")
  }
  result
}

seasonal_prediction_matrix <- function(model, grid) {
  X <- stats::predict(
    model, newdata = as.data.frame(grid), type = "lpmatrix", discrete = FALSE
  )
  
  # Exclude ID random effects.
  X[, grepl("^s\\(ID\\)", colnames(X))] <- 0
  X
}

# 2. Standardised annual trajectories and contrasts ----------------------------

predict_seasonal_annual <- function(model, dat) {
  required <- c(
    "date", "doy", "ID", "population", "winter_feeding", "sex",
    "feeding_by", "sex_by", "population_by"
  )
  missing <- setdiff(required, names(dat))
  if (length(missing) > 0L || nrow(dat) == 0L) {
    stop("Missing seasonal prediction columns or empty data: ",
         paste(missing, collapse = ", "))
  }
  
  # Include all represented populations and both sexes and feeding regimes.
  populations <- levels(dat$population)
  populations <- populations[populations %in% as.character(dat$population)]
  sexes <- c("f", "m")
  feeding <- c("no", "yes")
  if (!length(populations) ||
      !all(sexes %in% as.character(dat$sex)) ||
      !all(feeding %in% as.character(dat$winter_feeding))) {
    stop("Standardised comparisons require both sexes and feeding regimes.")
  }
  
  # Record which combinations are observed and which are extrapolations.
  support <- dat |>
    dplyr::mutate(
      population = as.character(population),
      winter_feeding = as.character(winter_feeding),
      sex = as.character(sex)
    ) |>
    dplyr::group_by(population, winter_feeding, sex) |>
    dplyr::summarise(
      n_animals = dplyr::n_distinct(ID),
      n_animal_days = dplyr::n(),
      .groups = "drop"
    )
  
  support <- tidyr::expand_grid(
    population = populations, winter_feeding = feeding, sex = sexes
  ) |>
    dplyr::left_join(support, by = c("population", "winter_feeding", "sex")) |>
    dplyr::mutate(
      n_animals = tidyr::replace_na(n_animals, 0L),
      n_animal_days = tidyr::replace_na(n_animal_days, 0L)
    )
  
  # Predict every day for every population, sex and feeding combination.
  grid <- tidyr::expand_grid(
    winter_feeding = feeding,
    doy = 1:365,
    population = populations,
    sex = sexes
  ) |>
    prepare_seasonal_prediction_grid(dat)
  X <- seasonal_prediction_matrix(model, grid)
  
  # Average the prediction matrix for each group and day.
  # For feeding, average over populations and sexes. For sex, average over
  # populations and feeding regimes. 
  make_comparison <- function(focal, variable, groups, labels, contrast_id,
                              contrast_label, sex_label, feeding_label) {
    group_id <- (match(as.character(grid[[variable]]), groups) - 1L) *
      365L + grid$doy
    group_count <- tabulate(group_id, nbins = 730L)
    if (any(group_count != 2L * length(populations))) {
      stop("Unexpected cell counts in standardisation: ", focal)
    }
    X_average <- rowsum(X, group = group_id, reorder = TRUE)
    X_average <- sweep(X_average, 1L, group_count, "/")
    
    keys <- tidyr::expand_grid(series_id = groups, doy = 1:365)
    meta <- tibble::tibble(
      focal = focal,
      series_id = keys$series_id,
      group = labels[match(keys$series_id, groups)],
      doy = keys$doy,
      population = "All populations",
      sex = if (variable == "sex") keys$series_id else sex_label,
      winter_feeding = if (variable == "winter_feeding") {
        keys$series_id
      } else {
        feeding_label
      }
    )
    curves <- dplyr::bind_cols(meta, linear_estimates(X_average, model))
    
    # Subtract aligned prediction matrices for the group contrast.
    # This retains covariance between the two fitted curves.
    low <- which(keys$series_id == groups[1L])
    high <- which(keys$series_id == groups[2L])
    if (!identical(keys$doy[low], keys$doy[high])) {
      stop("Prediction days do not align: ", focal)
    }
    X_diff <- X_average[high, , drop = FALSE] -
      X_average[low, , drop = FALSE]
    contrasts <- dplyr::bind_cols(
      tibble::tibble(
        focal = focal, series_id = contrast_id, group = contrast_label,
        doy = keys$doy[high], population = "All populations",
        sex = sex_label, winter_feeding = feeding_label
      ),
      linear_estimates(X_diff, model)
    )
    
    list(
      profiles = dplyr::distinct(dplyr::select(meta, -doy)),
      curves = curves,
      contrasts = contrasts,
      X = X_average,
      X_contrasts = X_diff
    )
  }
  
  feeding_result <- make_comparison(
    focal = "feeding_all", variable = "winter_feeding",
    groups = feeding, labels = c("Unfed", "Fed"),
    contrast_id = "fed_minus_unfed", contrast_label = "Fed minus unfed",
    sex_label = "Female + male (equal weight)", feeding_label = NA_character_
  )
  sex_result <- make_comparison(
    focal = "sex_all", variable = "sex",
    groups = sexes, labels = c("Female", "Male"),
    contrast_id = "male_minus_female", contrast_label = "Male minus female",
    sex_label = NA_character_, feeding_label = "Fed and unfed (equal weight)"
  )
  
  # Keep the prediction tables and matrices in matching row order.
  annual <- list(
    profiles = dplyr::bind_rows(feeding_result$profiles, sex_result$profiles),
    curves = dplyr::bind_rows(feeding_result$curves, sex_result$curves),
    contrasts = dplyr::bind_rows(feeding_result$contrasts, sex_result$contrasts),
    X = rbind(feeding_result$X, sex_result$X),
    X_contrasts = rbind(feeding_result$X_contrasts, sex_result$X_contrasts),
    feeding_all_support = support,
    feeding_all_weights = list(
      populations = populations, sexes = sexes,
      rule = "Each population and each sex receive equal weight in both regimes"
    ),
    sex_all_weights = list(
      populations = populations, feeding = feeding,
      rule = "Each population and each feeding regime receive equal weight in both sexes"
    )
  )
  if (nrow(annual$curves) != nrow(annual$X) ||
      nrow(annual$contrasts) != nrow(annual$X_contrasts)) {
    stop("Annual prediction tables and model matrices are misaligned.")
  }
  annual
}

# 3. Seasonal summary metrics -------------------------------------------------
# Calendar seasons: winter = Dec-Feb; summer = Jun-Aug (365-day calendar).

seasonal_summary_vector <- function(
    fit, doy, kind = c("trajectory", "contrast")
) {
  kind <- match.arg(kind)
  
  if (length(fit) != 365L || !identical(as.integer(doy), 1:365) ||
      any(!is.finite(fit))) {
    stop("Expected 365 finite daily values ordered from DOY 1 to 365.")
  }
  
  # Define winter and summer on a 365-day calendar.
  dates <- as.Date("2001-01-01") + doy - 1L
  months <- as.integer(format(dates, "%m"))
  winter <- months %in% c(12L, 1L, 2L)
  summer <- months %in% c(6L, 7L, 8L)
  
  # Calculate annual and seasonal means.
  out <- c(
    annual_mean = mean(fit),
    winter_mean = mean(fit[winter]),
    summer_mean = mean(fit[summer])
  )
  
  # Extract extrema and amplitude for individual trajectories.
  if (kind == "trajectory") {
    out <- c(
      out,
      annual_minimum = min(fit),
      minimum_doy = doy[which.min(fit)],
      annual_maximum = max(fit),
      maximum_doy = doy[which.max(fit)],
      annual_amplitude = max(fit) - min(fit)
    )
  } else {
    abs_max <- max(abs(fit))
    
    # Identify the largest absolute difference between groups.
    out <- c(
      out,
      maximum_absolute_contrast = abs_max,
      max_contrast_doy = if (abs_max < 1e-10) {
        NA_real_
      } else {
        doy[which.max(abs(fit))]
      }
    )
  }
  out
}

# Calculate summary metrics for every trajectory and contrast.
seasonal_summary_rows <- function(annual) {
  parts <- list(trajectory = annual$curves, contrast = annual$contrasts)
  
  dplyr::bind_rows(lapply(names(parts), function(kind) {
    info <- parts[[kind]]
    groups <- info |>
      dplyr::distinct(focal, series_id, group, population, sex, winter_feeding)
    
    dplyr::bind_rows(lapply(seq_len(nrow(groups)), function(i) {
      g <- groups[i, ]
      idx <- which(info$focal == g$focal & info$series_id == g$series_id)
      idx <- idx[order(info$doy[idx])]
      values <- seasonal_summary_vector(info$fit[idx], info$doy[idx], kind)
      
      tibble::tibble(
        kind = kind,
        focal = g$focal,
        series_id = g$series_id,
        group = g$group,
        population = as.character(g$population),
        sex = as.character(g$sex),
        winter_feeding = as.character(g$winter_feeding),
        metric = names(values),
        estimate = as.numeric(values)
      )
    }))
  }))
}

# wrapper that combines three things into one object
extract_seasonal_metrics <- function(
    pred, response = c("HR", "TB", "activity")
) {
  response <- match.arg(response)
  list(response = response, summary = seasonal_summary_rows(pred), annual = pred)
}

# 4. Uncertainty in seasonal metrics -------------------------------------------
# Simulate coefficient sets and recalculate metrics.
# calculates the uncertainty around all 42 metrics
simulate_seasonal_metrics <- function(
    model, dat, point_metrics, response,
    n_draws = 2000L, seed = 12345L
) {
  # Keep dat in the function arguments for compatibility with the pipeline.
  if (!identical(response, point_metrics$response)) {
    stop("The response does not match the seasonal point-metric object.")
  }
  if (length(n_draws) != 1L || !is.numeric(n_draws) ||
      !is.finite(n_draws) || n_draws < 100L || n_draws != floor(n_draws)) {
    stop("n_draws must be an integer >= 100.")
  }
  n_draws <- as.integer(n_draws)
  
  annual <- point_metrics$annual
  parts <- list(
    trajectory = list(data = annual$curves, X = annual$X),
    contrast = list(data = annual$contrasts, X = annual$X_contrasts)
  )
  beta <- stats::coef(model)
  V <- model_covariance(model)
  
  # Use the same coefficient draws for all trajectories and contrasts.
  set.seed(seed)
  beta_draws <- MASS::mvrnorm(n = n_draws, mu = beta, Sigma = V)
  
  # Use circular intervals for dates and ordinary quantiles for other metrics.
  metric_interval <- function(draws, name, point) {
    draws <- draws[is.finite(draws)]
    n_valid <- length(draws)
    if (n_valid == 0L || (grepl("_doy$", name) && !is.finite(point))) {
      return(c(NA_real_, NA_real_, n_valid))
    }
    
    if (grepl("_doy$", name)) {
      offsets <- ((draws - point + 182.5) %% 365) - 182.5
      ci <- unname(stats::quantile(offsets, c(0.025, 0.975)))
      ci <- ((point + ci - 1) %% 365) + 1
    } else {
      ci <- unname(stats::quantile(draws, c(0.025, 0.975)))
    }
    c(ci, n_valid)
  }
  
  intervals <- dplyr::bind_rows(lapply(names(parts), function(kind) {
    info <- parts[[kind]]$data
    X <- parts[[kind]]$X
    if (nrow(X) != nrow(info) || ncol(X) != length(beta)) {
      stop("Seasonal prediction table and model matrix are misaligned: ", kind)
    }
    
    groups <- info |>
      dplyr::distinct(focal, series_id)
    
    dplyr::bind_rows(lapply(seq_len(nrow(groups)), function(i) {
      g <- groups[i, ]
      ix <- which(info$focal == g$focal & info$series_id == g$series_id)
      ix <- ix[order(info$doy[ix])]
      doy <- info$doy[ix]
      
      # Recalculate metrics for each simulated annual curve.
      simulated <- X[ix, , drop = FALSE] %*% t(beta_draws)
      metric_names <- names(seasonal_summary_vector(simulated[, 1L], doy, kind))
      metric_draws <- vapply(
        seq_len(n_draws),
        function(j) seasonal_summary_vector(simulated[, j], doy, kind),
        numeric(length(metric_names))
      )
      rownames(metric_draws) <- metric_names
      
      point <- point_metrics$summary |>
        dplyr::filter(
          .data$kind == .env$kind,
          .data$focal == g$focal,
          .data$series_id == g$series_id
        )
      
      dplyr::bind_rows(lapply(seq_along(metric_names), function(k) {
        name <- metric_names[k]
        estimate <- point$estimate[match(name, point$metric)]
        ci <- metric_interval(metric_draws[k, ], name, estimate)
        
        tibble::tibble(
          kind = kind, focal = g$focal, series_id = g$series_id,
          metric = name, lower_95 = ci[1L], upper_95 = ci[2L],
          n_valid = as.integer(ci[3L]), n_draws = n_draws
        )
      }))
    }))
  }))
  
  if (any(intervals$n_valid < 0.9 * n_draws)) {
    warning("More than 10% of simulations failed for some seasonal metrics.")
  }
  
  dplyr::left_join(
    point_metrics$summary, intervals,
    by = c("kind", "focal", "series_id", "metric")
  )
}
