# =============================================================================
# SEASONAL PREDICTIONS AND METRICS
# =============================================================================
# Predict annual trajectories for sex, feeding regime and population.
# Calculate standardised predictions, group contrasts and seasonal metrics
# for physiology and activity, including model-based uncertainty.
# Individual random effects are excluded from all predictions.

# 1. Supported reference and population profiles ------------------------------
# Conditional comparisons use observed combinations in a reference population.

make_seasonal_profiles <- function(
    dat,
    reference_population = "raetikon",
    reference_feeding = "no",
    reference_sex = "f"
) {
  
  # Check the variables required to define prediction profiles.
  required <- c("population", "winter_feeding", "sex")
  missing <- setdiff(required, names(dat))
  
  if (length(missing) > 0L || nrow(dat) == 0L) {
    stop("Missing seasonal profile columns or empty data: ",
         paste(missing, collapse = ", "))
  }
  
  # Identify observed combinations of population, feeding regime and sex.
  keys <- dat |>
    dplyr::transmute(
      population = as.character(population),
      winter_feeding = as.character(winter_feeding),
      sex = as.character(sex)
    ) |>
    dplyr::distinct()
  
  # Check whether a particular combination is represented in the data.
  exists <- function(pop, feeding, sex_value) {
    any(
      keys$population == pop &
        keys$winter_feeding == feeding &
        keys$sex == sex_value,
      na.rm = TRUE
    )
  }
  
  # Ensure that feeding and sex comparisons are supported
  # within the reference population
  if (!exists(reference_population, "no", reference_sex) ||
      !exists(reference_population, "yes", reference_sex)) {
    stop(
      "Feeding contrast unsupported for ", reference_population,
      " with sex = '", reference_sex, "'. Choose a supported reference."
    )
  }
  
  if (!exists(reference_population, reference_feeding, "f") ||
      !exists(reference_population, reference_feeding, "m")) {
    stop(
      "Sex contrast unsupported for ", reference_population,
      " with winter_feeding = '", reference_feeding, "'."
    )
  }
  
  # Compare fed and unfed animals while holding population and sex constant
  feeding_profiles <- tibble::tibble(
    focal = "feeding",
    series_id = c("no", "yes"),
    group = c("Unfed", "Fed"),
    population = reference_population,
    winter_feeding = c("no", "yes"),
    sex = reference_sex
  )
  
  # Compare females and males while holding population and feeding constant
  sex_profiles <- tibble::tibble(
    focal = "sex",
    series_id = c("f", "m"),
    group = c("Female", "Male"),
    population = reference_population,
    winter_feeding = reference_feeding,
    sex = c("f", "m")
  )
  
  # Define population-specific profiles using observed feeding regimes only.
  population_profiles <- keys |>
    dplyr::filter(sex == reference_sex) |>
    dplyr::distinct(population, winter_feeding, sex) |>
    dplyr::arrange(population, winter_feeding) |>
    dplyr::mutate(
      focal = "population",
      series_id = paste(population, winter_feeding, sep = "__"),
      group = ifelse(winter_feeding == "yes", "Fed", "Unfed")
    ) |>
    dplyr::select(
      focal, series_id, group, population, winter_feeding, sex
    )
  
  dplyr::bind_rows(feeding_profiles, sex_profiles, population_profiles)
}

# 2. Model-compatible prediction grids ----------------------------------------
# Ensures that the prediction dataset uses the same categorical variable types 
# and factor levels as the model-fitting dataset

prepare_seasonal_prediction_grid <- function(grid, dat) {
  
  required <- c(
    "ID", "population", "winter_feeding", "sex",
    "population_by", "feeding_by", "sex_by"
  )
  missing <- setdiff(required, names(dat))
  
  # Check the factor variables required for prediction.
  if (length(missing) > 0L) {
    stop("Missing seasonal prediction columns: ", paste(missing, collapse = ", "))
  }
  
  # Match the factor levels and ordered factors to the model data.
  factor_columns <- setdiff(required, "ID")
  if (!all(vapply(dat[factor_columns], is.factor, logical(1)))) {
    stop("Population, feeding, sex and their by-variables must be factors.")
  }
  
  # Use a placeholder ID because individual random effects are excluded.
  ID_levels <- levels(factor(dat$ID))
  if (length(ID_levels) == 0L) {
    stop("No valid ID factor levels for seasonal prediction.")
  }
  
  result <- grid |>
    dplyr::mutate(
      population = factor(
        population, levels = levels(dat$population)
      ),
      winter_feeding = factor(
        winter_feeding, levels = levels(dat$winter_feeding)
      ),
      sex = factor(sex, levels = levels(dat$sex)),
      population_by = ordered(
        as.character(population), levels = levels(dat$population_by)
      ),
      feeding_by = ordered(
        as.character(winter_feeding), levels = levels(dat$feeding_by)
      ),
      sex_by = ordered(
        as.character(sex), levels = levels(dat$sex_by)
      ),
      ID = factor(ID_levels[1L], levels = ID_levels)
    )
  
  # Check that all prediction groups have valid factor levels.
  if (anyNA(result[required])) {
    stop("Prediction grid contains unknown or missing model factor levels.")
  }
  
  result
}

# Create the prediction matrix and exclude individual random effects.
seasonal_prediction_matrix <- function(model, grid) {
  
  # The lpmatrix preserves covariances among all fitted effects and smooths.
  X <- stats::predict(
    model,
    newdata = as.data.frame(grid),
    type = "lpmatrix",
    discrete = FALSE
  )
  
  # Population effects remain in the prediction; only individual RE is removed.
  X[, grepl("^s\\(ID\\)", colnames(X))] <- 0
  X
}

# 3. Conditional annual curves and contrasts ----------------------------------
# Reference-population comparisons and observed population-level profiles.

predict_seasonal_annual <- function(
    model, dat,
    reference_population = "raetikon",
    reference_feeding = "no",
    reference_sex = "f"
) {
  
  required <- c(
    "doy", "ID", "population", "winter_feeding", "sex",
    "feeding_by", "sex_by", "population_by"
  )
  missing <- setdiff(required, names(dat))
  
  if (length(missing) > 0L || nrow(dat) == 0L) {
    stop("Missing seasonal prediction columns or empty data: ",
         paste(missing, collapse = ", "))
  }
  
  # Reference profiles are checked against observed population/feeding/sex cells.
  profiles <- make_seasonal_profiles(
    dat, reference_population, reference_feeding, reference_sex
  )
  
  grid <- tidyr::crossing(profiles, doy = 1:365) |>
    prepare_seasonal_prediction_grid(dat)
  
  X <- seasonal_prediction_matrix(model, grid)
  curves <- dplyr::bind_cols(grid, linear_estimates(X, model))
  
  # Contrasts must use X_high - X_low, not differences of independent CIs.
  make_contrast <- function(focal, high, low, id, label) {
    
    i_high <- which(grid$focal == focal & grid$series_id == high)
    i_low <- which(grid$focal == focal & grid$series_id == low)
    
    if (length(i_high) != 365L || length(i_low) != 365L ||
        !identical(grid$doy[i_high], grid$doy[i_low])) {
      stop("Could not align prediction profiles for ", id)
    }
    
    X_diff <- X[i_high, , drop = FALSE] - X[i_low, , drop = FALSE]
    
    # Construct metadata before calling tibble() to avoid name masking.
    contrast_sex <- if (focal == "feeding") reference_sex else NA_character_
    contrast_feeding <- if (focal == "sex") reference_feeding else NA_character_
    
    meta <- tibble::tibble(
      focal = focal,
      series_id = id,
      group = label,
      doy = grid$doy[i_high],
      population = reference_population,
      sex = contrast_sex,
      winter_feeding = contrast_feeding
    )
    
    list(
      grid = dplyr::bind_cols(meta, linear_estimates(X_diff, model)),
      X = X_diff
    )
  }
  
  c_feeding <- make_contrast(
    "feeding", "yes", "no", "fed_minus_unfed", "Fed minus unfed"
  )
  c_sex <- make_contrast(
    "sex", "m", "f", "male_minus_female", "Male minus female"
  )
  
  # Keep each matrix in exactly the same row order as its prediction table.
  annual <- list(
    profiles = profiles,
    curves = curves,
    contrasts = dplyr::bind_rows(c_feeding$grid, c_sex$grid),
    X = X,
    X_contrasts = rbind(c_feeding$X, c_sex$X),
    reference = list(
      population = reference_population,
      feeding = reference_feeding,
      sex = reference_sex
    )
  )
  
  # Rätikon: compare feeding regimes averaged equally over the two sexes.
  annual <- append_all_population_feeding(
    model, dat, annual,
    population_subset = reference_population,
    focal = "feeding_raetikon",
    population_label = reference_population
  )
  
  # All populations: compare feeding regimes with equal population/sex weights.
  annual <- append_all_population_feeding(model, dat, annual)
  
  # All populations: compare sexes, averaged equally over feeding regimes.
  annual <- append_all_population_sex(model, annual)
  
  # Guard against silent mismatch when profiles are appended or reordered.
  if (nrow(annual$curves) != nrow(annual$X) ||
      nrow(annual$contrasts) != nrow(annual$X_contrasts)) {
    stop("Annual prediction tables and model matrices are misaligned.")
  }
  
  annual
}

# 4. Sex-balanced feeding predictions -----------------------------------------
# Both regimes are projected into all included population x sex cells.
# Absent population x feeding cells are EXTRAPOLATIONS, not observations.

append_all_population_feeding <- function(
    model, dat, annual,
    population_subset = NULL,
    focal = "feeding_all",
    population_label = "All populations"
) {
  
  populations <- levels(dat$population)
  populations <- populations[populations %in% as.character(dat$population)]
  
  if (!is.null(population_subset)) {
    populations <- intersect(populations, population_subset)
  }
  
  sexes <- levels(dat$sex)
  sexes <- sexes[sexes %in% as.character(dat$sex)]
  
  if (length(populations) == 0L || length(sexes) == 0L) {
    stop("No observed populations or sexes for standardised feeding predictions.")
  }
  
  # Retain the support table so extrapolated population/feeding/sex cells can
  # be identified when interpreting the all-population comparison.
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
    population = populations,
    winter_feeding = c("no", "yes"),
    sex = sexes
  ) |>
    dplyr::left_join(
      support,
      by = c("population", "winter_feeding", "sex")
    ) |>
    dplyr::mutate(
      n_animals = tidyr::replace_na(n_animals, 0L),
      n_animal_days = tidyr::replace_na(n_animal_days, 0L)
    )
  
  if (!is.null(population_subset) && any(support$n_animal_days == 0L)) {
    warning(
      "Some feeding-by-sex cells have no observed animal-days for ",
      population_label, ". Their predictions are extrapolations."
    )
  }
  
  # For each feeding regime and day, predict every population x sex cell.
  # Each represented population and sex receives the SAME weight.
  grid <- tidyr::expand_grid(
    winter_feeding = c("no", "yes"),
    doy = 1:365,
    population = populations,
    sex = sexes
  ) |>
    prepare_seasonal_prediction_grid(dat)
  
  X_full <- seasonal_prediction_matrix(model, grid)
  
  # Group order: DOY 1:365 unfed, then DOY 1:365 fed.
  group_id <- (
    match(as.character(grid$winter_feeding), c("no", "yes")) - 1L
  ) * 365L + grid$doy
  
  group_count <- tabulate(group_id, nbins = 730L)
  if (any(group_count != length(populations) * length(sexes))) {
    stop("Unexpected cell counts in all-population standardisation.")
  }
  
  X_average <- rowsum(X_full, group = group_id, reorder = TRUE)
  X_average <- sweep(X_average, 1L, group_count, "/")
  
  if (!identical(colnames(annual$X), colnames(X_average))) {
    stop("Prediction matrices have different coefficient columns.")
  }
  
  keys <- tidyr::expand_grid(
    winter_feeding = c("no", "yes"),
    doy = 1:365
  )
  
  all_curves <- dplyr::bind_cols(
    tibble::tibble(
      focal = focal,
      series_id = keys$winter_feeding,
      group = ifelse(keys$winter_feeding == "yes", "Fed", "Unfed"),
      doy = keys$doy,
      population = population_label,
      sex = "Female + male (equal weight)",
      winter_feeding = keys$winter_feeding
    ),
    linear_estimates(X_average, model)
  )
  
  i_no <- which(keys$winter_feeding == "no")
  i_yes <- which(keys$winter_feeding == "yes")
  
  if (!identical(keys$doy[i_no], keys$doy[i_yes])) {
    stop("Fed and unfed prediction days do not align.")
  }
  
  X_diff <- X_average[i_yes, , drop = FALSE] -
    X_average[i_no, , drop = FALSE]
  
  all_contrast <- dplyr::bind_cols(
    tibble::tibble(
      focal = focal,
      series_id = "fed_minus_unfed",
      group = "Fed minus unfed",
      doy = keys$doy[i_yes],
      population = population_label,
      sex = "Female + male (equal weight)",
      winter_feeding = NA_character_
    ),
    linear_estimates(X_diff, model)
  )
  
  all_profiles <- tibble::tibble(
    focal = focal,
    series_id = c("no", "yes"),
    group = c("Unfed", "Fed"),
    population = population_label,
    winter_feeding = c("no", "yes"),
    sex = "Female + male (equal weight)"
  )
  
  # The appended rows and coefficient matrices MUST remain aligned.
  annual$profiles <- dplyr::bind_rows(annual$profiles, all_profiles)
  annual$curves <- dplyr::bind_rows(annual$curves, all_curves)
  annual$X <- rbind(annual$X, X_average)
  annual$contrasts <- dplyr::bind_rows(annual$contrasts, all_contrast)
  annual$X_contrasts <- rbind(annual$X_contrasts, X_diff)
  
  annual[[paste0(focal, "_support")]] <- support
  annual[[paste0(focal, "_weights")]] <- list(
    populations = populations,
    sexes = sexes,
    rule = "Each population and each sex receive equal weight in both regimes"
  )
  
  annual
}

# 5. Population- and feeding-standardised sex predictions ---------------------
# The seasonal model contains additive sex effects (no sex x feeding or
# sex x population interactions). Use this to recover the marginal sex curves.

append_all_population_sex <- function(model, annual) {
  
  # Locate the already-standardised feeding curves and conditional sex contrast.
  index_curve <- function(info, focal_value, series_value) {
    i <- which(info$focal == focal_value & info$series_id == series_value)
    i[order(info$doy[i])]
  }
  
  i_unfed <- index_curve(annual$curves, "feeding_all", "no")
  i_fed <- index_curve(annual$curves, "feeding_all", "yes")
  i_diff <- index_curve(annual$contrasts, "sex", "male_minus_female")
  
  if (any(lengths(list(i_unfed, i_fed, i_diff)) != 365L) ||
      !identical(annual$curves$doy[i_unfed], 1:365) ||
      !identical(annual$curves$doy[i_fed], 1:365) ||
      !identical(annual$contrasts$doy[i_diff], 1:365)) {
    stop("Could not align sex and feeding prediction matrices.")
  }
  
  # Midpoint between sexes, averaged equally over feeding regimes and pops.
  X_mid <- (
    annual$X[i_unfed, , drop = FALSE] +
      annual$X[i_fed, , drop = FALSE]
  ) / 2
  
  # The male-minus-female contrast is invariant to feeding and population
  # under the additive seasonal formulas in seasonal_model.R (M0-M7).
  X_diff <- annual$X_contrasts[i_diff, , drop = FALSE]
  
  X_female <- X_mid - X_diff / 2
  X_male <- X_mid + X_diff / 2
  X_curves <- rbind(X_female, X_male)
  
  keys <- tidyr::expand_grid(series_id = c("f", "m"), doy = 1:365)
  
  sex_curves <- dplyr::bind_cols(
    tibble::tibble(
      focal = "sex_all",
      series_id = keys$series_id,
      group = ifelse(keys$series_id == "f", "Female", "Male"),
      doy = keys$doy,
      population = "All populations",
      sex = keys$series_id,
      winter_feeding = "Fed and unfed (equal weight)"
    ),
    linear_estimates(X_curves, model)
  )
  
  sex_contrast <- dplyr::bind_cols(
    tibble::tibble(
      focal = "sex_all",
      series_id = "male_minus_female",
      group = "Male minus female",
      doy = 1:365,
      population = "All populations",
      sex = NA_character_,
      winter_feeding = "Fed and unfed (equal weight)"
    ),
    linear_estimates(X_diff, model)
  )
  
  sex_profiles <- tibble::tibble(
    focal = "sex_all",
    series_id = c("f", "m"),
    group = c("Female", "Male"),
    population = "All populations",
    winter_feeding = "Fed and unfed (equal weight)",
    sex = c("f", "m")
  )
  
  annual$profiles <- dplyr::bind_rows(annual$profiles, sex_profiles)
  annual$curves <- dplyr::bind_rows(annual$curves, sex_curves)
  annual$X <- rbind(annual$X, X_curves)
  annual$contrasts <- dplyr::bind_rows(annual$contrasts, sex_contrast)
  annual$X_contrasts <- rbind(annual$X_contrasts, X_diff)
  
  annual
}

# 6. Seasonal summary metrics -------------------------------------------------
# Calendar seasons: winter = Dec-Feb; summer = Jun-Aug (365-day calendar).

seasonal_summary_vector <- function(
    fit, doy, kind = c("trajectory", "contrast")
) {
  
  kind <- match.arg(kind)
  
  if (length(fit) != 365L || !identical(as.integer(doy), 1:365) ||
      any(!is.finite(fit))) {
    stop("Expected 365 finite daily values ordered from DOY 1 to 365.")
  }
  
  dates <- as.Date("2001-01-01") + doy - 1L
  months <- as.integer(format(dates, "%m"))
  winter <- months %in% c(12L, 1L, 2L)
  summer <- months %in% c(6L, 7L, 8L)
  
  out <- c(
    annual_mean = mean(fit),
    winter_mean = mean(fit[winter]),
    summer_mean = mean(fit[summer])
  )
  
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

seasonal_summary_rows <- function(annual) {
  
  parts <- list(
    trajectory = annual$curves,
    contrast = annual$contrasts
  )
  
  dplyr::bind_rows(lapply(names(parts), function(kind) {
    
    info <- parts[[kind]]
    groups <- info |>
      dplyr::distinct(
        focal, series_id, group, population, sex, winter_feeding
      )
    
    dplyr::bind_rows(lapply(seq_len(nrow(groups)), function(i) {
      
      g <- groups[i, ]
      idx <- which(info$focal == g$focal & info$series_id == g$series_id)
      idx <- idx[order(info$doy[idx])]
      
      values <- seasonal_summary_vector(
        info$fit[idx], info$doy[idx], kind
      )
      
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

extract_seasonal_metrics <- function(
    pred, response = c("HR", "TB", "activity")
) {
  
  response <- match.arg(response)
  
  list(
    response = response,
    summary = seasonal_summary_rows(pred),
    annual = pred
  )
}

# 7. Uncertainty in seasonal metrics ------------------------------------------
# Simulate fitted coefficients and recalculate every metric; do not refit or
# resample animals. Use the stored X matrices to preserve exact contrasts.

simulate_seasonal_metrics <- function(
    model, dat, point_metrics, response,
    n_draws = 2000L, seed = 12345L
) {
  
  # dat remains in the signature for compatibility with the existing pipeline.
  if (!identical(response, point_metrics$response)) {
    stop("The response does not match the seasonal point-metric object.")
  }
  
  if (length(n_draws) != 1L || !is.numeric(n_draws) ||
      !is.finite(n_draws) || n_draws < 100L ||
      n_draws != floor(n_draws)) {
    stop("n_draws must be an integer >= 100.")
  }
  n_draws <- as.integer(n_draws)
  
  annual <- point_metrics$annual
  parts <- list(
    trajectory = list(data = annual$curves, X = annual$X),
    contrast = list(data = annual$contrasts, X = annual$X_contrasts)
  )
  
  beta <- stats::coef(model)
  V <- tryCatch(
    stats::vcov(model, unconditional = TRUE),
    error = function(e) stats::vcov(model)
  )
  
  # Draw full coefficient vectors, retaining between-effect covariance.
  set.seed(seed)
  beta_draws <- MASS::mvrnorm(
    n = n_draws,
    mu = beta,
    Sigma = V
  )
  
  # Circular intervals handle dates close to 31 December / 1 January.
  # If a date has no meaningful point estimate, it must not receive a date CI.
  metric_interval <- function(draws, name, point) {
    
    draws <- draws[is.finite(draws)]
    n_valid <- length(draws)
    
    if (n_valid == 0L ||
        (grepl("_doy$", name) && !is.finite(point))) {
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
      
      # One 365-day curve per coefficient draw for this focal comparison.
      simulated <- X[ix, , drop = FALSE] %*% t(beta_draws)
      metric_names <- names(seasonal_summary_vector(
        simulated[, 1L], doy, kind
      ))
      
      metric_draws <- vapply(
        seq_len(n_draws),
        function(j) seasonal_summary_vector(simulated[, j], doy, kind),
        numeric(length(metric_names))
      )
      rownames(metric_draws) <- metric_names
      
      # Point estimates are from the fitted curve, not the simulation mean.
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
          kind = kind,
          focal = g$focal,
          series_id = g$series_id,
          metric = name,
          lower_95 = ci[1L],
          upper_95 = ci[2L],
          n_valid = as.integer(ci[3L]),
          n_draws = n_draws
        )
      }))
    }))
  }))
  
  if (any(intervals$n_valid < 0.9 * n_draws)) {
    warning("More than 10% of simulations failed for some seasonal metrics.")
  }
  
  # Preserve the existing summary-table API used in the seasonal pipeline.
  dplyr::left_join(
    point_metrics$summary,
    intervals,
    by = c("kind", "focal", "series_id", "metric")
  )
}
