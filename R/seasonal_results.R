# =============================================================================
# SEASONAL ANALYSIS | PREDICTIONS, UNCERTAINTY AND FIGURES
# =============================================================================
# Input: fitted daily-median mgcv::bam models and the matching daily dataset.
# No Hour variable, no diel averaging, no individual random-effect predictions.
# Predictions are conditional on explicitly identified population/sex/feeding
# combinations. The additional all-population feeding standardisation does
# explicitly include unobserved population x feeding combinations; interpret
# as model-based extrapolation, not independent within-population evidence.
#
# 1. Build supported prediction profiles
# 2. Annual trajectories and model-based pointwise 95% intervals
# 3. Model-derived annual and seasonal summaries
# 4. 95% coefficient-simulation intervals for those summaries
# 5. Plots and file exports
#
# Functions only; targets handles execution. Required: dplyr, tidyr, tibble,
# ggplot2, mgcv, MASS and patchwork (namespace-qualified calls where useful).

# 1. Supported combinations and a common prediction grid ----------------------

make_seasonal_profiles <- function(
    dat,
    reference_population = "raetikon",
    reference_feeding = "no",
    reference_sex = "f"
) {
  keys <- dat |>
    dplyr::transmute(
      population = as.character(population),
      winter_feeding = as.character(winter_feeding),
      sex = as.character(sex)
    ) |>
    dplyr::distinct()
  
  exists <- function(pop, feeding, sex_value) {
    any(keys$population == pop &
          keys$winter_feeding == feeding & keys$sex == sex_value)
  }
  
  # A within-population feeding contrast is the most defensible primary
  # comparison because most other populations have a single feeding regime.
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
  
  feeding_profiles <- tibble::tibble(
    focal = "feeding", series_id = c("no", "yes"),
    group = c("Unfed", "Fed"),
    population = reference_population,
    winter_feeding = c("no", "yes"), sex = reference_sex
  )
  
  sex_profiles <- tibble::tibble(
    focal = "sex", series_id = c("f", "m"),
    group = c("Female", "Male"),
    population = reference_population,
    winter_feeding = reference_feeding, sex = c("f", "m")
  )
  
  # Population plots never invent an unobserved population x feeding pairing.
  # Hold sex at reference_sex; drop combinations without that sex observed.
  population_profiles <- keys |>
    dplyr::filter(sex == reference_sex) |>
    dplyr::distinct(population, winter_feeding, sex) |>
    dplyr::arrange(population, winter_feeding) |>
    dplyr::mutate(
      focal = "population",
      series_id = paste(population, winter_feeding, sep = "__"),
      group = ifelse(winter_feeding == "yes", "Fed", "Unfed")
    ) |>
    dplyr::select(focal, series_id, group, population, winter_feeding, sex)
  
  dplyr::bind_rows(feeding_profiles, sex_profiles, population_profiles)
}

# 2. Annual predictions, including direct model contrasts ---------------------

predict_seasonal_annual <- function(
    model, dat,
    reference_population = "raetikon",
    reference_feeding = "no",
    reference_sex = "f"
) {
  required <- c("doy", "ID", "population", "winter_feeding", "sex",
                "feeding_by", "sex_by", "population_by")
  missing <- setdiff(required, names(dat))
  if (length(missing)) {
    stop("Missing seasonal prediction columns: ", paste(missing, collapse = ", "))
  }
  
  profiles <- make_seasonal_profiles(
    dat, reference_population, reference_feeding, reference_sex
  )
  
  grid <- tidyr::crossing(profiles, doy = 1:365) |>
    dplyr::mutate(
      population = factor(population, levels = levels(dat$population)),
      winter_feeding = factor(winter_feeding, levels = levels(dat$winter_feeding)),
      sex = factor(sex, levels = levels(dat$sex)),
      population_by = ordered(as.character(population),
                              levels = levels(dat$population_by)),
      feeding_by = ordered(as.character(winter_feeding),
                           levels = levels(dat$feeding_by)),
      sex_by = ordered(as.character(sex), levels = levels(dat$sex_by)),
      ID = factor(levels(factor(dat$ID))[1],
                  levels = levels(factor(dat$ID)))
    )
  
  if (anyNA(grid[c("population", "winter_feeding", "sex",
                   "population_by", "feeding_by", "sex_by", "ID")])) {
    stop("Prediction grid has missing factor levels; check model and data references.")
  }
  
  # lpmatrix retains all parametric effects and the group-specific smooths.
  X <- stats::predict(model, newdata = as.data.frame(grid),
                      type = "lpmatrix", discrete = FALSE)
  X[, grepl("^s\\(ID\\)", colnames(X))] <- 0  # exclude individual RE
  
  beta <- stats::coef(model)
  V <- tryCatch(stats::vcov(model, unconditional = TRUE),
                error = function(e) stats::vcov(model))
  
  estimate <- function(Xsub) {
    value <- as.numeric(Xsub %*% beta)
    se <- sqrt(pmax(0, rowSums((Xsub %*% V) * Xsub)))
    tibble::tibble(fit = value, se = se,
                   lower = value - 1.96 * se, upper = value + 1.96 * se)
  }
  
  curves <- dplyr::bind_cols(grid, estimate(X))
  
  # Exact contrasts are obtained from X_high - X_low; do NOT subtract
  # independent confidence limits or treat predictions as independent.
  make_contrast <- function(focal, high, low, id, label) {
    ih <- which(grid$focal == focal & grid$series_id == high)
    il <- which(grid$focal == focal & grid$series_id == low)
    if (length(ih) != 365L || length(il) != 365L ||
        !identical(grid$doy[ih], grid$doy[il])) {
      stop("Could not align prediction profiles for ", id)
    }
    XC <- X[ih, , drop = FALSE] - X[il, , drop = FALSE]
    # Compute scalar metadata BEFORE tibble() creates a focal column.
    contrast_sex <- if (focal == "feeding") reference_sex else NA_character_
    contrast_feeding <- if (focal == "sex") reference_feeding else NA_character_
    meta <- tibble::tibble(
      focal = focal, series_id = id, group = label,
      doy = grid$doy[ih],
      population = reference_population,
      sex = contrast_sex,
      winter_feeding = contrast_feeding
    )
    list(grid = dplyr::bind_cols(meta, estimate(XC)), X = XC)
  }
  
  c_feeding <- make_contrast("feeding", "yes", "no", "fed_minus_unfed",
                             "Fed minus unfed")
  c_sex <- make_contrast("sex", "m", "f", "male_minus_female",
                         "Male minus female")
  
  annual <- list(
    profiles = profiles,
    curves = curves,
    contrasts = dplyr::bind_rows(c_feeding$grid, c_sex$grid),
    X = X,
    X_contrasts = rbind(c_feeding$X, c_sex$X),
    reference = list(population = reference_population,
                     feeding = reference_feeding, sex = reference_sex)
  )
  
  # Supplement: marginal feeding curves for Rätikon, averaging both sexes.
  # Keep the older female-conditional curves as focal = "feeding" for reference.
  annual <- append_all_population_feeding(
    model, dat, annual,
    population_subset = reference_population,
    focal = "feeding_raetikon",
    population_label = reference_population
  )
  
  # Main feeding comparison --------------------------------------
  
  annual <- append_all_population_feeding(
    model, dat, annual
  )
  
  # Main sex comparison ------------------------------------------
  
  annual <- append_all_population_sex(
    model, annual
  )
  
  return(annual)
}

# 3. Balanced feeding standardisation across populations and sexes ------------

append_all_population_feeding <- function(
    model, dat, annual,
    population_subset = NULL,
    focal = "feeding_all",
    population_label = "All populations"
) {
  
  # Equal weight for each observed population and both observed sexes.
  # Both feeding regimes are predicted for EVERY population, including the
  # regime absent from that population. This is model-based extrapolation.
  populations <- levels(dat$population)
  populations <- populations[populations %in% as.character(dat$population)]
  if (!is.null(population_subset)) {
    populations <- intersect(populations, population_subset)
  }
  sexes <- levels(dat$sex)
  sexes <- sexes[sexes %in% as.character(dat$sex)]
  
  if (!length(populations) || !length(sexes)) {
    stop("No observed populations or sexes for all-population predictions.")
  }
  
  # A transparent audit of observed support for all 2 x population x sex cells.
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
    warning("Some feeding-by-sex cells have no observed animal-days for ",
            population_label, ". Their predictions are extrapolations.")
  }
  
  # Each of the 365 x 2 curves is averaged over the selected population x sex cells,
  # rather than using the observed (unbalanced) number of animal-days.
  grid <- tidyr::expand_grid(
    winter_feeding = c("no", "yes"),
    doy = 1:365,
    population = populations,
    sex = sexes
  ) |>
    dplyr::mutate(
      population = factor(population, levels = levels(dat$population)),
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
      ID = factor(
        levels(factor(dat$ID))[1], levels = levels(factor(dat$ID))
      )
    )
  
  if (anyNA(grid[c("population", "winter_feeding", "sex",
                   "population_by", "feeding_by", "sex_by", "ID")])) {
    stop("All-population prediction grid contains unknown factor levels.")
  }
  
  X_full <- stats::predict(
    model, newdata = as.data.frame(grid),
    type = "lpmatrix", discrete = FALSE
  )
  X_full[, grepl("^s\\(ID\\)", colnames(X_full))] <- 0
  
  # Row groups 1:365 are unfed; 366:730 are fed. All rows within a group
  # contain the same feeding regime and DOY but different population/sex.
  group_id <- (match(as.character(grid$winter_feeding), c("no", "yes")) - 1L) *
    365L + grid$doy
  group_count <- tabulate(group_id, nbins = 730L)
  if (any(group_count != length(populations) * length(sexes))) {
    stop("Unexpected cell counts in all-population standardisation.")
  }
  X_average <- rowsum(X_full, group = group_id, reorder = TRUE)
  X_average <- sweep(X_average, 1L, group_count, "/")
  
  if (!identical(colnames(annual$X), colnames(X_average))) {
    stop("New and existing prediction matrices have different coefficient columns.")
  }
  
  beta <- stats::coef(model)
  V <- tryCatch(
    stats::vcov(model, unconditional = TRUE),
    error = function(e) stats::vcov(model)
  )
  estimate <- function(X) {
    fit <- as.numeric(X %*% beta)
    se <- sqrt(pmax(0, rowSums((X %*% V) * X)))
    tibble::tibble(
      fit = fit,
      se = se,
      lower = fit - 1.96 * se,
      upper = fit + 1.96 * se
    )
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
    estimate(X_average)
  )
  
  no_i <- which(keys$winter_feeding == "no")
  yes_i <- which(keys$winter_feeding == "yes")
  if (!identical(keys$doy[no_i], keys$doy[yes_i])) {
    stop("Fed and unfed prediction days do not align.")
  }
  X_diff <- X_average[yes_i, , drop = FALSE] -
    X_average[no_i, , drop = FALSE]
  all_contrast <- dplyr::bind_cols(
    tibble::tibble(
      focal = focal,
      series_id = "fed_minus_unfed",
      group = "Fed minus unfed",
      doy = keys$doy[yes_i],
      population = population_label,
      sex = "Female + male (equal weight)",
      winter_feeding = NA_character_
    ),
    estimate(X_diff)
  )
  
  all_profiles <- tibble::tibble(
    focal = focal,
    series_id = c("no", "yes"),
    group = c("Unfed", "Fed"),
    population = population_label,
    winter_feeding = c("no", "yes"),
    sex = "Female + male (equal weight)"
  )
  
  # Keep rows in the SAME order as the corresponding lpmatrix rows. This
  # matters for simulated extrema, seasonal means and confidence intervals.
  annual$profiles <- dplyr::bind_rows(annual$profiles, all_profiles)
  annual$curves <- dplyr::bind_rows(annual$curves, all_curves)
  annual$X <- rbind(annual$X, X_average)
  annual$contrasts <- dplyr::bind_rows(annual$contrasts, all_contrast)
  annual$X_contrasts <- rbind(annual$X_contrasts, X_diff)
  annual[[paste0(focal, "_support")]] <- support
  annual[[paste0(focal, "_weights")]] <- list(
    populations = populations, sexes = sexes,
    rule = "Each population and each sex receive equal weight in both regimes"
  )
  annual
}


# 3.1 Sex-specific trajectories across all populations ---------

append_all_population_sex <- function(model, annual) {
  
  # 1. Identify the existing predictions ----------------------
  
  idx <- function(data, focal_value, series_value) {
    
    i <- which(
      data$focal == focal_value &
        data$series_id == series_value
    )
    
    i[order(data$doy[i])]
  }
  
  i_unfed <- idx(
    annual$curves, "feeding_all", "no"
  )
  
  i_fed <- idx(
    annual$curves, "feeding_all", "yes"
  )
  
  i_diff <- idx(
    annual$contrasts, "sex", "male_minus_female"
  )
  
  # All trajectories must contain 365 ordered days.
  if (
    any(lengths(list(i_unfed, i_fed, i_diff)) != 365L) ||
    !identical(annual$curves$doy[i_unfed], 1:365) ||
    !identical(annual$curves$doy[i_fed], 1:365) ||
    !identical(annual$contrasts$doy[i_diff], 1:365)
  ) {
    stop("Could not align sex and feeding predictions.")
  }
  
  # 2. Standardise across populations and feeding regimes -----
  
  # feeding_all is already averaged equally across
  # populations and both sexes.
  #
  # Average fed and unfed trajectories equally to obtain
  # the midpoint between the female and male trajectories.
  
  X_mid <- (
    annual$X[i_unfed, , drop = FALSE] +
      annual$X[i_fed, , drop = FALSE]
  ) / 2
  
  # Male-minus-female difference from the fitted GAMM.
  # This is independent of feeding and population because
  # M7 has no sex-by-feeding or sex-by-population interaction.
  
  X_diff <- annual$X_contrasts[
    i_diff, , drop = FALSE
  ]
  
  # Recover standardised female and male trajectories.
  X_female <- X_mid - X_diff / 2
  X_male <- X_mid + X_diff / 2
  
  X_curves <- rbind(X_female, X_male)
  
  # 3. Calculate fitted values and 95% intervals --------------
  
  beta <- stats::coef(model)
  
  V <- tryCatch(
    stats::vcov(model, unconditional = TRUE),
    error = function(e) stats::vcov(model)
  )
  
  estimate <- function(X) {
    
    fit <- as.numeric(X %*% beta)
    
    se <- sqrt(pmax(
      0,
      rowSums((X %*% V) * X)
    ))
    
    tibble::tibble(
      fit = fit,
      se = se,
      lower = fit - 1.96 * se,
      upper = fit + 1.96 * se
    )
  }
  
  # 4. Create female and male prediction tables ----------------
  
  keys <- tidyr::expand_grid(
    series_id = c("f", "m"),
    doy = 1:365
  )
  
  sex_curves <- dplyr::bind_cols(
    
    tibble::tibble(
      focal = "sex_all",
      series_id = keys$series_id,
      group = ifelse(
        keys$series_id == "f",
        "Female",
        "Male"
      ),
      doy = keys$doy,
      population = "All populations",
      sex = keys$series_id,
      winter_feeding = "Fed and unfed (equal weight)"
    ),
    
    estimate(X_curves)
  )
  
  # 5. Create the male-minus-female contrast ------------------
  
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
    
    estimate(X_diff)
  )
  
  # 6. Create profile metadata --------------------------------
  
  sex_profiles <- tibble::tibble(
    focal = "sex_all",
    series_id = c("f", "m"),
    group = c("Female", "Male"),
    population = "All populations",
    winter_feeding = "Fed and unfed (equal weight)",
    sex = c("f", "m")
  )
  
  # 7. Append predictions to the existing annual results ------
  
  # Preserve the exact row order of the lpmatrix objects.
  # The uncertainty simulations depend on this alignment.
  
  annual$profiles <- dplyr::bind_rows(
    annual$profiles,
    sex_profiles
  )
  
  annual$curves <- dplyr::bind_rows(
    annual$curves,
    sex_curves
  )
  
  annual$X <- rbind(
    annual$X,
    X_curves
  )
  
  annual$contrasts <- dplyr::bind_rows(
    annual$contrasts,
    sex_contrast
  )
  
  annual$X_contrasts <- rbind(
    annual$X_contrasts,
    X_diff
  )
  
  return(annual)
}


# 4. Annual/seasonal model-derived point estimates ----------------------------

seasonal_summary_vector <- function(fit, doy, kind = c("trajectory", "contrast")) {
  kind <- match.arg(kind)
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
    out <- c(out,
             annual_minimum = min(fit),
             minimum_doy = doy[which.min(fit)],
             annual_maximum = max(fit),
             maximum_doy = doy[which.max(fit)],
             annual_amplitude = max(fit) - min(fit)
    )
  } else {
    abs_max <- max(abs(fit))
    out <- c(out,
             maximum_absolute_contrast = abs_max,
             max_contrast_doy = if (abs_max < 1e-10) NA_real_ else doy[which.max(abs(fit))]
    )
  }
  out
}

seasonal_summary_rows <- function(annual) {
  pieces <- list(
    trajectory = list(data = annual$curves),
    contrast = list(data = annual$contrasts)
  )
  
  dplyr::bind_rows(lapply(names(pieces), function(kind) {
    info <- pieces[[kind]]$data
    groups <- info |>
      dplyr::distinct(focal, series_id, group, population, sex, winter_feeding)
    dplyr::bind_rows(lapply(seq_len(nrow(groups)), function(i) {
      g <- groups[i, ]
      idx <- which(info$focal == g$focal & info$series_id == g$series_id)
      idx <- idx[order(info$doy[idx])]
      values <- seasonal_summary_vector(
        info$fit[idx], info$doy[idx], kind
      )
      tibble::tibble(
        kind = kind, focal = g$focal, series_id = g$series_id,
        group = g$group, population = as.character(g$population),
        sex = as.character(g$sex),
        winter_feeding = as.character(g$winter_feeding),
        metric = names(values), estimate = as.numeric(values)
      )
    }))
  }))
}

extract_seasonal_metrics <- function(pred, response = c("HR", "TB", "activity")) {
  response <- match.arg(response)
  list(
    response = response,
    summary = seasonal_summary_rows(pred),
    annual = pred
  )
}

# 5. Coefficient simulations for metrics (approximate 95% intervals) ----------

simulate_seasonal_metrics <- function(
    model, dat, point_metrics, response,
    n_draws = 2000L, seed = 12345L
) {
  if (!identical(response, point_metrics$response)) {
    stop("The response does not match the seasonal point-metric object.")
  }
  if (length(n_draws) != 1L || n_draws < 100L) {
    stop("n_draws must be at least 100.")
  }
  
  annual <- point_metrics$annual
  V <- tryCatch(stats::vcov(model, unconditional = TRUE),
                error = function(e) stats::vcov(model))
  set.seed(seed)
  beta_draws <- MASS::mvrnorm(
    n = n_draws, mu = stats::coef(model), Sigma = V
  )
  
  parts <- list(
    trajectory = list(data = annual$curves, X = annual$X),
    contrast = list(data = annual$contrasts, X = annual$X_contrasts)
  )
  
  intervals <- dplyr::bind_rows(lapply(names(parts), function(kind) {
    info <- parts[[kind]]$data
    X <- parts[[kind]]$X
    groups <- info |>
      dplyr::distinct(focal, series_id)
    
    dplyr::bind_rows(lapply(seq_len(nrow(groups)), function(i) {
      g <- groups[i, ]
      ix <- which(info$focal == g$focal & info$series_id == g$series_id)
      ix <- ix[order(info$doy[ix])]
      doy <- info$doy[ix]
      simulated <- X[ix, , drop = FALSE] %*% t(beta_draws)
      metric_draws <- vapply(seq_len(n_draws), function(j) {
        seasonal_summary_vector(simulated[, j], doy, kind)
      }, numeric(length(seasonal_summary_vector(simulated[, 1], doy, kind))))
      rownames(metric_draws) <- names(seasonal_summary_vector(simulated[, 1], doy, kind))
      
      estimate_one <- function(x, name, point) {
        x <- x[is.finite(x)]
        if (!length(x)) return(c(NA_real_, NA_real_, 0))
        # Dates live on a circular 365-day calendar. Calculate intervals
        # around the fitted date rather than across the Dec/Jan discontinuity.
        if (grepl("_doy$", name) && is.finite(point)) {
          delta <- ((x - point + 182) %% 365) - 182
          q <- as.numeric(stats::quantile(delta, c(.025, .975)))
          q <- ((point + q - 1) %% 365) + 1
        } else {
          q <- as.numeric(stats::quantile(x, c(.025, .975)))
        }
        c(q, length(x))
      }
      
      point <- point_metrics$summary |>
        dplyr::filter(kind == !!kind, focal == g$focal,
                      series_id == g$series_id)
      
      dplyr::bind_rows(lapply(seq_len(nrow(metric_draws)), function(k) {
        name <- rownames(metric_draws)[k]
        p <- point$estimate[match(name, point$metric)]
        q <- estimate_one(metric_draws[k, ], name, p)
        tibble::tibble(
          kind = kind, focal = g$focal, series_id = g$series_id,
          metric = name, lower_95 = q[1], upper_95 = q[2],
          n_valid = as.integer(q[3]), n_draws = as.integer(n_draws)
        )
      }))
    }))
  }))
  
  dplyr::left_join(
    point_metrics$summary, intervals,
    by = c("kind", "focal", "series_id", "metric")
  )
}

# 6. Plot annual trajectories and contrasts -----------------------------------

# seasonal_plot_theme is defined in seasonal_figures.R.


# plot_seasonal_annual is defined in seasonal_figures.R.


# 8. Sex-specific annotations for the manuscript figure ------------

# add_seasonal_sex_annotations is defined in seasonal_figures.R.


plot_seasonal_observed <- function(dat, annual,
                                   focal = c("feeding_raetikon", "feeding", "sex", "population"),
                                   y_label = "Heart rate (bpm)") {
  focal <- match.arg(focal)
  
  # The Rätikon prediction averages females and males equally. Construct
  # observed points using the same sex-balancing rule, and only plot days
  # where both sexes contribute within the corresponding feeding regime.
  if (focal == "feeding_raetikon") {
    obs <- dat |>
      dplyr::filter(as.character(population) == annual$reference$population) |>
      dplyr::mutate(
        sex = as.character(sex),
        winter_feeding = as.character(winter_feeding)
      ) |>
      dplyr::filter(sex %in% c("f", "m"), winter_feeding %in% c("no", "yes")) |>
      dplyr::group_by(doy, winter_feeding, sex) |>
      dplyr::summarise(sex_median = stats::median(y), .groups = "drop") |>
      dplyr::group_by(doy, winter_feeding) |>
      dplyr::summarise(
        y_obs = mean(sex_median),
        n_sexes = dplyr::n_distinct(sex),
        .groups = "drop"
      ) |>
      dplyr::filter(n_sexes == 2L) |>
      dplyr::mutate(
        group = dplyr::if_else(winter_feeding == "yes", "Fed", "Unfed"),
        population = annual$reference$population
      )
    return(plot_seasonal_annual(annual, focal, y_label, observations = obs))
  }
  
  profiles <- annual$profiles |>
    dplyr::filter(.data$focal == .env$focal) |>
    dplyr::select(group, population, winter_feeding, sex)
  
  # Each daily median is an animal-day observation. Descriptive observed medians
  # are shown only for the SAME strata as the conditional model predictions.
  obs <- dat |>
    dplyr::transmute(
      doy, y,
      population = as.character(population),
      winter_feeding = as.character(winter_feeding),
      sex = as.character(sex)
    ) |>
    dplyr::inner_join(profiles, by = c("population", "winter_feeding", "sex")) |>
    dplyr::group_by(doy, group, population, winter_feeding) |>
    dplyr::summarise(y_obs = stats::median(y, na.rm = TRUE), .groups = "drop")
  
  plot_seasonal_annual(annual, focal, y_label, observations = obs)
}


# 8. Supplementary sex-specific observed-versus-fitted figures ----

plot_seasonal_sex_supplement <- function(
    dat, annual, y_label
) {
  
  # 8.1 Check available predictions ----------------------------
  
  if (!"sex_all" %in% annual$curves$focal) {
    stop("sex_all predictions are missing.")
  }
  
  # 8.2 Calculate observed daily summaries --------------------
  
  # Seasonal data contain one median per animal-day.
  # For each sex and day of year, calculate the median
  # across the available animal-day observations.
  
  obs <- dat |>
    dplyr::filter(
      is.finite(y),
      doy %in% 1:365,
      as.character(sex) %in% c("f", "m")
    ) |>
    dplyr::mutate(
      group = dplyr::case_when(
        as.character(sex) == "f" ~ "Female",
        as.character(sex) == "m" ~ "Male"
      )
    ) |>
    dplyr::group_by(doy, group) |>
    dplyr::summarise(
      y_obs = stats::median(y),
      n_animals = dplyr::n_distinct(ID),
      .groups = "drop"
    )
  
  # 8.3 Plot observed and fitted trajectories -----------------
  
  p <- plot_seasonal_annual(
    annual = annual,
    focal = "sex_all",
    y_label = y_label,
    observations = obs
  )
  
  # 8.4 Match the supplementary figure style ------------------
  
  p +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      legend.position = "top",
      legend.text = ggplot2::element_text(size = 11),
      
      axis.title = ggplot2::element_text(size = 13),
      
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


# 9. Supplementary feeding-specific observed-versus-fitted figures ----

plot_seasonal_feeding_supplement <- function(
    dat, annual, y_label,
    focal = c("feeding_all", "feeding_raetikon")
) {
  
  focal <- match.arg(focal)
  
  # 9.1 Check prediction availability --------------------------
  
  if (!focal %in% annual$curves$focal) {
    stop("Missing predictions for: ", focal)
  }
  
  # 9.2 Select observations -----------------------------------
  
  # Rätikon-only observations when requested.
  if (focal == "feeding_raetikon") {
    dat <- dat |>
      dplyr::filter(
        as.character(population) ==
          annual$reference$population
      )
  }
  
  # The seasonal dataset contains one median per animal-day.
  #
  # Calculate observed medians within each sex and feeding
  # regime, then average females and males equally.
  
  obs <- dat |>
    dplyr::filter(
      is.finite(y),
      doy %in% 1:365,
      as.character(winter_feeding) %in% c("no", "yes"),
      as.character(sex) %in% c("f", "m")
    ) |>
    dplyr::mutate(
      winter_feeding = as.character(winter_feeding),
      sex = as.character(sex)
    ) |>
    dplyr::group_by(doy, winter_feeding, sex) |>
    dplyr::summarise(
      sex_median = stats::median(y),
      .groups = "drop"
    ) |>
    dplyr::group_by(doy, winter_feeding) |>
    dplyr::summarise(
      y_obs = mean(sex_median),
      n_sexes = dplyr::n_distinct(sex),
      .groups = "drop"
    ) |>
    dplyr::filter(n_sexes == 2L) |>
    dplyr::mutate(
      group = dplyr::if_else(
        winter_feeding == "yes",
        "Fed",
        "Unfed"
      )
    )
  
  # 9.3 Plot observations and model predictions ----------------
  
  p <- plot_seasonal_annual(
    annual = annual,
    focal = focal,
    y_label = y_label,
    observations = obs
  )
  
  # 9.4 Match existing supplementary style --------------------
  
  p +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      legend.position = "top",
      legend.text = ggplot2::element_text(size = 11),
      
      axis.title = ggplot2::element_text(size = 13),
      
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


# plot_seasonal_contrast is defined in seasonal_figures.R.


# 7. Save figures without using the temporal output filenames -----------------

# save_seasonal_observed_plot is defined in seasonal_figures.R.


# make_seasonal_annual_figure is defined in seasonal_figures.R.


# save_seasonal_annual_figure is defined in seasonal_figures.R.


# =============================================================================
# SUPPLEMENTARY FIGURES | OBSERVATION-MATCHED SEASONAL PREDICTIONS
# =============================================================================

# 1. Aggregate observed and fitted values with identical weights ------------

prepare_seasonal_matched_plot <- function(
    model, dat, focal = c("sex", "feeding")
) {
  
  focal <- match.arg(focal)
  
  # 1.1 Select valid daily observations -----------------------
  
  d <- dat |>
    dplyr::filter(
      is.finite(y),
      doy %in% 1:365,
      as.character(sex) %in% c("f", "m"),
      as.character(winter_feeding) %in% c("no", "yes")
    ) |>
    dplyr::mutate(
      group = if (focal == "sex") {
        dplyr::recode(
          as.character(sex),
          f = "Female",
          m = "Male"
        )
      } else {
        dplyr::recode(
          as.character(winter_feeding),
          no = "Unfed",
          yes = "Fed"
        )
      },
      
      secondary = if (focal == "sex") {
        as.character(winter_feeding)
      } else {
        as.character(sex)
      }
    )
  
  # 1.2 For sex comparisons, retain common observed cells -----
  # Both sexes must occur within the same population,
  # feeding regime and day of year.
  
  if (focal == "sex") {
    
    shared_cells <- d |>
      dplyr::distinct(
        doy, population, winter_feeding, sex
      ) |>
      dplyr::count(
        doy, population, winter_feeding,
        name = "n_sexes"
      ) |>
      dplyr::filter(n_sexes == 2L) |>
      dplyr::select(
        doy, population, winter_feeding
      )
    
    d <- dplyr::semi_join(
      d,
      shared_cells,
      by = c("doy", "population", "winter_feeding")
    )
  }
  
  if (nrow(d) == 0L) {
    stop("No supported observations for focal = ", focal)
  }
  
  # 1.3 Calculate hierarchical aggregation weights ------------
  #
  # Each represented population contributes equally.
  # Within populations, represented secondary groups
  # (feeding regimes or sexes) contribute equally.
  # Within each cell, animal-day records contribute equally.
  
  d <- d |>
    dplyr::group_by(
      doy, group, population, secondary
    ) |>
    dplyr::mutate(
      n_cell = dplyr::n()
    ) |>
    dplyr::ungroup() |>
    
    dplyr::group_by(
      doy, group, population
    ) |>
    dplyr::mutate(
      n_secondary = dplyr::n_distinct(secondary)
    ) |>
    dplyr::ungroup() |>
    
    dplyr::group_by(doy, group) |>
    dplyr::mutate(
      n_populations = dplyr::n_distinct(population)
    ) |>
    dplyr::ungroup() |>
    
    dplyr::mutate(
      plot_weight = 1 /
        (n_cell * n_secondary * n_populations)
    )
  
  # 1.4 Define the daily prediction groups --------------------
  
  keys <- d |>
    dplyr::distinct(doy, group) |>
    dplyr::arrange(group, doy) |>
    dplyr::mutate(group_id = dplyr::row_number())
  
  d <- dplyr::left_join(
    d, keys,
    by = c("doy", "group")
  )
  
  # Each group's weights must sum to one.
  weight_sums <- rowsum(
    matrix(d$plot_weight, ncol = 1),
    d$group_id,
    reorder = TRUE
  )[, 1]
  
  if (any(abs(weight_sums - 1) > 1e-8)) {
    stop("Prediction weights do not sum to one.")
  }
  
  # 1.5 Obtain model predictions for the actual observations --
  
  X <- stats::predict(
    model,
    newdata = as.data.frame(d),
    type = "lpmatrix",
    discrete = FALSE
  )
  
  # Retain individual random effects.
  # The prediction matrix is averaged with the same
  # weights as the observed animal-day values.
  
  X_average <- rowsum(
    sweep(X, 1, d$plot_weight, "*"),
    group = d$group_id,
    reorder = TRUE
  )
  
  observed <- rowsum(
    matrix(d$y * d$plot_weight, ncol = 1),
    group = d$group_id,
    reorder = TRUE
  )[, 1]
  
  # 1.6 Calculate fitted values and uncertainty ---------------
  
  beta <- stats::coef(model)
  
  V <- tryCatch(
    stats::vcov(model, unconditional = TRUE),
    error = function(e) stats::vcov(model)
  )
  
  fit <- as.numeric(X_average %*% beta)
  
  se <- sqrt(pmax(
    0,
    rowSums((X_average %*% V) * X_average)
  ))
  
  # 1.7 Return the observation-matched summary ----------------
  
  tibble::tibble(
    doy = keys$doy,
    group = keys$group,
    observed = observed,
    fit = fit,
    lower = fit - 1.96 * se,
    upper = fit + 1.96 * se
  )
}


# 2. Create the supplementary plot -----------------------------------------

# Supplementary figures: observed data + standardised GAMM curves ----

plot_seasonal_matched_supplement <- function(
    model, dat, annual,
    focal = c("sex", "feeding"),
    y_label
) {
  
  focal <- match.arg(focal)
  
  # 1. Observed data ------------------------------------------
  # Keep the hierarchical weighting method used previously.
  
  observed <- prepare_seasonal_matched_plot(
    model = model,
    dat = dat,
    focal = focal
  ) |>
    dplyr::transmute(
      doy,
      group,
      y_obs = observed
    )
  
  # 2. Select the original smooth GAMM predictions ------------
  
  prediction_focal <- if (focal == "sex") {
    "sex_all"
  } else {
    "feeding_all"
  }
  
  # 3. Plot observed points + original fitted curves ----------
  
  p <- plot_seasonal_annual(
    annual = annual,
    focal = prediction_focal,
    y_label = y_label,
    observations = observed
  )
  
  # 4. Match supplementary figure styling ---------------------
  
  p +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      legend.position = "top",
      legend.text = ggplot2::element_text(size = 11),
      axis.title = ggplot2::element_text(size = 13),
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

