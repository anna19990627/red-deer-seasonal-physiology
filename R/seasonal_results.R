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
  
  # Main figure: marginal feeding curves across all populations and sexes.
  append_all_population_feeding(model, dat, annual)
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

seasonal_plot_theme <- function() {
  ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_line(colour = "grey90", linewidth = .3),
      panel.grid.major.x = ggplot2::element_blank(),
      legend.position = "top",
      strip.text = ggplot2::element_text(face = "bold"),
      axis.text = ggplot2::element_text(colour = "black")
    )
}

plot_seasonal_annual <- function(annual, focal = c("feeding_all", "feeding_raetikon", "feeding", "sex", "population"),
                                 y_label = "Heart rate (bpm)", observations = NULL) {
  focal <- match.arg(focal)
  d <- dplyr::filter(annual$curves, .data$focal == .env$focal)
  if (!nrow(d)) stop("No curves for focal = ", focal)
  
  dates <- as.Date(sprintf("2001-%02d-15", 1:12))
  month_breaks <- as.integer(format(dates, "%j"))
  
  if (focal == "population") {
    p <- ggplot2::ggplot()
    if (!is.null(observations)) {
      p <- p + ggplot2::geom_point(
        data = observations,
        ggplot2::aes(x = doy, y = y_obs, colour = winter_feeding),
        alpha = .22, size = .55
      )
    }
    p <- p +
      ggplot2::geom_ribbon(
        data = d,
        ggplot2::aes(x = doy, ymin = lower, ymax = upper,
                     fill = winter_feeding, group = series_id),
        alpha = .18, colour = NA
      ) +
      ggplot2::geom_line(
        data = d,
        ggplot2::aes(x = doy, y = fit, colour = winter_feeding,
                     group = series_id), linewidth = .9
      ) +
      ggplot2::facet_wrap(~ population, scales = "free_y")
  } else {
    p <- ggplot2::ggplot()
    if (!is.null(observations)) {
      p <- p + ggplot2::geom_point(
        data = observations,
        ggplot2::aes(x = doy, y = y_obs, colour = group),
        alpha = .22, size = .55
      )
    }
    p <- p +
      ggplot2::geom_ribbon(
        data = d,
        ggplot2::aes(x = doy, ymin = lower, ymax = upper,
                     fill = group, group = series_id),
        alpha = .18, colour = NA
      ) +
      ggplot2::geom_line(
        data = d,
        ggplot2::aes(x = doy, y = fit, colour = group, group = series_id),
        linewidth = 1.05
      )
  }
  
  p <- p +
    ggplot2::scale_x_continuous(
      breaks = month_breaks, labels = month.abb,
      limits = c(1, 365), expand = ggplot2::expansion(mult = c(.005, .005))
    ) +
    ggplot2::labs(x = "Month", y = y_label,
                  colour = NULL, fill = NULL) +
    seasonal_plot_theme()
  
  # Match the existing grey/unfed and green/fed manuscript style.
  if (focal %in% c("feeding", "feeding_all", "feeding_raetikon")) {
    feeding_colours <- c(Unfed = "#999999", Fed = "#009E73")
    p <- p +
      ggplot2::scale_colour_manual(values = feeding_colours) +
      ggplot2::scale_fill_manual(values = feeding_colours)
  }
  
  p
}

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

plot_seasonal_contrast <- function(annual, focal = c("feeding_all", "feeding_raetikon", "feeding", "sex"),
                                   y_label = "Difference (response units)") {
  focal <- match.arg(focal)
  d <- dplyr::filter(annual$contrasts, .data$focal == .env$focal)
  dates <- as.Date(sprintf("2001-%02d-15", 1:12))
  
  ggplot2::ggplot(d, ggplot2::aes(x = doy, y = fit)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50", linetype = "dashed") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper),
                         fill = "grey75", alpha = .6) +
    ggplot2::geom_line(linewidth = 1.1, colour = "black") +
    ggplot2::scale_x_continuous(
      breaks = as.integer(format(dates, "%j")), labels = month.abb,
      limits = c(1, 365), expand = ggplot2::expansion(mult = c(.005, .005))
    ) +
    ggplot2::labs(x = "Month", y = y_label) +
    seasonal_plot_theme()
}

# 7. Save figures without using the temporal output filenames -----------------

save_seasonal_observed_plot <- function(plot, response, focal = "feeding") {
  folder <- "outputs/seasonal_figures"
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(folder, paste0("observed_fitted_", response, "_", focal, ".png"))
  ggplot2::ggsave(path, plot = plot, width = 7.2, height = 4.6,
                  units = "in", dpi = 400, bg = "white")
  path
}


make_seasonal_annual_figure <- function(
    hr_metrics, tb_metrics,
    focal = "feeding"
) {
  
  # 1. Create HR and TB panels -------------------------------
  
  hr <- plot_seasonal_annual(
    hr_metrics$annual, focal, "Heart rate (bpm)"
  ) +
    ggplot2::labs(tag = "a")
  
  tb <- plot_seasonal_annual(
    tb_metrics$annual, focal, "Rumen temperature (°C)"
  ) +
    ggplot2::labs(tag = "b")
  
  # 2. Panel-letter formatting -------------------------------
  
  tag_theme <- ggplot2::theme(
    plot.tag = ggplot2::element_text(face = "bold", size = 14),
    plot.tag.position = c(0.02, 0.98)
  )
  
  # 3. Combine HR and TB horizontally ------------------------
  
  fig_annual_core <- patchwork::wrap_plots(
    hr + tag_theme,
    tb + tag_theme,
    ncol = 2,
    widths = c(1, 1)
  )
  
  # 4. Match the temporal figure layout ----------------------
  
  fig_annual <- patchwork::wrap_plots(
    patchwork::plot_spacer(),
    fig_annual_core,
    patchwork::plot_spacer(),
    ncol = 1,
    heights = c(0.15, 0.70, 0.15)
  )
  
  return(fig_annual)
}


save_seasonal_annual_figure <- function(
    plot, stem = "seasonal_feeding_HR_TB"
) {
  folder <- "outputs/seasonal_figures"
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  pdf_file <- file.path(folder, paste0(stem, ".pdf"))
  tiff_file <- file.path(folder, paste0(stem, ".tiff"))
  ggplot2::ggsave(pdf_file, plot = plot, width = 297, height = 210,
                  units = "mm", device = "pdf", bg = "white",
                  useDingbats = FALSE)
  ggplot2::ggsave(tiff_file, plot = plot, width = 297, height = 210,
                  units = "mm", dpi = 600, compression = "lzw", bg = "white")
  c(pdf_file, tiff_file)
}
