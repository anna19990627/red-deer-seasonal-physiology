# =============================================================================
# HFI OBSERVATIONS AND DESCRIPTIVE CHECKS
# =============================================================================
# Input: prepared hourly HFI datasets and the shared model_input.
# Summarise observed diel values for the supplementary prediction overlays.
# Describe HFI coverage and its pooled association with winter feeding.
# Plot points are model-adjusted hourly summaries; coverage checks remain descriptive.

# 1. Model-adjusted HFI diel profiles -----------------------------------

# Background points for supplementary figures
prepare_hfi_plot_observations <- function(dat, model, prediction) {
  
  # Expect the already-prepared data for exactly one response and season.
  required <- c(
    "response", "season", "Hour", "HFI_class", "y",
    "population", "ID", "date"
  )
  missing <- setdiff(required, names(dat))
  
  if (length(missing) > 0L) {
    stop("Missing HFI observation columns: ", paste(missing, collapse = ", "))
  }
  
  response <- unique(as.character(dat$response))
  season <- unique(as.character(dat$season))
  
  if (nrow(dat) == 0L || length(response) != 1L ||
      length(season) != 1L ||
      !response %in% c("HR", "TB", "activity") ||
      !season %in% c("Summer", "Winter") ||
      anyNA(dat[required]) ||
      any(!is.finite(dat$y)) ||
      any(!is.finite(dat$Hour)) ||
      any(dat$Hour < 0 | dat$Hour >= 24) ||
      !all(as.character(dat$HFI_class) %in% c("Low HFI", "High HFI"))) {
    stop("HFI observations must contain valid records for one response/season.")
  }
  
  if (!identical(response, prediction$settings$response) ||
      !identical(season, prediction$settings$season)) {
    stop("HFI observations do not match the prediction response/season.")
  }
  
  # Use means for Gaussian models and medians for scaled Student-t models.
  aggregate_obs <- if (model$family$family == "gaussian") {
    mean
  } else {
    stats::median
  }

  # Predict each observation at its recorded time, including random effects.
  dat$conditional_fit <- stats::predict(
    model, newdata = dat, type = "response",
    discrete = FALSE, block.size = 5000L
  )

  curves <- prediction$predictions |>
    dplyr::select(Hour, HFI_class, standardised_fit = fit)

  if (anyDuplicated(curves[c("Hour", "HFI_class")])) {
    stop("Duplicate HFI prediction hours/classes.")
  }

  # Summarise residuals within each HFI class and hourly bin.
  # Assign the summaries to the midpoint of each hourly bin.
  observed <- dat |>
    dplyr::mutate(
      residual = y - conditional_fit,
      hour_bin = as.integer(floor(Hour)),
      Hour = hour_bin + 0.5,
      HFI_class = factor(
        as.character(HFI_class), levels = c("Low HFI", "High HFI")
      )
    ) |>
    dplyr::group_by(HFI_class, Hour) |>
    dplyr::summarise(
      residual = aggregate_obs(residual),
      n_records = dplyr::n(),
      n_animals = dplyr::n_distinct(population, ID),
      n_animal_days = dplyr::n_distinct(population, ID, date),
      .groups = "drop"
    ) |>
    dplyr::left_join(curves, by = c("Hour", "HFI_class")) |>
    dplyr::mutate(
      y_obs = standardised_fit + residual,
      response = response,
      season = season,
      .before = 1L
    ) |>
    dplyr::arrange(HFI_class, Hour)

  stopifnot(nrow(observed) > 0L, all(is.finite(observed$y_obs)))
  observed
}

# 2. HFI sampling coverage ----------------------------------------------

# Count unique animal-days and animals in each HFI class by season/population.
summarise_hfi_support <- function(dat) {
  
  required <- c("season", "population", "ID", "date", "HFI_class")
  missing <- setdiff(required, names(dat))
  
  if (length(missing) > 0L) {
    stop("Missing HFI coverage columns: ", paste(missing, collapse = ", "))
  }
  
  if (nrow(dat) == 0L) {
    stop("No HFI observations for the coverage summary.")
  }
  
  # An animal-day must not belong to two different HFI classes.
  # Count each animal-day once, regardless of its number of hourly records.
  
  days <- dat |>
    dplyr::filter(
      as.character(season) %in% c("Summer", "Winter"),
      !is.na(population),
      nzchar(trimws(as.character(population))),
      !is.na(ID),
      nzchar(trimws(as.character(ID))),
      !is.na(date),
      as.character(HFI_class) %in% c("Low HFI", "High HFI")
    ) |>
    dplyr::transmute(
      season = as.character(season),
      population = as.character(population),
      ID = as.character(ID),
      date = date,
      HFI_class = as.character(HFI_class)
    ) |>
    dplyr::distinct()
  
  if (nrow(days) == 0L) {
    stop("No valid classified HFI animal-days for the coverage summary.")
  }
  
  class_counts <- days |>
    dplyr::count(season, population, ID, date, name = "n_classes")
  
  if (any(class_counts$n_classes != 1L)) {
    stop("HFI class is inconsistent within a retained animal-day.")
  }
  
  # Show both HFI classes even when one class has zero observed days.
  days |>
    dplyr::group_by(season, population, HFI_class) |>
    dplyr::summarise(
      n_animals = dplyr::n_distinct(ID),
      n_animal_days = dplyr::n(),
      .groups = "drop"
    ) |>
    tidyr::complete(
      tidyr::nesting(season, population),
      HFI_class = c("Low HFI", "High HFI"),
      fill = list(n_animals = 0L, n_animal_days = 0L)
    ) |>
    dplyr::mutate(
      HFI_class = factor(
        HFI_class, levels = c("Low HFI", "High HFI")
      )
    ) |>
    dplyr::arrange(season, population, HFI_class)
}

# 3. Pooled descriptive association: HFI and winter feeding ---------------------

# investigates whether supplementary winter feeding and HFI are associated
# Use one animal-day per population/ID/date from the shared model_input, before
# response-specific filtering. 
# Report Cramer's V separately for each season.
pooled_hfi_feeding_association <- function(model_input) {
  
  required <- c(
    "population", "ID", "date", "season", "winter_feeding", "HFI_class"
  )
  missing <- setdiff(required, names(model_input))
  
  if (length(missing) > 0L) {
    stop("Missing pooled-association columns: ", paste(missing, collapse = ", "))
  }
  
  if (nrow(model_input) == 0L) {
    stop("No data for the pooled HFI-feeding association.")
  }
  
  # Keep only animal-days that have an unambiguous value for each category.
  # An incomplete or contradictory day is not assigned to an arbitrary group.
  
  unique_value_or_na <- function(x) {
    values <- unique(as.character(x))
    if (length(values) != 1L || is.na(values)) {
      return(NA_character_)
    }
    values
  }
  
  days <- model_input |>
    dplyr::filter(
      !is.na(population),
      nzchar(trimws(as.character(population))),
      !is.na(ID),
      nzchar(trimws(as.character(ID))),
      !is.na(date)
    ) |>
    dplyr::group_by(population, ID, date) |>
    dplyr::summarise(
      season = unique_value_or_na(season),
      winter_feeding = unique_value_or_na(winter_feeding),
      HFI_class = unique_value_or_na(HFI_class),
      .groups = "drop"
    ) |>
    dplyr::filter(
      season %in% c("Summer", "Winter"),
      winter_feeding %in% c("no", "yes"),
      HFI_class %in% c("Low HFI", "High HFI")
    )
  
  # Calculate the original 2-by-2 contingency table and Cramer's V.
  
  dplyr::bind_rows(lapply(c("Summer", "Winter"), function(season_name) {
    
    d <- days[days$season == season_name, , drop = FALSE]
    
    tab <- table(
      factor(d$winter_feeding, levels = c("no", "yes")),
      factor(d$HFI_class, levels = c("Low HFI", "High HFI"))
    )
    
    n <- sum(tab)
    estimable <- n > 0L &&
      all(rowSums(tab) > 0L) && all(colSums(tab) > 0L)
    
    v <- if (estimable) {
      expected <- outer(rowSums(tab), colSums(tab)) / n
      sqrt(sum((tab - expected)^2 / expected) / n)
    } else {
      NA_real_
    }
    
    tibble::tibble(
      season = season_name,
      n_animal_days = n,
      n_animals = dplyr::n_distinct(d$population, d$ID),
      n_populations = dplyr::n_distinct(d$population),
      unfed_low = unname(tab[1L, 1L]),
      unfed_high = unname(tab[1L, 2L]),
      fed_low = unname(tab[2L, 1L]),
      fed_high = unname(tab[2L, 2L]),
      cramers_v = v,
      status = if (estimable) {
        "Descriptive pooled association"
      } else {
        "Insufficient marginal variation"
      }
    )
  }))
}
