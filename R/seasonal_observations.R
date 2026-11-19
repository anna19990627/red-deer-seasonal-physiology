# =============================================================================
# SEASONAL OBSERVATIONS FOR SUPPLEMENTARY FIGURES
# =============================================================================
# Input: daily HR, TB or activity data prepared for the seasonal GAMMs.
# Summarise actual animal-day measurements as descriptive background points.
# No model is fitted, no random effects are subtracted, and no equal-population,
# equal-sex or equal-feeding weighting is imposed on the observations.
# These observed means differ from the standardised GAMM prediction estimand.
# Functions only: sourcing this file does not run analyses.

# 1. Daily descriptive observations -------------------------------------------
# Pool the available animal-day records by day of year and comparison group.
# A single animal-day contributes one record as prepared by make_model_data().

summarise_seasonal_observations <- function(
    dat,
    focal = c("feeding_all", "feeding_raetikon", "sex_all"),
    reference_population = "raetikon"
) {
  
  focal <- match.arg(focal)
  
  # Require the variables used to define the plotted groups and summarise days.
  required <- c("doy", "y", "population", "ID", "sex", "winter_feeding")
  missing <- setdiff(required, names(dat))
  
  if (length(missing) > 0L) {
    stop("Missing seasonal observation columns: ", paste(missing, collapse = ", "))
  }
  
  if (nrow(dat) == 0L || !is.numeric(dat$y) || !is.numeric(dat$doy)) {
    stop("Expected nonempty seasonal data with numeric y and doy.")
  }
  
  # Use the model-eligible sex/feeding labels, without changing their weights.
  d <- dat |>
    dplyr::filter(
      is.finite(y),
      doy %in% 1:365,
      !is.na(ID),
      !is.na(population),
      as.character(sex) %in% c("f", "m"),
      as.character(winter_feeding) %in% c("no", "yes")
    )
  
  # A Rätikon-only model curve must not be paired with observations from
  # other populations. Use the reference stored with the prediction result.
  if (focal == "feeding_raetikon") {
    if (length(reference_population) != 1L ||
        is.na(reference_population) || !nzchar(reference_population)) {
      stop("Provide a valid reference_population for the Rätikon comparison.")
    }
    
    d <- d |>
      dplyr::filter(as.character(population) == reference_population)
  }
  
  if (nrow(d) == 0L) {
    stop("No valid observations for focal = ", focal)
  }
  
  # A simple mean of observed animal-day medians for each date and group.
  # This is deliberately descriptive, not equal-population standardisation.
  d <- d |>
    dplyr::mutate(
      group = if (focal == "sex_all") {
        factor(
          as.character(sex),
          levels = c("f", "m"),
          labels = c("Female", "Male")
        )
      } else {
        factor(
          as.character(winter_feeding),
          levels = c("no", "yes"),
          labels = c("Unfed", "Fed")
        )
      }
    )
  
  expected_groups <- if (focal == "sex_all") {
    c("Female", "Male")
  } else {
    c("Unfed", "Fed")
  }
  
  if (!all(expected_groups %in% unique(as.character(d$group)))) {
    stop("Both comparison groups need observed animal-days for focal = ", focal)
  }
  
  d |>
    dplyr::group_by(doy, group) |>
    dplyr::summarise(
      y_obs = mean(y),
      n_records = dplyr::n(),
      n_animals = dplyr::n_distinct(population, ID),
      n_populations = dplyr::n_distinct(population),
      .groups = "drop"
    ) |>
    dplyr::arrange(group, doy)
}
