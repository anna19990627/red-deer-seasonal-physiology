# =============================================================================
# SEASONAL OBSERVATIONS FOR SUPPLEMENTARY FIGURES
# =============================================================================
# Prepare model-adjusted daily observations for standardised annual curves.
# These summaries are for visualisation only.

# Calculate the background points for the seasonal supplementary figures
prepare_seasonal_plot_observations <- function(
    dat, model, annual,
    focal = c("feeding_all", "sex_all")
) {
  focal <- match.arg(focal)
  
  # Use means for Gaussian models and medians for scaled Student-t models.
  aggregate_obs <- if (model$family$family == "gaussian") {
    mean
  } else {
    stats::median
  }
  
  # Extract the standardised predictions for the selected comparison.
  curves <- annual$curves |>
    dplyr::filter(.data$focal == .env$focal) |>
    dplyr::select(doy, group, standardised_fit = fit) |>
    dplyr::mutate(group = as.character(group))
  
  # Predict each observation, including its individual random effect.
  dat$conditional_fit <- stats::predict(
    model, newdata = dat, type = "response", discrete = FALSE
  )
  
  # Adjust observations for non-focal model effects while retaining
  # their deviations from the fitted model.
  observed <- dat |>
    dplyr::mutate(
      group = if (focal == "sex_all") {
        dplyr::if_else(sex == "f", "Female", "Male")
      } else {
        dplyr::if_else(winter_feeding == "yes", "Fed", "Unfed")
      }
    ) |>
    dplyr::left_join(curves, by = c("doy", "group")) |>
    dplyr::mutate(adjusted = y - conditional_fit + standardised_fit) |>
    dplyr::group_by(doy, group) |>
    dplyr::summarise(
      y_obs = aggregate_obs(adjusted),
      n_records = dplyr::n(),
      n_animals = dplyr::n_distinct(population, ID),
      n_populations = dplyr::n_distinct(population),
      .groups = "drop"
    )
  
  stopifnot(nrow(observed) > 0L, all(is.finite(observed$y_obs)))
  observed
}
