# =============================================================================
# TEMPORAL MODEL VALIDATION
# =============================================================================
# Input: final model, matched no-AR model and the corresponding hourly dataset.
# Returns numeric diagnostics; no files are written here.
# Functions only: sourcing this file does not run analyses.

# 1. Fit statistics, basis checks, concurvity and residual diagnostics ----

validate_model <- function(model, model_noAR, dat,
                           response, prepare_ar) {

  dat <- prepare_ar(dat)

  # Model fit
  s <- summary(model)
  fitted_values <- as.numeric(fitted(model))
  residual_values <- as.numeric(residuals(model, type = "response"))

  fit_stats <- tibble::tibble(
    response = response,
    n = nobs(model),
    adjusted_R2 = s$r.sq,
    deviance_explained = s$dev.expl,
    predicted_min = min(fitted_values),
    predicted_max = max(fitted_values),
    percent_outside_0_100 = if (response == "activity") {
      100 * mean(fitted_values < 0 | fitted_values > 100)
    } else {
      NA_real_
    }
  )

  # Basis dimensions and concurvity
  basis_check <- mgcv::k.check(model)
  concurvity_check <- mgcv::concurvity(model, full = TRUE)

  # AR(1) residual comparison
  if (is.null(model$std.rsd)) {
    stop("AR(1)-adjusted residuals unavailable.")
  }

  residual_data <- dat |>
    dplyr::mutate(
      before = as.numeric(
        residuals(model_noAR, type = "pearson")
      ),
      after = as.numeric(model$std.rsd)
    ) |>
    dplyr::group_by(population, ID) |>
    dplyr::mutate(
      before_lag = dplyr::lag(before),
      after_lag = dplyr::lag(after)
    ) |>
    dplyr::ungroup() |>
    dplyr::filter(!AR_start)

  acf_summary <- tibble::tibble(
    model = c("Without AR(1)", "With AR(1)"),
    lag1_correlation = c(
      cor(residual_data$before, residual_data$before_lag,
          use = "complete.obs"),
      cor(residual_data$after, residual_data$after_lag,
          use = "complete.obs")
    ),
    n_pairs = c(
      sum(complete.cases(
        residual_data$before, residual_data$before_lag
      )),
      sum(complete.cases(
        residual_data$after, residual_data$after_lag
      ))
    )
  )

  # Residual variance across the fitted-value range
  residual_spread <- tibble::tibble(
    fitted = fitted_values,
    residual = residual_values
  ) |>
    dplyr::mutate(bin = dplyr::ntile(fitted, 10)) |>
    dplyr::group_by(bin) |>
    dplyr::summarise(
      mean_fitted = mean(fitted),
      residual_sd = sd(residual),
      .groups = "drop"
    )

  list(
    fit = fit_stats,
    basis = basis_check,
    concurvity = concurvity_check,
    acf = acf_summary,
    residual_spread = residual_spread
  )
}

# 2. Temporal validation: hourly data --------------------------

validate_temporal_model <- function(model, model_noAR, dat,
                                    response) {
  
  validate_model(
    model, model_noAR, dat, response,
    prepare_ar = prepare_temporal_ar
  )
}


# 3. Seasonal validation: daily data ---------------------------

validate_seasonal_model <- function(model, model_noAR, dat,
                                    response) {
  
  validate_model(
    model, model_noAR, dat, response,
    prepare_ar = prepare_seasonal_ar
  )
}