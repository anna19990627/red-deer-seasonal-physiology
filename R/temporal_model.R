# =============================================================================
# TEMPORAL MODEL SELECTION AND FINAL FITTING
# =============================================================================
# Input: hourly HR or TB records prepared by make_model_data().
# Compare M0-M4 using ML/AIC, then refit the selected structure with fREML and AR(1).
# Final basis sizes and rho values are specified in pipeline/02_temporal.R.
# Functions only: sourcing this file does not run analyses.

# 1. Candidate model selection -------------------------------------------------

fit_temporal_selection <- function(dat, k = 6) {
  
  # Stop early if essential measurements or model variables are invalid.
  
  required <- c("y", "doy", "Hour", "population", "ID", "w")
  
  if (!all(required %in% names(dat))) {
    stop("Required model columns are missing.")
  }
  
  if (nrow(dat) == 0 || anyNA(dat[required])) {
    stop("Empty data or missing values in model columns.")
  }
  
  if (any(!is.finite(dat$y)) ||
      any(!is.finite(dat$w)) ||
      any(dat$w <= 0)) {
    stop("Invalid response values or model weights.")
  }
  
  if (any(!dat$doy %in% 1:365) ||
      any(dat$Hour < 0 | dat$Hour >= 24)) {
    stop("Invalid DOY or Hour values.")
  }
  
  dat$population <- factor(dat$population)
  dat$ID <- factor(dat$ID)
  
  # M0: random intercepts only; M1: annual cycle; M2: diel cycle;
  # M3: both cycles; M4: both cycles with a seasonal diel interaction.
  
  formulas <- list(
    
    M0 = y ~
      s(population, bs = "re") +
      s(ID, bs = "re"),
    
    M1 = y ~
      s(doy, bs = "cc", k = k) +
      s(population, bs = "re") +
      s(ID, bs = "re"),
    
    M2 = y ~
      s(Hour, bs = "cc", k = k) +
      s(population, bs = "re") +
      s(ID, bs = "re"),
    
    M3 = y ~
      s(doy, bs = "cc", k = k) +
      s(Hour, bs = "cc", k = k) +
      s(population, bs = "re") +
      s(ID, bs = "re"),
    
    M4 = y ~
      s(doy, bs = "cc", k = k) +
      s(Hour, bs = "cc", k = k) +
      ti(Hour, doy, bs = c("cc", "cc"), k = c(k, k)) +
      s(population, bs = "re") +
      s(ID, bs = "re")
  )
  
  labels <- c(
    M0 = "Random effects only",
    M1 = "Day of year",
    M2 = "Hour of day",
    M3 = "Day of year + hour of day",
    M4 = "Day of year + hour of day + interaction"
  )
  
  # Fit all candidates on the same observations with initial k = 6.
  # Cyclic smooths join at midnight and at the turn of the year.
  
  knots_list <- list(
    doy = c(0.5, 365.5),
    Hour = c(0, 24)
  )
  
  models <- lapply(formulas, function(f) {
    
    mgcv::bam(
      formula = f,
      data = dat,
      weights = dat$w,
      family = gaussian(),
      knots = knots_list,
      method = "ML"
    )
    
  })
  
  # Rank the models by AIC (smallest value is preferred).
  
  selection <- rank_gam_candidates(models, labels, "reduction_vs_RE_only")
  
  # Compare selected nested additions as a complement to the AIC ranking.
  
  compare_models <- function(smaller, larger, label) {
    compare_gam_candidates(models, smaller, larger, label)
  }
  
  comparisons <- dplyr::bind_rows(
    compare_models("M0", "M1", "Add annual rhythm"),
    compare_models("M0", "M2", "Add diel rhythm"),
    compare_models("M3", "M4", "Add temporal interaction")
  )
  
  # Keep the winner and the comparison tables for downstream targets.
  best_model_name <- selection$model[1]
  
  return(list(
    selection = selection,
    comparisons = comparisons,
    concurvity = mgcv::concurvity(models[[best_model_name]],full = TRUE),
    best_model_name = best_model_name,
    best_model = models[[best_model_name]]
  ))
}

# 2. Selected-model formula ----------------------------------------------------
# Build the winning formula with its response-specific final basis dimensions.

make_temporal_formula <- function(model_id, k_doy, k_hour,
                                  k_interact) {
  
  formulas <- list(
    M0 = y ~
      s(population, bs = "re") +
      s(ID, bs = "re"),
    
    M1 = y ~
      s(doy, bs = "cc", k = k_doy) +
      s(population, bs = "re") +
      s(ID, bs = "re"),
    
    M2 = y ~
      s(Hour, bs = "cc", k = k_hour) +
      s(population, bs = "re") +
      s(ID, bs = "re"),
    
    M3 = y ~
      s(doy, bs = "cc", k = k_doy) +
      s(Hour, bs = "cc", k = k_hour) +
      s(population, bs = "re") +
      s(ID, bs = "re"),
    
    M4 = y ~
      s(doy, bs = "cc", k = k_doy) +
      s(Hour, bs = "cc", k = k_hour) +
      ti(Hour, doy, bs = c("cc", "cc"), k = k_interact) +
      s(population, bs = "re") +
      s(ID, bs = "re")
  )
  
  if (!model_id %in% names(formulas)) {
    stop("Unknown temporal model: ", model_id)
  }
  
  formulas[[model_id]]
}

# 3. AR(1) sequence preparation ------------------------------------------------
# Start a new sequence for each animal and after gaps longer than three hours.

prepare_temporal_ar <- function(dat) {
  
  dat |>
    dplyr::arrange(ID, datetime) |>
    dplyr::group_by(ID) |>
    dplyr::mutate(
      dt_hours = as.numeric(
        difftime(datetime, dplyr::lag(datetime), units = "hours")
      ),
      AR_start = is.na(dt_hours) | dt_hours > 3 | dt_hours <= 0
    ) |>
    dplyr::ungroup()
}

# 4. Final model fitting -------------------------------------------------------
# The pipeline also fits a matching model with rho = 0 for diagnostics.

fit_temporal_final <- function(dat, model_id,
                               k_doy = 12,
                               k_hour = 8,
                               k_interact = c(k_hour, k_doy),
                               rho_value = 0.6) {
  
  # Confirm that all required variables and fitting settings are valid.
  required <- c(
    "y", "doy", "Hour", "population",
    "ID", "datetime", "w"
  )
  
  if (!all(required %in% names(dat)) ||
      anyNA(dat[required])) {
    stop("Missing or invalid model columns.")
  }
  
  if (any(!is.finite(dat$y)) ||
      any(!is.finite(dat$w)) ||
      any(dat$w <= 0)) {
    stop("Invalid response or weights.")
  }
  
  if (any(!dat$doy %in% 1:365) ||
      any(dat$Hour < 0 | dat$Hour >= 24)) {
    stop("Invalid time variables.")
  }
  
  if (length(k_interact) != 2 ||
      length(rho_value) != 1 ||
      !is.finite(rho_value) ||
      abs(rho_value) >= 1) {
    stop("Invalid k_interact or rho_value.")
  }
  
  # The record order must match the sequence used by AR(1).
  dat$population <- factor(dat$population)
  dat$ID <- factor(dat$ID)
  
  dat <- prepare_temporal_ar(dat)
  
  # Reuse the selected structure, now with its final basis dimensions.
  formula_final <- make_temporal_formula(
    model_id, k_doy, k_hour, k_interact
  )
  
  environment(formula_final) <- environment()
  
  # Fit the GAMM; discrete = TRUE speeds up fitting large hourly datasets.
  m_final <- mgcv::bam(
    formula = formula_final,
    data = dat,
    weights = w,
    family = gaussian(),
    knots = list(
      doy = c(0.5, 365.5),
      Hour = c(0, 24)
    ),
    method = "fREML",
    discrete = TRUE,
    rho = rho_value,
    AR.start = dat$AR_start
  )
  
  # Retain row identities so residual diagnostics can check alignment.
  return(stamp_model_rows(m_final, dat))
}
