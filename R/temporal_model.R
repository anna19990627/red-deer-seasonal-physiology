# =============================================================================
# TEMPORAL MODEL SELECTION AND FINAL FITTING
# =============================================================================
# Input: hourly HR or TB records prepared by make_model_data().
# Compare M0-M4 using ML/AIC, then refit the selected structure with fREML and AR(1).
# Final basis sizes and rho values are specified in pipeline/02_temporal.R.
# Functions only: sourcing this file does not run analyses.

# 1. Model formulas ----------------------------------------------------

make_temporal_formula <- function(model_id, k_doy, k_hour,
                                  k_interact) {
  
  formulas <- list(
    
    # random intercept only
    M0 = y ~
      s(population, bs = "re") +
      s(ID, bs = "re"),
    
    # seasonal smooth
    M1 = y ~
      s(doy, bs = "cc", k = k_doy) +
      s(population, bs = "re") +
      s(ID, bs = "re"),
    
    # diel smooth
    M2 = y ~
      s(Hour, bs = "cc", k = k_hour) +
      s(population, bs = "re") +
      s(ID, bs = "re"),
    
    # diel + seasonal
    M3 = y ~
      s(doy, bs = "cc", k = k_doy) +
      s(Hour, bs = "cc", k = k_hour) +
      s(population, bs = "re") +
      s(ID, bs = "re"),
    
    # diel, seasonal and interaction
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

# 2. Candidate model selection -------------------------------------------------

fit_temporal_selection <- function(dat, k = 6) {
  
  # Check that the data contain all required and valid model variables.
  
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
  
  labels <- c(
    M0 = "Random effects only",
    M1 = "Day of year",
    M2 = "Hour of day",
    M3 = "Day of year + hour of day",
    M4 = "Day of year + hour of day + interaction"
  )
  
  # Cyclic smooths join at midnight and at the turn of the year.
  knots_list <- list(
    doy = c(0.5, 365.5),
    Hour = c(0, 24)
  )
  
  # Use the same initial basis dimensions for all candidate models.
  k_doy <- k
  k_hour <- k
  k_interact <- c(k, k)
  
  # Fit all candidate models using maximum likelihood.
  models <- setNames(
    lapply(names(labels), function(id) {
      
      f <- make_temporal_formula(
        model_id = id,
        k_doy = k_doy,
        k_hour = k_hour,
        k_interact = k_interact
      )
      
      environment(f) <- environment()
      
      mgcv::bam(
        formula = f,
        data = dat,
        weights = dat$w,
        family = gaussian(),
        knots = knots_list,
        method = "ML"
      )
    }),
    names(labels)
  )
  
  # Rank candidate models by AIC.
  selection <- rank_gam_candidates(models, labels)
  
  # Return the selected model and model comparison results.
  best_model_name <- selection$model[1]
  
  return(list(
    selection = selection,
    concurvity = mgcv::concurvity(models[[best_model_name]],full = TRUE),
    best_model_name = best_model_name,
    best_model = models[[best_model_name]]
  ))
}

# 3. Final model fitting -------------------------------------------------------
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
  
  dat <- prepare_hourly_ar(dat)
  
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
