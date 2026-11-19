# =============================================================================
# HFI MODEL SELECTION AND FINAL FITTING
# =============================================================================
# Input: hourly HR, TB or activity records prepared by make_hfi_data().
# Compare M0-M2 using ML/AIC, then refit the selected structure with fREML/AR(1).
# M2 uses a reference diel smooth plus an ordered-factor High-HFI deviation.

# 1. Prepare model data --------------------------------------------------------
# Select one response/season and create the factors used by the GAMMs.

prepare_hfi_model_data <- function(dat, response, season) {
  
  # Check the requested response/season and required model columns.
  
  if (length(response) != 1 ||
      !response %in% c("HR", "TB", "activity") ||
      length(season) != 1 ||
      !season %in% c("Summer", "Winter")) {
    stop("Unknown HFI response or season.")
  }
  
  required <- c(
    "response", "season", "y", "w", "Hour", "season_day",
    "datetime", "date", "population", "ID", "sex", "HFI_class"
  )
  missing <- setdiff(required, names(dat))
  
  if (length(missing) > 0) {
    stop("Missing HFI model columns: ", paste(missing, collapse = ", "))
  }
  
  dat <- dat[
    !is.na(dat$response) & !is.na(dat$season) &
      as.character(dat$response) == response &
      as.character(dat$season) == season,
    , drop = FALSE
  ]
  
  if (nrow(dat) == 0 || anyNA(dat[required])) {
    stop("No complete HFI observations for the requested response and season.")
  }
  
  if (any(!is.finite(dat$y)) ||
      any(!is.finite(dat$w)) ||
      any(dat$w <= 0)) {
    stop("Invalid HFI response values or model weights.")
  }
  
  if (any(!is.finite(dat$Hour)) ||
      any(dat$Hour < 0 | dat$Hour >= 24) ||
      any(!is.finite(dat$season_day))) {
    stop("Invalid HFI time variables.")
  }
  
  # Low HFI and female are the reference levels for fixed effects.
  # An ordered factor activates only the High-HFI deviation smooth in M2.
  
  dat$population <- factor(dat$population)
  dat$ID <- factor(dat$ID)
  dat$sex <- factor(as.character(dat$sex), levels = c("f", "m"))
  dat$HFI_class <- factor(
    as.character(dat$HFI_class), levels = c("Low HFI", "High HFI")
  )
  dat$HFI_by <- ordered(
    as.character(dat$HFI_class), levels = c("Low HFI", "High HFI")
  )
  
  if (anyNA(dat[c("sex", "HFI_class", "HFI_by")]) ||
      nlevels(droplevels(dat$sex)) != 2 ||
      nlevels(droplevels(dat$HFI_class)) != 2) {
    stop("Both sexes and both HFI classes are needed for the HFI comparisons.")
  }
  
  # Sort the observations and mark the AR(1) sequence starts.
  
  prepare_hfi_ar(dat)
}

# 2. Candidate model selection ------------------------------------------------
# M0: time and sex only; M1: additional average HFI difference;
# M2: additional HFI-related deviation from the baseline diel rhythm.

fit_hfi_selection <- function(dat, k = 6) {
  
  # Every candidate must use the same response, season and observations.
  
  required <- c("response", "season")
  if (!all(required %in% names(dat)) || nrow(dat) == 0) {
    stop("HFI model selection needs a nonempty response/season dataset.")
  }
  
  response <- unique(as.character(dat$response))
  season <- unique(as.character(dat$season))
  
  if (length(response) != 1 || length(season) != 1) {
    stop("Fit HFI candidates separately by response and season.")
  }
  
  if (length(k) != 1 || !is.finite(k) ||
      k < 4 || k != floor(k)) {
    stop("Selection k must be an integer >= 4.")
  }
  
  dat <- prepare_hfi_model_data(dat, response, season)

  # Use the same initial dimensions in all candidates (no AR(1) during ML).
  # Hour is cyclic at midnight; season_day is not cyclic within a season.

  k_hour <- k
  k_hfi <- k
  k_season <- k
  k_interact <- c(k, k)
  
  models <- setNames(
    lapply(paste0("M", 0:2), function(id) {
      
      model_formula <- make_hfi_formula(
        model_id = id,
        k_hour = k_hour,
        k_hfi = k_hfi,
        k_season = k_season,
        k_interact = k_interact
      )
      environment(model_formula) <- environment()
      
      mgcv::bam(
        formula = model_formula,
        data = dat,
        weights = w,
        family = stats::gaussian(),
        knots = list(Hour = c(0, 24)),
        method = "ML"
      )
    }),
    paste0("M", 0:2)
  )
  
  labels <- c(
    M0 = "Sex-adjusted baseline: no HFI effect",
    M1 = "Sex-adjusted mean HFI effect",
    M2 = "Sex-adjusted mean and diel-shape HFI effects"
  )
  
  # Rank by AIC and compare the two nested additions.
  
  selection <- rank_gam_candidates(models, labels, "reduction_vs_M0")
  
  comparisons <- dplyr::bind_rows(
    compare_gam_candidates(models, "M0", "M1", "Add mean HFI effect"),
    compare_gam_candidates(models, "M1", "M2", "Add HFI diel deviation")
  )
  
  best_model_name <- selection$model[1]
  
  return(list(
    selection = selection,
    comparisons = comparisons,
    concurvity = mgcv::concurvity(models[[best_model_name]], full = TRUE),
    best_model_name = best_model_name,
    best_model = models[[best_model_name]]
  ))
}

# 3. Selected-model formula ----------------------------------------------------
# Build the selected structure with response/season-specific final dimensions.

make_hfi_formula <- function(model_id, k_hour, k_hfi, k_season,
                             k_interact = c(k_hour, k_season)) {
  
  formulas <- list(
    
    # M0: shared diel and within-season patterns, adjusted for sex.
    M0 = y ~
      sex +
      s(Hour, bs = "cc", k = k_hour) +
      s(season_day, bs = "cr", k = k_season) +
      ti(Hour, season_day, bs = c("cc", "cr"), k = k_interact) +
      s(population, bs = "re") +
      s(ID, bs = "re"),
    
    # M1: M0 + constant High-minus-Low HFI difference.
    M1 = y ~
      sex + HFI_class +
      s(Hour, bs = "cc", k = k_hour) +
      s(season_day, bs = "cr", k = k_season) +
      ti(Hour, season_day, bs = c("cc", "cr"), k = k_interact) +
      s(population, bs = "re") +
      s(ID, bs = "re"),
    
    # M2: M1 + High-HFI deviation from the Low-HFI reference diel curve.
    # HFI_by is ordered, so its first level (Low HFI) has no by-smooth.
    M2 = y ~
      sex + HFI_class +
      s(Hour, bs = "cc", k = k_hour) +
      s(Hour, by = HFI_by, bs = "cc", k = k_hfi) +
      s(season_day, bs = "cr", k = k_season) +
      ti(Hour, season_day, bs = c("cc", "cr"), k = k_interact) +
      s(population, bs = "re") +
      s(ID, bs = "re")
  )
  
  if (length(model_id) != 1 || !model_id %in% names(formulas)) {
    stop("Unknown HFI model: ", model_id)
  }
  
  formulas[[model_id]]
}

# 4. AR(1) sequence preparation ------------------------------------------------
# Match the temporal analysis: start a sequence for each ID, after gaps longer
# than three hours, or after duplicated/out-of-order timestamps.

prepare_hfi_ar <- function(dat) {
  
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

# 5. Final model fitting -------------------------------------------------------
# Pass the final k values and rho explicitly from pipeline/04_hfi.R.
# A companion fit with rho = 0 is used for residual diagnostics.

fit_hfi_final <- function(
    dat, model_id,
    k_hour = 12,
    k_hfi = k_hour,
    k_season = 8,
    k_interact = c(k_hour, k_season),
    rho_value = 0.6
) {

  # Confirm the single response/season and the selected model structure.

  if (!all(c("response", "season") %in% names(dat)) || nrow(dat) == 0) {
    stop("Final HFI fitting needs a nonempty response/season dataset.")
  }
  
  response <- unique(as.character(dat$response))
  season <- unique(as.character(dat$season))
  
  if (length(response) != 1 || length(season) != 1) {
    stop("Fit final HFI models separately by response and season.")
  }
  
  k_values <- c(k_hour, k_hfi, k_season, k_interact)
  
  if (length(k_interact) != 2 ||
      length(k_values) != 5 ||
      any(!is.finite(k_values)) ||
      any(k_values != floor(k_values)) ||
      k_hour < 4 || k_hfi < 4 || k_season < 3 ||
      k_interact[1] < 4 || k_interact[2] < 3) {
    stop("Invalid HFI basis dimensions.")
  }
  
  if (length(rho_value) != 1 ||
      !is.finite(rho_value) ||
      abs(rho_value) >= 1) {
    stop("Invalid AR(1) correlation parameter.")
  }
  
  dat <- prepare_hfi_model_data(dat, response, season)

  # Build the selected model using the same ML candidate structure.

  formula_final <- make_hfi_formula(
    model_id = model_id,
    k_hour = k_hour,
    k_hfi = k_hfi,
    k_season = k_season,
    k_interact = k_interact
  )
  environment(formula_final) <- environment()
  
  # Fit the model; discrete = TRUE speeds up large hourly datasets.
  
  m_final <- mgcv::bam(
    formula = formula_final,
    data = dat,
    weights = w,
    family = stats::gaussian(),
    knots = list(Hour = c(0, 24)),
    method = "fREML",
    discrete = TRUE,
    rho = rho_value,
    AR.start = dat$AR_start
  )

  attr(m_final, "hfi_settings") <- list(
    response = response,
    season = season,
    k_hour = k_hour,
    k_hfi = k_hfi,
    k_season = k_season,
    k_interact = k_interact,
    rho = rho_value,
    family = "Gaussian identity",
    specification_status = "k/rho from targets; M2 uses an ordered HFI deviation"
  )
  attr(m_final, "selected_model_id") <- model_id
  
  # Retain row identities for validation and residual-alignment checks.
  
  return(stamp_model_rows(m_final, dat))
}

# 6. Model validation ----------------------------------------------------------
# Reuse the shared diagnostics and add descriptive residuals by population,
# HFI class and clock hour. 

validate_hfi_model <- function(model, model_noAR, dat, response) {
  
  validation <- validate_model(
    model, model_noAR, dat, response, prepare_hfi_ar
  )
  
  sorted <- prepare_hfi_ar(dat)
  residual <- as.numeric(stats::residuals(model, type = "response"))
  
  if (length(residual) != nrow(sorted)) {
    stop("HFI residuals do not align with the model-data rows.")
  }
  
  validation$population_diel_residuals <- sorted |>
    dplyr::mutate(residual = residual) |>
    dplyr::group_by(population, HFI_class, Hour) |>
    dplyr::summarise(
      mean_residual = mean(residual),
      median_residual = stats::median(residual),
      n_records = dplyr::n(),
      n_animals = dplyr::n_distinct(ID),
      .groups = "drop"
    )
  
  validation$settings <- attr(model, "hfi_settings")
  validation$selected_model_id <- attr(model, "selected_model_id")
  
  return(validation)
}
