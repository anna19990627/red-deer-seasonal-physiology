# =============================================================================
# TEMPORAL MODEL SELECTION AND FINAL FITTING
# =============================================================================
# The response is always dat$y and the analysis weight is dat$w.
# ML candidate selection and fREML final fitting remain separate pipeline steps.
# No formulas, basis dimensions, weights, or AR settings have been changed.
# Functions only: sourcing this file does not run analyses.

# 1. Candidate models M0-M4: ML, no AR(1) --------------------------

fit_temporal_selection <- function(dat, k = 6) {

  # 1. Check the input data ------------------------------------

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


  # 2. Define the five candidate models -----------------------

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


  # 3. Fit all models ------------------------------------------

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


  # 4. Model selection table -----------------------------------

  base_deviance <- deviance(models$M0)

  selection <- tibble::tibble(
    model = names(models),
    structure = unname(labels[names(models)]),
    n = purrr::map_dbl(models, nobs),
    df = purrr::map_dbl(
      models, ~ as.numeric(attr(logLik(.x), "df"))
    ),
    AIC = purrr::map_dbl(models, AIC),
    residual_deviance = purrr::map_dbl(models, deviance)
  ) %>%
    dplyr::mutate(
      delta_AIC = AIC - min(AIC),

      Akaike_weight =
        exp(-0.5 * delta_AIC) /
        sum(exp(-0.5 * delta_AIC)),

      reduction_vs_RE_only =
        100 * (base_deviance - residual_deviance) /
        base_deviance
    ) %>%
    dplyr::arrange(AIC)


  # 5. Targeted model comparisons ------------------------------

  compare_models <- function(smaller, larger, label) {

    a <- anova(
      models[[smaller]],
      models[[larger]],
      test = "Chisq"
    )

    tibble::tibble(
      comparison = label,
      df_added = a$Df[2],
      deviance_reduction = a$Deviance[2],
      p_value = a$`Pr(>Chi)`[2]
    )
  }

  comparisons <- dplyr::bind_rows(
    compare_models("M0", "M1", "Add annual rhythm"),
    compare_models("M0", "M2", "Add diel rhythm"),
    compare_models("M3", "M4", "Add temporal interaction")
  )


  # 6. Return results ------------------------------------------

  # Identify the model with the lowest AIC
  best_model_name <- selection$model[1]

  return(list(
    selection = selection,
    comparisons = comparisons,
    concurvity = mgcv::concurvity(models[[best_model_name]],full = TRUE),
    best_model_name = best_model_name,
    best_model = models[[best_model_name]]
  ))
}


# 2. Explicit formula for the selected model structure -------------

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


# 3. Sort hourly data and mark AR(1) sequence starts ---------------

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


# 4. Fit the selected structure with chosen k and rho --------------

fit_temporal_final <- function(dat, model_id,
                               k_doy = 12,
                               k_hour = 8,
                               k_interact = c(k_hour, k_doy),
                               rho_value = 0.6) {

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

  dat$population <- factor(dat$population)
  dat$ID <- factor(dat$ID)

  dat <- prepare_temporal_ar(dat)

  formula_final <- make_temporal_formula(
    model_id, k_doy, k_hour, k_interact
  )

  # Ensure the formula can access the fitting function's variables
  environment(formula_final) <- environment()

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

  return(m_final)
}
