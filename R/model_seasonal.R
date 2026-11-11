# =============================================================================
# seasonal MODEL SELECTION AND FINAL FITTING
# =============================================================================
# The response is always dat$y and the analysis weight is dat$w.
# ML candidate selection and fREML final fitting remain separate pipeline steps.
# M2 response/feeding typo fixed; cyclic knot boundaries match selection.
# Functions only: sourcing this file does not run analyses.

# 1. Candidate models M0-M7: ML, no AR(1) --------------------------

fit_seasonal_selection <- function(dat, k = 6) {
  
  # 1. Check the input data ------------------------------------
  
  required <- c("y", "doy", "population", "ID", "w")
  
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
  
  dat$population <- factor(dat$population)
  dat$ID <- factor(dat$ID)
  
  
  # 2. Define the eight candidate models -----------------------
  
  formulas <- list(
    
    # M0: Baseline seasonal and diel patterns
    M0 = y ~
      s(doy, bs = "cc", k = k) +
      s(ID, bs = "re"),
    
    # M1: Baseline + mean feeding difference
    M1 = y ~
      winter_feeding +
      s(doy, bs = "cc", k = k) +
      s(ID, bs = "re"),
    
    # M2: Feeding-specific annual deviation
    M2 = y ~
      winter_feeding +
      s(doy, bs = "cc", k = k) +
      s(doy, by = feeding_by, bs = "cc", k = k) +
      s(ID, bs = "re"),
    
    # M3: Baseline + mean sex difference
    M3 = y ~
      sex +
      s(doy, bs = "cc", k = k) +
      s(ID, bs = "re"),
    
    # M4: sex-specific annual deviation
    M4 = y ~
      sex +
      s(doy, bs = "cc", k = k) +
      s(doy, by = sex_by, bs = "cc", k = k) +
      s(ID, bs = "re"),
    
    # M5: M2 + sex-specific annual deviation
    M5 = y ~
      winter_feeding + sex +
      s(doy, bs = "cc", k = k) +
      s(doy, by = feeding_by, bs = "cc", k = k) +
      s(doy, by = sex_by, bs = "cc", k = k) +
      s(ID, bs = "re"),
    
    # M6: M2 + population-specific annual deviation
    M6 = y ~
      winter_feeding + population +
      s(doy, bs = "cc", k = k) +
      s(doy, by = feeding_by, bs = "cc", k = k) +
      s(doy, by = population_by, bs = "cc", k = k) +
      s(ID, bs = "re"),
    
    # M7: Full model - feeding, sex and population
    M7 = y ~
      winter_feeding + sex + population +
      s(doy, bs = "cc", k = k) +
      s(doy, by = feeding_by, bs = "cc", k = k) +
      s(doy, by = sex_by, bs = "cc", k = k) +
      s(doy, by = population_by, bs = "cc", k = k) +
      s(ID, bs = "re")
  )
  
  labels <- c(
    M0 = "Baseline seasonal model",
    M1 = "Feeding main effect",
    M2 = "Feeding-specific annual trajectory",
    M3 = "Sex main effect",
    M4 = "Sex-specific annual trajectory",
    M5 = "Feeding- and sex-specific annual trajectories",
    M6 = "Feeding- and population-specific annual trajectories",
    M7 = "Full model: feeding, sex and population annual trajectories"
  )
  
  
  # 3. Fit all models ------------------------------------------
  
  knots_list <- list(
    doy = c(0.5, 365.5))
  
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
      
      reduction_vs_M0 =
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
    compare_models("M0", "M1", "Feeding main effect"),
    compare_models("M1", "M2", "Feeding-specific annual trajectory"),
    
    compare_models("M0", "M3", "Sex main effect"),
    compare_models("M3", "M4", "Sex-specific annual trajectory"),
    
    compare_models("M2", "M5", "Sex effects added to feeding model"),
    compare_models("M4", "M5", "Feeding effects added to sex model"),
    
    compare_models("M2", "M6", "Population effects added to feeding model"),
    compare_models("M5", "M7", "Population effects added to feeding and sex model"),
    compare_models("M6", "M7", "Sex effects added to feeding and population model")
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

make_seasonal_formula <- function(model_id, k_doy, k_feeding, k_sex, k_pop) {
  
  formulas <- list(
    M0 = y ~
      s(doy, bs = "cc", k = k_doy) +
      s(ID, bs = "re"),
    M1 = y ~
      winter_feeding +
      s(doy, bs = "cc", k = k_doy) +
      s(ID, bs = "re"),
    M2 = y ~
      winter_feeding +
      s(doy, bs = "cc", k = k_doy) +
      s(doy, by = feeding_by, bs = "cc", k = k_feeding) +
      s(ID, bs = "re"),
    M3 = y ~
      sex +
      s(doy, bs = "cc", k = k_doy) +
      s(ID, bs = "re"),
    M4 = y ~
      sex +
      s(doy, bs = "cc", k = k_doy) +
      s(doy, by = sex_by, bs = "cc", k = k_sex) +
      s(ID, bs = "re"),
    M5 = y ~
      winter_feeding + sex +
      s(doy, bs = "cc", k = k_doy) +
      s(doy, by = feeding_by, bs = "cc", k = k_feeding) +
      s(doy, by = sex_by, bs = "cc", k = k_sex) +
      s(ID, bs = "re"),
    M6 = y ~
      winter_feeding + population +
      s(doy, bs = "cc", k = k_doy) +
      s(doy, by = feeding_by, bs = "cc", k = k_feeding) +
      s(doy, by = population_by, bs = "cc", k = k_pop) +
      s(ID, bs = "re"),
    M7 = y ~
      winter_feeding + sex + population +
      s(doy, bs = "cc", k = k_doy) +
      s(doy, by = feeding_by, bs = "cc", k = k_feeding) +
      s(doy, by = sex_by, bs = "cc", k = k_sex) +
      s(doy, by = population_by, bs = "cc", k = k_pop) +
      s(ID, bs = "re")
  )
  
  if (!model_id %in% names(formulas)) {
    stop("Unknown seasonal model: ", model_id)
  }
  
  formulas[[model_id]]
}


# 3. Sort daily data and mark AR(1) sequence starts -----------

prepare_seasonal_ar <- function(dat) {
  
  dat |>
    dplyr::arrange(population, ID, date) |>
    dplyr::group_by(population, ID) |>
    dplyr::mutate(
      dt_days = as.integer(date - dplyr::lag(date)),
      AR_start = is.na(dt_days) | dt_days != 1L
    ) |>
    dplyr::ungroup()
}


# 4. Fit selected seasonal model with chosen k and rho ----------

fit_seasonal_final <- function(
    dat, model_id,
    k_doy = 12,
    k_feeding = 12,
    k_sex = 12,
    k_pop = 6,
    rho_value = 0.7
) {
  
  # 4.1 Check input data ----------------------------------------
  
  required <- c(
    "y", "doy", "date", "population", "ID",
    "sex", "winter_feeding",
    "feeding_by", "sex_by", "population_by",
    "w"
  )
  
  missing <- setdiff(required, names(dat))
  
  if (length(missing) > 0L) {
    stop("Missing model columns: ", paste(missing, collapse = ", "))
  }
  
  if (nrow(dat) == 0L || anyNA(dat[required])) {
    stop("Empty data or missing values in model columns.")
  }
  
  if (any(!is.finite(dat$y)) ||
      any(!is.finite(dat$w)) ||
      any(dat$w <= 0)) {
    stop("Invalid response values or model weights.")
  }
  
  if (any(!dat$doy %in% 1:365)) {
    stop("Invalid day-of-year values.")
  }
  
  k_values <- c(k_doy, k_feeding, k_sex, k_pop)
  
  if (length(k_values) != 4L ||
      any(!is.finite(k_values)) ||
      any(k_values < 3) ||
      any(k_values != floor(k_values))) {
    stop("Invalid seasonal basis dimensions.")
  }
  
  if (length(rho_value) != 1L ||
      !is.finite(rho_value) ||
      abs(rho_value) >= 1) {
    stop("Invalid AR(1) correlation parameter.")
  }
  
  # 4.2 Prepare data --------------------------------------------
  
  dat$population <- factor(dat$population)
  dat$ID <- factor(dat$ID)
  
  dat <- prepare_seasonal_ar(dat)
  
  # 4.3 Construct formula ---------------------------------------
  
  formula_final <- make_seasonal_formula(
    model_id = model_id,
    k_doy = k_doy,
    k_feeding = k_feeding,
    k_sex = k_sex,
    k_pop = k_pop
  )
  
  environment(formula_final) <- environment()
  
  # 4.4 Fit model -----------------------------------------------
  
  m_final <- mgcv::bam(
    formula = formula_final,
    data = dat,
    weights = w,
    family = gaussian(),
    knots = list(doy = c(0.5, 365.5)),
    method = "fREML",
    discrete = TRUE,
    rho = rho_value,
    AR.start = dat$AR_start
  )
  
  return(m_final)
}

