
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
    concurvity = mgcv::concurvity(models$M4, full = TRUE),
    
    best_model_name = best_model_name,
    best_model = models[[best_model_name]]
  ))
}



# Build the formula for the selected candidate structure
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


# Sort observations and prepare AR(1) sequences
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


# Fit the final model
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


validate_temporal_model <- function(model, model_noAR, dat,
                                    response) {
  
  dat <- prepare_temporal_ar(dat)
  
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
    dplyr::group_by(ID) |>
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


save_temporal_diagnostics <- function(model, validation, response) {
  
  out <- file.path("outputs", "diagnostics", "temporal", response)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  
  files <- file.path(out, c(
    "model_summary.txt",
    "gam_check.txt",
    "gam_check.pdf",
    "fit_statistics.csv",
    "basis_check.csv",
    "concurvity.csv",
    "acf_summary.csv",
    "residual_spread.csv",
    "ar1_residual_qq.pdf"
  ))
  
  names(files) <- c(
    "summary", "check_text", "check_plot", "fit",
    "basis", "concurvity", "acf", "spread", "qq"
  )
  
  writeLines(capture.output(summary(model)), files["summary"])
  
  # Standard mgcv diagnostics
  grDevices::pdf(files["check_plot"], width = 9, height = 7)
  set.seed(123)
  check_text <- capture.output(mgcv::gam.check(model))
  grDevices::dev.off()
  
  writeLines(check_text, files["check_text"])
  
  # AR(1)-adjusted Q-Q plot
  r <- as.numeric(model$std.rsd)
  r <- r[is.finite(r)]
  set.seed(123)
  r <- sample(r, min(10000L, length(r)))
  
  grDevices::pdf(files["qq"], width = 6, height = 5)
  qqnorm(r, pch = 16, cex = 0.3,
         main = "AR(1)-adjusted residuals")
  qqline(r, col = "red")
  grDevices::dev.off()
  
  # Tables
  readr::write_csv(validation$fit, files["fit"])
  readr::write_csv(validation$acf, files["acf"])
  readr::write_csv(validation$residual_spread, files["spread"])
  
  readr::write_csv(
    tibble::rownames_to_column(
      as.data.frame(validation$basis), "term"
    ),
    files["basis"]
  )
  
  readr::write_csv(
    tibble::rownames_to_column(
      as.data.frame(t(validation$concurvity)), "term"
    ),
    files["concurvity"]
  )
  
  unname(files)
}


predict_temporal_annual <- function(model, dat) {
  
  # 1. Prediction grid: 365 days × 24 hours
  grid <- tidyr::expand_grid(
    doy = 1:365,
    Hour = 0:23
  ) |>
    dplyr::mutate(
      population = factor(
        levels(factor(dat$population))[1],
        levels = levels(factor(dat$population))
      ),
      ID = factor(
        levels(factor(dat$ID))[1],
        levels = levels(factor(dat$ID))
      )
    )
  
  # 2. Linear predictor matrix
  X <- predict(
    model,
    newdata = grid,
    type = "lpmatrix"
  )
  
  # Exclude population and individual random effects
  re_cols <- grepl(
    "^s\\((population|ID)\\)",
    colnames(X)
  )
  
  X[, re_cols] <- 0
  
  # 3. Average across 24 hours for each day
  X_daily <- rowsum(
    X,
    group = grid$doy,
    reorder = TRUE
  ) / 24
  
  # 4. Predictions and uncertainty
  beta <- coef(model)
  Vb <- vcov(model)
  
  fit <- as.numeric(X_daily %*% beta)
  
  se <- sqrt(pmax(
    0,
    rowSums((X_daily %*% Vb) * X_daily)
  ))
  
  tibble::tibble(
    doy = 1:365,
    fit = fit,
    se = se,
    lower = fit - 1.96 * se,
    upper = fit + 1.96 * se
  )
}
