# =============================================================================
# Model diagnostics: validation and reporting
# =============================================================================
# Shared by temporal, seasonal and HFI analyses.
# First calculate model checks; then save summaries, tables and plots.

# 1. Calculate diagnostics -------------------------------------------------

# Compare a final AR(1) GAMM with a matching model fitted without AR(1).

validate_model <- function(model, model_noAR, dat,
                           response, prepare_ar) {
  
  # Sort rows into their AR(1) sequences and verify they match each model.
  dat <- prepare_ar(dat)
  assert_model_rows(model, dat)
  assert_model_rows(model_noAR, dat)
  
  # Overall fit and the range of predictions
  s <- summary(model)
  fitted_values <- as.numeric(fitted(model))
  residual_values <- as.numeric(residuals(model, type = "response"))
  
  fit_stats <- tibble::tibble(
    response = response,
    n = nobs(model),
    converged = if (is.null(model$converged)) NA else isTRUE(model$converged),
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
  
  # Check smooth flexibility (k) and overlap between smooth terms (concurvity).
  basis_check <- mgcv::k.check(model)
  concurvity_check <- mgcv::concurvity(model, full = TRUE)
  
  # Compare lag-1 residual correlation before and after the AR(1) adjustment.
  # Only consecutive observations within an uninterrupted sequence count.
  if (is.null(model$std.rsd)) {
    stop("AR(1)-adjusted residuals unavailable.")
  }
  
  residual_data <- dat |>
    dplyr::mutate(
      before = as.numeric(
        residuals(model_noAR, type = "deviance")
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
  
  # Residual SD in ten bins of fitted values checks nonconstant variance.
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

# 2. Analysis-specific validation -----------------------------------------

# Temporal observations are hourly; seasonal observations are daily.

validate_temporal_model <- function(model, model_noAR, dat,
                                    response) {
  
  validate_model(
    model, model_noAR, dat, response,
    prepare_ar = prepare_temporal_ar
  )
}

validate_seasonal_model <- function(model, model_noAR, dat,
                                    response) {
  
  validate_model(
    model, model_noAR, dat, response,
    prepare_ar = prepare_seasonal_ar
  )
}

# 3. Save diagnostic files -------------------------------------------------

# Writes model summaries, mgcv checks, a Q-Q plot, and five CSV tables.

# The returned file paths are tracked by targets.

save_model_diagnostics <- function(
    model, validation, response, analysis = c("temporal", "seasonal", "hfi")
) {
  # Keep output files grouped by analysis branch and response.
  analysis <- match.arg(analysis)
  out <- file.path("outputs", "diagnostics", analysis, response)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  
  files <- file.path(out, c(
    "model_summary.txt", "gam_check.txt", "gam_check.pdf",
    "fit_statistics.csv", "basis_check.csv", "concurvity.csv",
    "acf_summary.csv", "residual_spread.csv", "model_qq.pdf"
  ))
  names(files) <- c(
    "summary", "check_text", "check_plot", "fit", "basis",
    "concurvity", "acf", "spread", "qq"
  )
  
  # Save the model summary and the standard mgcv diagnostic output.
  writeLines(capture.output(summary(model)), files[["summary"]])
  
  grDevices::pdf(files[["check_plot"]], width = 9, height = 7)
  check_text <- tryCatch({
    set.seed(123)
    capture.output(mgcv::gam.check(model))
  }, finally = grDevices::dev.off())
  writeLines(check_text, files[["check_text"]])
  
  # Family-specific Q-Q plot.
  # Gaussian: AR(1)-adjusted residuals against normal quantiles.
  # Non-Gaussian: deviance residuals against family-specific quantiles.
  
  grDevices::pdf(files[["qq"]], width = 6, height = 5)
  
  tryCatch({
    
    set.seed(123)
    
    if (identical(model$family$family, "gaussian")) {
      
      r <- as.numeric(model$std.rsd)
      r <- r[is.finite(r)]
      
      if (length(r) < 2L) {
        stop("No usable AR(1)-adjusted residuals for the Q-Q plot.")
      }
      
      r <- sample(r, min(10000L, length(r)))
      
      stats::qqnorm(
        r,
        main = "AR(1)-adjusted residuals",
        pch = 16,
        cex = 0.35
      )
      
      stats::qqline(r, col = "red", lwd = 1.5)
      
    } else {
      
      mgcv::qq.gam(
        model,
        rep = 0,
        type = "deviance",
        main = "Family-specific deviance residuals",
        pch = 16,
        cex = 0.35
      )
      
    }
    
  }, finally = grDevices::dev.off())
  
  # Export the numerical validation tables as CSV.
  readr::write_csv(validation$fit, files[["fit"]])
  readr::write_csv(validation$acf, files[["acf"]])
  readr::write_csv(validation$residual_spread, files[["spread"]])
  
  readr::write_csv(
    tibble::rownames_to_column(as.data.frame(validation$basis), "term"),
    files[["basis"]]
  )
  readr::write_csv(
    tibble::rownames_to_column(as.data.frame(t(validation$concurvity)), "term"),
    files[["concurvity"]]
  )
  unname(files)
}

# 4. Convenience wrappers for targets -------------------------------------

# Choose the correct output subfolder without repeating the analysis name.

save_temporal_diagnostics <- function(model, validation, response) {
  save_model_diagnostics(model, validation, response, analysis = "temporal")
}

save_seasonal_diagnostics <- function(model, validation, response) {
  save_model_diagnostics(model, validation, response, analysis = "seasonal")
}
