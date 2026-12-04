# =============================================================================
# SHARED MODEL UTILITIES
# =============================================================================
# Helper functions used across the temporal, seasonal and HFI analyses.
# Calculate predictions, compare candidate models and verify data consistency.
# Preserve the covariance convention chosen by each calling function.

# 1. Model predictions and uncertainty -----------------------------------------

# Extract the covariance matrix of the model coefficients.
# Include smoothing-parameter uncertainty when available.

model_covariance <- function(model, unconditional = TRUE) {
  if (!unconditional) return(stats::vcov(model))
  
  tryCatch(
    stats::vcov(model, unconditional = TRUE),
    error = function(e) stats::vcov(model)
  )
}


# Calculate predictions and approximate pointwise 95% confidence intervals.

linear_estimates <- function(X, model, unconditional = TRUE) {
  
  # Extract model coefficients and their covariance matrix.
  beta <- stats::coef(model)
  V <- model_covariance(model, unconditional)
  
  # Check that the prediction matrix matches the model coefficients.
  if (!is.matrix(X) || ncol(X) != length(beta) ||
      !identical(colnames(X), names(beta)) || any(!is.finite(X))) {
    stop("Prediction matrix is invalid or does not match the model coefficients.")
  }
  
  # Calculate predicted values and their standard errors.
  fit <- as.numeric(X %*% beta)
  se <- sqrt(pmax(0, rowSums((X %*% V) * X)))
  
  # Return predictions with 95% confidence intervals.
  tibble::tibble(
    fit = fit,
    se = se,
    lower = fit - 1.96 * se,
    upper = fit + 1.96 * se
  )
}


# 2. Candidate model comparisons ------------------------------------------------

# Compare candidate models using AIC and rank them from lowest to highest.

rank_gam_candidates <- function(models, labels) {
  
  # Extract model names, descriptions, sample sizes, degrees of freedom and AIC.
  selection <- tibble::tibble(
    model = names(models),
    structure = unname(labels[names(models)]),
    n = purrr::map_dbl(models, stats::nobs),
    df = purrr::map_dbl(
      models,
      ~ as.numeric(attr(stats::logLik(.x), "df"))
    ),
    AIC = purrr::map_dbl(models, stats::AIC)
  )
  
  # Check that AIC values are finite and sample sizes are identical.
  if (any(!is.finite(selection$AIC)) ||
      length(unique(selection$n)) != 1L) {
    stop("Candidate AIC values must be finite and use the same observations.")
  }
  
  # Calculate differences from the lowest AIC and relative model support.
  selection |>
    dplyr::mutate(
      delta_AIC = AIC - min(AIC),
      Akaike_weight = exp(-0.5 * delta_AIC) /
        sum(exp(-0.5 * delta_AIC))
    ) |>
    dplyr::arrange(AIC)
}


# 3. Model-data consistency checks ---------------------------------------------

# Extract the columns that identify each observation.
analysis_row_keys <- function(dat) {
  columns <- intersect(
    c("population", "ID", "datetime", "date", "doy", "Hour",
      "sex", "winter_feeding", "HFI_class"),
    names(dat)
  )
  
  # Convert factors to characters so differences in factor levels
  # do not affect the comparison.
  keys <- as.data.frame(dat[columns])
  keys[] <- lapply(
    keys,
    function(x) if (is.factor(x)) as.character(x) else x
  )
  rownames(keys) <- NULL
  
  keys
}

# Store the identifying information and row order of the fitted data
# within the model object for later checks.
stamp_model_rows <- function(model, dat) {
  attr(model, "analysis_row_keys") <- analysis_row_keys(dat)
  model
}

# Check that the diagnostic data match the data used to fit the model.
assert_model_rows <- function(model, dat) {
  
  # Compare the number of observations.
  if (stats::nobs(model) != nrow(dat)) {
    stop("Model and diagnostic data have different row counts.")
  }
  
  # Compare observation identities and row order.
  keys <- attr(model, "analysis_row_keys")
  
  if (!is.null(keys) && !identical(keys, analysis_row_keys(dat))) {
    stop("Diagnostic records do not match the fitted row identities/order.")
  }
  
  # Compare the observed response values.
  if (!is.null(model$model$y) &&
      !isTRUE(all.equal(
        as.numeric(model$model$y),
        as.numeric(dat$y)
      ))) {
    stop("Diagnostic response rows do not match the fitted model.")
  }
  
  invisible(TRUE)
}

