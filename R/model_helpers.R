# =============================================================================
# SHARED MODEL UTILITIES
# =============================================================================
# Helper functions used across the temporal, seasonal and HFI analyses.
# Calculate predictions, compare candidate models and verify data consistency.
# Preserve the covariance convention chosen by each calling function.

# 1. Model predictions and uncertainty -----------------------------------------

# Retrieve the coefficient covariance matrix, optionally including
# smoothing-parameter uncertainty when supported by the fitted model.

model_covariance <- function(model, unconditional = TRUE) {
  if (!unconditional) return(stats::vcov(model))
  
  tryCatch(
    stats::vcov(model, unconditional = TRUE),
    error = function(e) stats::vcov(model)
  )
}


# Calculate fitted values and approximate point wise 95% confidence intervals.
# X is the prediction matrix, with one row per prediction and one column
# per model coefficient.

linear_estimates <- function(X, model, unconditional = TRUE) {
  beta <- stats::coef(model)
  V <- model_covariance(model, unconditional)
  
  if (!is.matrix(X) || ncol(X) != length(beta) ||
      !identical(colnames(X), names(beta)) || any(!is.finite(X))) {
    stop("Prediction matrix does not align with finite model coefficients.")
  }
  
  fit <- as.numeric(X %*% beta)
  se <- sqrt(pmax(0, rowSums((X %*% V) * X)))
  
  tibble::tibble(
    fit = fit,
    se = se,
    lower = fit - 1.96 * se,
    upper = fit + 1.96 * se
  )
}


# 2. Candidate model comparisons ------------------------------------------------

# Rank candidate GAMMs using AIC, with the lowest-AIC model listed first.
# Akaike weights summaries relative support within the candidate set.
# Residual-deviance reduction is calculated relative to baseline model M0.

rank_gam_candidates <- function(models, labels, reduction_column) {
  if (!"M0" %in% names(models)) stop("Candidate ranking requires M0.")
  
  base_deviance <- stats::deviance(models$M0)
  
  selection <- tibble::tibble(
    model = names(models),
    structure = unname(labels[names(models)]),
    n = purrr::map_dbl(models, stats::nobs),
    df = purrr::map_dbl(models, ~ as.numeric(attr(stats::logLik(.x), "df"))),
    AIC = purrr::map_dbl(models, stats::AIC),
    residual_deviance = purrr::map_dbl(models, stats::deviance)
  ) |>
    dplyr::mutate(
      delta_AIC = AIC - min(AIC),
      Akaike_weight = exp(-0.5 * delta_AIC) /
        sum(exp(-0.5 * delta_AIC))
    )
  
  # Model comparisons require finite AIC values and identical sample sizes.
  if (any(!is.finite(selection$AIC)) ||
      length(unique(selection$n)) != 1L) {
    stop("Candidate AIC values must be finite and use the same observations.")
  }
  
  selection[[reduction_column]] <-
    100 * (base_deviance - selection$residual_deviance) / base_deviance
  
  dplyr::arrange(selection, AIC)
}


# Compare two specified candidate models using an approximate deviance test.
# The results describe the additional model terms, not causal effects.

compare_gam_candidates <- function(models, smaller, larger, label) {
  a <- stats::anova(models[[smaller]], models[[larger]], test = "Chisq")
  
  tibble::tibble(
    comparison = label,
    df_added = a$Df[2],
    deviance_reduction = a$Deviance[2],
    p_value = a[["Pr(>Chi)"]][2]
  )
}


# 3. Model-data consistency checks ---------------------------------------------

# Extract the identifiers and time variables needed to recognise each record.
# Factor values are converted to characters for consistent comparisons.

analysis_row_keys <- function(dat) {
  columns <- intersect(
    c("population", "ID", "datetime", "date", "doy", "Hour",
      "sex", "winter_feeding", "HFI_class"),
    names(dat)
  )
  
  keys <- as.data.frame(dat[columns])
  keys[] <- lapply(
    keys,
    function(x) if (is.factor(x)) as.character(x) else x
  )
  rownames(keys) <- NULL
  
  keys
}


# Stores the identities and order of the observations used to fit a model.
# These are checked later when calculating model diagnostics.

stamp_model_rows <- function(model, dat) {
  attr(model, "analysis_row_keys") <- analysis_row_keys(dat)
  model
}


# Ensures that diagnostics use the same records, in the same order,
# as the fitted model. This is particularly important for AR(1) models.

assert_model_rows <- function(model, dat) {
  if (stats::nobs(model) != nrow(dat)) {
    stop("Model and diagnostic data have different row counts.")
  }
  
  keys <- attr(model, "analysis_row_keys")
  
  if (!is.null(keys) && !identical(keys, analysis_row_keys(dat))) {
    stop("Diagnostic records do not match the fitted row identities/order.")
  }
  
  if (!is.null(model$model$y) &&
      !isTRUE(all.equal(
        as.numeric(model$model$y),
        as.numeric(dat$y)
      ))) {
    stop("Diagnostic response rows do not match the fitted model.")
  }
  
  invisible(TRUE)
}

