# =============================================================================
# ANNUAL PREDICTIONS FROM TEMPORAL MODELS
# =============================================================================
# Equal-weight average across 24 prediction hours for each of 365 days.
# Population and individual random-effect contributions are set to zero.
# Optional return_X exposes the averaged lpmatrix for coefficient simulations.
# Functions only: sourcing this file does not run analyses.

# 1. Predict the annual curve and pointwise uncertainty ------------

predict_temporal_annual <- function(model, dat, return_X = FALSE) {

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

  predictions <- tibble::tibble(
    doy = 1:365,
    fit = fit,
    se = se,
    lower = fit - 1.96 * se,
    upper = fit + 1.96 * se
  )

  if (return_X) {
    return(list(predictions = predictions, X = X_daily))
  }

  predictions
}
