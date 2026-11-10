# =============================================================================
# MODEL-BASED INTERVALS FOR ANNUAL METRICS
# =============================================================================
# Uses 2,000 coefficient draws by default and re-extracts metrics in each draw.
# This is coefficient simulation, not animal-resampling with model refits.
# No change to the uncertainty calculation in the supplied code.
# Functions only: sourcing this file does not run analyses.

# 1. Simulate annual curves and summarise metric intervals ---------

simulate_temporal_metrics <- function(
    model, dat, point_metrics, response,
    n_draws = 2000L, seed = 12345L
) {

  # 1. Get the averaged prediction matrix
  pred <- predict_temporal_annual(
    model, dat, return_X = TRUE
  )

  X <- pred$X

  # 2. Model coefficients and covariance
  beta <- coef(model)

  V <- tryCatch(
    vcov(model, unconditional = TRUE),
    error = function(e) vcov(model)
  )

  # 3. Simulate coefficient sets
  set.seed(seed)

  beta_draws <- MASS::mvrnorm(
    n = n_draws,
    mu = beta,
    Sigma = V
  )

  # 4. Calculate 365-day curves for every simulation
  simulated_curves <- X %*% t(beta_draws)

  # All scalar numeric metrics returned by our function
  fields <- names(point_metrics)[
    vapply(
      point_metrics,
      function(x) is.numeric(x) && length(x) == 1L,
      logical(1)
    )
  ]

  # 5. Recalculate metrics for every simulated curve
  simulated_metrics <- vapply(
    seq_len(n_draws),
    function(i) {

      result <- tryCatch(
        extract_temporal_metrics(
          tibble::tibble(
            doy = 1:365,
            fit = simulated_curves[, i]
          ),
          response
        ),
        error = function(e) NULL
      )

      if (is.null(result)) {
        return(rep(NA_real_, length(fields)))
      }

      vapply(
        fields,
        function(name) as.numeric(result[[name]]),
        numeric(1)
      )
    },
    numeric(length(fields))
  )

  # 6. Calculate 95% intervals
  get_quantile <- function(x, probability) {
    x <- x[is.finite(x)]

    if (length(x) == 0) return(NA_real_)

    unname(quantile(x, probability))
  }

  intervals <- tibble::tibble(
    field = fields,

    estimate = vapply(
      fields,
      function(name) as.numeric(point_metrics[[name]]),
      numeric(1)
    ),

    lower_95 = apply(
      simulated_metrics, 1, get_quantile,
      probability = 0.025
    ),

    upper_95 = apply(
      simulated_metrics, 1, get_quantile,
      probability = 0.975
    ),

    n_valid = rowSums(is.finite(simulated_metrics)),
    n_draws = n_draws
  )

  if (any(intervals$n_valid < 0.9 * n_draws)) {
    warning("More than 10% of simulations failed for some metrics.")
  }

  intervals
}
