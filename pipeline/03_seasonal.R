# =============================================================================
# 03 | SEASONAL MODULATION
# =============================================================================
# Implemented so far: response-specific DAILY datasets.
# Each response is the median of retained hourly values on eligible animal-days.
# No seasonal model-fitting targets were present in the supplied pipeline.
# Add model selection, final fitting, validation and results here when developed.
# Sourced by _targets.R. Do not run this as an independent pipeline.

seasonal_targets <- list(

  # 1. Daily analysis datasets -------------------------------------------

  tar_target(
    hr_seasonal,
    make_model_data(model_input, "HR", "seasonal")
  ),

  tar_target(
    tb_seasonal,
    make_model_data(model_input, "TB", "seasonal")
  ),

  tar_target(
    act_seasonal,
    make_model_data(model_input, "activity", "seasonal")
  )

)
