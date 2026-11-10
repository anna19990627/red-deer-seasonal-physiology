# =============================================================================
# 04 | HFI-ASSOCIATED DIEL MODULATION
# =============================================================================
# Implemented so far: response-specific HOURLY datasets.
# Each dataset contains summer and winter; the response is NOT aggregated daily.
# Daily HFI is an exposure variable attached to the hourly response records.
# No HFI model-fitting targets were present in the supplied pipeline.
# Add separate winter/summer selection, fitting and results here when developed.
# Sourced by _targets.R. Do not run this as an independent pipeline.

hfi_targets <- list(

  # 1. Hourly HFI datasets with both seasons -----------------------------

  tar_target(
    hr_hfi,
    make_hfi_data(model_input, "HR")
  ),

  tar_target(
    tb_hfi,
    make_hfi_data(model_input, "TB")
  ),

  tar_target(
    act_hfi,
    make_hfi_data(model_input, "activity")
  )

)
