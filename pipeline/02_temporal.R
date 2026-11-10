# =============================================================================
# 02 | TEMPORAL BASELINE
# =============================================================================
# Implemented: model selection, final fitting and validation for all responses.
# Implemented: annual metrics, simulations and figures for HR and TB.
# Activity settings: k = 12 / 8 / c(8, 12), rho = 0.38.
# HR settings:       k = 12 / 6 / c(6, 12), rho = 0.68.
# TB settings:       k = 10 / 6 / c(6, 8),  rho = 0.69.
# Each no-AR comparison uses the same k settings with rho = 0.
# Sourced by _targets.R. Do not run this as an independent pipeline.

temporal_targets <- list(

  # 1. Hourly datasets ---------------------------------------------------

  tar_target(
    hr_temporal,
    make_model_data(model_input, "HR", "temporal")
  ),

  tar_target(
    tb_temporal,
    make_model_data(model_input, "TB", "temporal")
  ),

  tar_target(
    act_temporal,
    make_model_data(model_input, "activity", "temporal")
  ),

  # 2. Activity --------------------------------------------------------

  ## 2.1 Activity: ML candidate selection ---------------------------------

  tar_target(
    temporal_activity_selection,
    fit_temporal_selection(act_temporal)
  ),

  ## 2.2 Activity: final and matched no-AR fits ---------------------------

  tar_target(
    temporal_activity_final,
    fit_temporal_final(
      act_temporal,
      model_id = temporal_activity_selection$best_model_name,
      k_doy = 12,
      k_hour = 8,
      k_interact = c(8, 12),
      rho_value = 0.38
    )
  ),

  tar_target(
    temporal_activity_noAR,
    fit_temporal_final(
      act_temporal,
      model_id = temporal_activity_selection$best_model_name,
      k_doy = 12,
      k_hour = 8,
      k_interact = c(8, 12),
      rho_value = 0
    )
  ),

  ## 2.3 Activity: validation and diagnostic files ------------------------

  tar_target(
    temporal_activity_validation,
    validate_temporal_model(
      temporal_activity_final,
      temporal_activity_noAR,
      act_temporal,
      response = "activity"
    )
  ),

  tar_target(
    temporal_activity_diagnostic_files,
    save_temporal_diagnostics(
      temporal_activity_final,
      temporal_activity_validation,
      response = "activity"
    ),
    format = "file"
  ),

  # 3. Stationary heart rate -------------------------------------------

  ## 3.1 Stationary heart rate: ML candidate selection --------------------

  tar_target(
    temporal_hr_selection,
    fit_temporal_selection(hr_temporal)
  ),

  ## 3.2 Stationary heart rate: final and matched no-AR fits --------------

  tar_target(
    temporal_hr_final,
    fit_temporal_final(
      hr_temporal,
      model_id = temporal_hr_selection$best_model_name,
      k_doy = 12,
      k_hour = 6,
      k_interact = c(6, 12),
      rho_value = 0.68
    )
  ),

  tar_target(
    temporal_hr_noAR,
    fit_temporal_final(
      hr_temporal,
      model_id = temporal_hr_selection$best_model_name,
      k_doy = 12,
      k_hour = 6,
      k_interact = c(6, 12),
      rho_value = 0
    )
  ),

  ## 3.3 Stationary heart rate: validation and diagnostic files -----------

  tar_target(
    temporal_hr_validation,
    validate_temporal_model(
      temporal_hr_final,
      temporal_hr_noAR,
      hr_temporal,
      response = "hr"
    )
  ),

  tar_target(
    temporal_hr_diagnostic_files,
    save_temporal_diagnostics(
      temporal_hr_final,
      temporal_hr_validation,
      response = "hr"
    ),
    format = "file"
  ),

  ## 3.4 Stationary heart rate: annual predictions and metrics ------------

  tar_target(
    temporal_hr_annual,
    predict_temporal_annual(temporal_hr_final, hr_temporal)
  ),

  tar_target(
    temporal_hr_metrics,
    extract_temporal_metrics(temporal_hr_annual, "HR")
  ),

  tar_target(
    temporal_hr_intervals,
    simulate_temporal_metrics(
      temporal_hr_final,
      hr_temporal,
      temporal_hr_metrics,
      response = "HR"
    )
  ),

  ## 3.5 Stationary heart rate: observed-versus-fitted figure -------------

  tar_target(
    temporal_hr_obs_plot,
    plot_obs(hr_temporal, temporal_hr_annual, "Heart rate (bpm)")
  ),

  tar_target(
    temporal_hr_obs_file,
    save_observed_plot(temporal_hr_obs_plot, "HR"),
    format = "file"
  ),

  # 4. Rumen temperature -----------------------------------------------

  ## 4.1 Rumen temperature: ML candidate selection ------------------------

  tar_target(
    temporal_tb_selection,
    fit_temporal_selection(tb_temporal)
  ),

  ## 4.2 Rumen temperature: final and matched no-AR fits ------------------

  tar_target(
    temporal_tb_final,
    fit_temporal_final(
      tb_temporal,
      model_id = temporal_tb_selection$best_model_name,
      k_doy = 10,
      k_hour = 6,
      k_interact = c(6, 8),
      rho_value = 0.69
    )
  ),

  tar_target(
    temporal_tb_noAR,
    fit_temporal_final(
      tb_temporal,
      model_id = temporal_tb_selection$best_model_name,
      k_doy = 10,
      k_hour = 6,
      k_interact = c(6, 8),
      rho_value = 0
    )
  ),

  ## 4.3 Rumen temperature: validation and diagnostic files ---------------

  tar_target(
    temporal_tb_validation,
    validate_temporal_model(
      temporal_tb_final,
      temporal_tb_noAR,
      tb_temporal,
      response = "tb"
    )
  ),

  tar_target(
    temporal_tb_diagnostic_files,
    save_temporal_diagnostics(
      temporal_tb_final,
      temporal_tb_validation,
      response = "tb"
    ),
    format = "file"
  ),

  ## 4.4 Rumen temperature: annual predictions and metrics ----------------

  tar_target(
    temporal_tb_annual,
    predict_temporal_annual( temporal_tb_final, tb_temporal )
  ),

  tar_target(
    temporal_tb_metrics,
    extract_temporal_metrics(temporal_tb_annual, "TB")
  ),

  tar_target(
    temporal_tb_intervals,
    simulate_temporal_metrics(
      temporal_tb_final,
      tb_temporal,
      temporal_tb_metrics,
      response = "TB"
    )
  ),

  ## 4.5 Rumen temperature: observed-versus-fitted figure -----------------

  tar_target(
    temporal_tb_obs_plot,
    plot_obs(tb_temporal, temporal_tb_annual, "Rumen temperature (°C)")
  ),

  tar_target(
    temporal_tb_obs_file,
    save_observed_plot(temporal_tb_obs_plot, "TB"),
    format = "file"
  ),

  # 5. Combined HR/TB manuscript figure ----------------------------------

  tar_target(
    temporal_annual_figure,
    make_temporal_annual_figure(temporal_hr_metrics, temporal_tb_metrics)
  ),

  tar_target(
    temporal_annual_files,
    save_temporal_annual_figure(temporal_annual_figure),
    format = "file"
  )

)
