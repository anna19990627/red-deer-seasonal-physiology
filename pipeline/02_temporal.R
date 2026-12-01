# =============================================================================
# 02 | TEMPORAL BASELINE
# =============================================================================
# Scope: temporal model selection, final fitting and validation for HR and TB.
# Implemented: annual metrics, simulations and figures for HR and TB.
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
  
  # 2. Stationary heart rate -------------------------------------------
  
  ## 2.1 Stationary heart rate: ML candidate selection --------------------
  
  tar_target(
    temporal_hr_selection,
    fit_temporal_selection(hr_temporal)
  ),
  
  ## 2.2 Stationary heart rate: final and matched no-AR fits --------------
  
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
  
  ## 2.3 Stationary heart rate: validation and diagnostic files -----------
  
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
  
  ## 2.4 Stationary heart rate: annual predictions and metrics ------------
  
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
  
  ## 2.5 Stationary heart rate: observed-data overlay ---------------------
  
  tar_target(
    temporal_hr_obs_plot,
    plot_temporal_observed_supplement(
      hr_temporal,
      temporal_hr_annual,
      "Heart rate (bpm)"
    )
  ),
  
  tar_target(
    temporal_hr_obs_file,
    save_observed_plot(temporal_hr_obs_plot, "HR"),
    format = "file"
  ),
  
  # 3. Rumen temperature -----------------------------------------------
  
  ## 3.1 Rumen temperature: ML candidate selection ------------------------
  
  tar_target(
    temporal_tb_selection,
    fit_temporal_selection(tb_temporal)
  ),
  
  ## 3.2 Rumen temperature: final and matched no-AR fits ------------------
  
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
  
  ## 3.3 Rumen temperature: validation and diagnostic files ---------------
  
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
  
  ## 3.4 Rumen temperature: annual predictions and metrics ----------------
  
  tar_target(
    temporal_tb_annual,
    predict_temporal_annual(temporal_tb_final, tb_temporal)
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
  
  ## 3.5 Rumen temperature: observed-data overlay -------------------------
  
  tar_target(
    temporal_tb_obs_plot,
    plot_temporal_observed_supplement(
      tb_temporal,
      temporal_tb_annual,
      "Rumen temperature (°C)"
    )
  ),
  
  tar_target(
    temporal_tb_obs_file,
    save_observed_plot(temporal_tb_obs_plot, "TB"),
    format = "file"
  ),
  
  # 4. Combined HR/TB manuscript figure ---------------------------------
  
  tar_target(
    temporal_annual_figure,
    make_temporal_annual_figure(temporal_hr_metrics, temporal_tb_metrics)
  ),
  
  tar_target(
    temporal_annual_files,
    save_temporal_annual_figure(temporal_annual_figure),
    format = "file"
  ),
  
  # 5. Annual modulation of diel amplitude --------------------------------
  
  ## 5.1 Model-derived diel amplitudes and uncertainty --------------------
  
  tar_target(
    temporal_hr_diel,
    analyse_temporal_diel(temporal_hr_final, hr_temporal)
  ),
  
  tar_target(
    temporal_tb_diel,
    analyse_temporal_diel(temporal_tb_final, tb_temporal)
  ),
  
  ## 5.2 Main manuscript figure: model predictions only --------------------
  
  tar_target(
    temporal_diel_figure,
    make_temporal_diel_figure(
      temporal_hr_diel,
      temporal_tb_diel
    )
  ),
  
  tar_target(
    temporal_diel_files,
    save_temporal_diel_figure(temporal_diel_figure),
    format = "file"
  ),
  
  ## 5.3 Supplementary diel figures: observations and predictions ----------
  
  tar_target(
    temporal_hr_diel_observed_plot,
    make_temporal_diel_supplement_plot(
      temporal_hr_diel,
      hr_temporal,
      "Diel heart-rate amplitude (bpm)"
    )
  ),
  
  tar_target(
    temporal_tb_diel_observed_plot,
    make_temporal_diel_supplement_plot(
      temporal_tb_diel,
      tb_temporal,
      "Diel rumen-temperature amplitude (°C)"
    )
  ),
  
  # 6. Annual-average diel physiology: SUPPLEMENT ---------------------
  
  tar_target(
    temporal_hr_mean_diel,
    predict_temporal_mean_diel(
      temporal_hr_final,
      hr_temporal
    )
  ),
  
  tar_target(
    temporal_tb_mean_diel,
    predict_temporal_mean_diel(
      temporal_tb_final,
      tb_temporal
    )
  ),
  
  tar_target(
    temporal_mean_diel_supp_plot,
    make_temporal_mean_diel_figure(
      hr_dat = hr_temporal,
      tb_dat = tb_temporal,
      hr_predictions = temporal_hr_mean_diel,
      tb_predictions = temporal_tb_mean_diel
    )
  )
)
