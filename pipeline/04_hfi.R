# =============================================================================
# 04 | HUMAN FOOTPRINT INDEX (HFI)
# =============================================================================
# Hourly HR, TB and activity models fitted separately for summer and winter.
# Compare M0-M2 using ML/AIC; refit the selected structure with fREML/AR(1).
# M2 uses the shared diel smooth plus an ordered-factor High-HFI deviation.
# Standardised predictions and descriptive observations serve different purposes.

hfi_targets <- list(
  
  # 1. Prepare hourly response datasets ---------------------------------------
  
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
  ),
  
  # 2. Stationary heart rate ------------------------------------------------
  
  ## 2.1 HFI class coverage (descriptive animal-day counts) ------------------
  
  tar_target(
    hfi_hr_support,
    summarise_hfi_support(hr_hfi)
  ),
  
  ## 2.2 Summer: data and ML model selection --------------------------
  
  tar_target(
    hfi_hr_summer_data,
    prepare_hfi_model_data(hr_hfi, "HR", "Summer")
  ),
  
  tar_target(
    hfi_hr_summer_selection,
    fit_hfi_selection(hfi_hr_summer_data, k = 6L)
  ),
  
  # Final basis dimensions and AR(1) rho are response/season-specific.
  # The no-AR comparison differs only in rho, not in model structure or k.
  
  tar_target(
    hfi_hr_summer_final,
    fit_hfi_final(
      hfi_hr_summer_data,
      model_id = hfi_hr_summer_selection$best_model_name,
      k_hour = 12L,
      k_hfi = 12L,
      k_season = 8L,
      k_interact = c(12L, 8L),
      rho_value = 0.60
    )
  ),
  
  tar_target(
    hfi_hr_summer_noAR,
    fit_hfi_final(
      hfi_hr_summer_data,
      model_id = hfi_hr_summer_selection$best_model_name,
      k_hour = 12L,
      k_hfi = 12L,
      k_season = 8L,
      k_interact = c(12L, 8L),
      rho_value = 0
    )
  ),
  
  ## 2.2.1 Validation and model diagnostics ----------------------------------
  
  tar_target(
    hfi_hr_summer_validation,
    validate_hfi_model(
      hfi_hr_summer_final,
      hfi_hr_summer_noAR,
      hfi_hr_summer_data,
      response = "HR"
    )
  ),
  
  tar_target(
    hfi_hr_summer_diagnostic_files,
    save_hfi_diagnostics(
      hfi_hr_summer_final,
      hfi_hr_summer_validation,
      response = "HR",
      season = "Summer"
    ),
    format = "file"
  ),
  
  ## 2.2.2 Standardised predictions and simulated metrics -------------------
  
  tar_target(
    hfi_hr_summer_predictions,
    predict_hfi_diel(hfi_hr_summer_final, hfi_hr_summer_data)
  ),
  
  tar_target(
    hfi_hr_summer_metrics,
    simulate_hfi_metrics(
      model = hfi_hr_summer_final,
      prediction = hfi_hr_summer_predictions,
      n_draws = 2000L,
      seed = 12345L
    )
  ),
  
  ## 2.2.3 Descriptive observations for supplement -------------------------
  
  tar_target(
    hfi_hr_summer_observed,
    prepare_hfi_plot_observations(
      dat = hfi_hr_summer_data,
      model = hfi_hr_summer_final,
      prediction = hfi_hr_summer_predictions
    )
  ),
  
  ## 2.3 Winter: data and ML model selection --------------------------
  
  tar_target(
    hfi_hr_winter_data,
    prepare_hfi_model_data(hr_hfi, "HR", "Winter")
  ),
  
  tar_target(
    hfi_hr_winter_selection,
    fit_hfi_selection(hfi_hr_winter_data, k = 6L)
  ),
  
  # Final basis dimensions and AR(1) rho are response/season-specific.
  # The no-AR comparison differs only in rho, not in model structure or k.
  
  tar_target(
    hfi_hr_winter_final,
    fit_hfi_final(
      hfi_hr_winter_data,
      model_id = hfi_hr_winter_selection$best_model_name,
      k_hour = 8L,
      k_hfi = 8L,
      k_season = 6L,
      k_interact = c(8L, 6L),
      rho_value = 0.62
    )
  ),
  
  tar_target(
    hfi_hr_winter_noAR,
    fit_hfi_final(
      hfi_hr_winter_data,
      model_id = hfi_hr_winter_selection$best_model_name,
      k_hour = 8L,
      k_hfi = 8L,
      k_season = 6L,
      k_interact = c(8L, 6L),
      rho_value = 0
    )
  ),
  
  ## 2.3.1 Validation and model diagnostics ----------------------------------
  
  tar_target(
    hfi_hr_winter_validation,
    validate_hfi_model(
      hfi_hr_winter_final,
      hfi_hr_winter_noAR,
      hfi_hr_winter_data,
      response = "HR"
    )
  ),
  
  tar_target(
    hfi_hr_winter_diagnostic_files,
    save_hfi_diagnostics(
      hfi_hr_winter_final,
      hfi_hr_winter_validation,
      response = "HR",
      season = "Winter"
    ),
    format = "file"
  ),
  
  ## 2.3.2 Standardised predictions and simulated metrics -------------------
  
  tar_target(
    hfi_hr_winter_predictions,
    predict_hfi_diel(hfi_hr_winter_final, hfi_hr_winter_data)
  ),
  
  tar_target(
    hfi_hr_winter_metrics,
    simulate_hfi_metrics(
      model = hfi_hr_winter_final,
      prediction = hfi_hr_winter_predictions,
      n_draws = 2000L,
      seed = 12345L
    )
  ),
  
  ## 2.3.3 Descriptive observations for supplement -------------------------
  
  tar_target(
    hfi_hr_winter_observed,
    prepare_hfi_plot_observations(
      dat = hfi_hr_winter_data,
      model = hfi_hr_winter_final,
      prediction = hfi_hr_winter_predictions
    )
  ),
  
  # 3. Rumen temperature ------------------------------------------------
  
  ## 3.1 HFI class coverage (descriptive animal-day counts) ------------------
  
  tar_target(
    hfi_tb_support,
    summarise_hfi_support(tb_hfi)
  ),
  
  ## 3.2 Summer: data and ML model selection --------------------------
  
  tar_target(
    hfi_tb_summer_data,
    prepare_hfi_model_data(tb_hfi, "TB", "Summer")
  ),
  
  tar_target(
    hfi_tb_summer_selection,
    fit_hfi_selection(hfi_tb_summer_data, k = 6L)
  ),
  
  # Final basis dimensions and AR(1) rho are response/season-specific.
  # The no-AR comparison differs only in rho, not in model structure or k.
  
  tar_target(
    hfi_tb_summer_final,
    fit_hfi_final(
      hfi_tb_summer_data,
      model_id = hfi_tb_summer_selection$best_model_name,
      k_hour = 12L,
      k_hfi = 12L,
      k_season = 8L,
      k_interact = c(12L, 8L),
      rho_value = 0.73
    )
  ),
  
  tar_target(
    hfi_tb_summer_noAR,
    fit_hfi_final(
      hfi_tb_summer_data,
      model_id = hfi_tb_summer_selection$best_model_name,
      k_hour = 12L,
      k_hfi = 12L,
      k_season = 8L,
      k_interact = c(12L, 8L),
      rho_value = 0
    )
  ),
  
  ## 3.2.1 Validation and model diagnostics ----------------------------------
  
  tar_target(
    hfi_tb_summer_validation,
    validate_hfi_model(
      hfi_tb_summer_final,
      hfi_tb_summer_noAR,
      hfi_tb_summer_data,
      response = "TB"
    )
  ),
  
  tar_target(
    hfi_tb_summer_diagnostic_files,
    save_hfi_diagnostics(
      hfi_tb_summer_final,
      hfi_tb_summer_validation,
      response = "TB",
      season = "Summer"
    ),
    format = "file"
  ),
  
  ## 3.2.2 Standardised predictions and simulated metrics -------------------
  
  tar_target(
    hfi_tb_summer_predictions,
    predict_hfi_diel(hfi_tb_summer_final, hfi_tb_summer_data)
  ),
  
  tar_target(
    hfi_tb_summer_metrics,
    simulate_hfi_metrics(
      model = hfi_tb_summer_final,
      prediction = hfi_tb_summer_predictions,
      n_draws = 2000L,
      seed = 12345L
    )
  ),
  
  ## 3.2.3 Descriptive observations for supplement -------------------------
  
  tar_target(
    hfi_tb_summer_observed,
    prepare_hfi_plot_observations(
      dat = hfi_tb_summer_data,
      model = hfi_tb_summer_final,
      prediction = hfi_tb_summer_predictions
    )
  ),
  
  ## 3.3 Winter: data and ML model selection --------------------------
  
  tar_target(
    hfi_tb_winter_data,
    prepare_hfi_model_data(tb_hfi, "TB", "Winter")
  ),
  
  tar_target(
    hfi_tb_winter_selection,
    fit_hfi_selection(hfi_tb_winter_data, k = 6L)
  ),
  
  # Final basis dimensions and AR(1) rho are response/season-specific.
  # The no-AR comparison differs only in rho, not in model structure or k.
  
  tar_target(
    hfi_tb_winter_final,
    fit_hfi_final(
      hfi_tb_winter_data,
      model_id = hfi_tb_winter_selection$best_model_name,
      k_hour = 8L,
      k_hfi = 8L,
      k_season = 6L,
      k_interact = c(8L, 6L),
      rho_value = 0.62
    )
  ),
  
  tar_target(
    hfi_tb_winter_noAR,
    fit_hfi_final(
      hfi_tb_winter_data,
      model_id = hfi_tb_winter_selection$best_model_name,
      k_hour = 8L,
      k_hfi = 8L,
      k_season = 6L,
      k_interact = c(8L, 6L),
      rho_value = 0
    )
  ),
  
  ## 3.3.1 Validation and model diagnostics ----------------------------------
  
  tar_target(
    hfi_tb_winter_validation,
    validate_hfi_model(
      hfi_tb_winter_final,
      hfi_tb_winter_noAR,
      hfi_tb_winter_data,
      response = "TB"
    )
  ),
  
  tar_target(
    hfi_tb_winter_diagnostic_files,
    save_hfi_diagnostics(
      hfi_tb_winter_final,
      hfi_tb_winter_validation,
      response = "TB",
      season = "Winter"
    ),
    format = "file"
  ),
  
  ## 3.3.2 Standardised predictions and simulated metrics -------------------
  
  tar_target(
    hfi_tb_winter_predictions,
    predict_hfi_diel(hfi_tb_winter_final, hfi_tb_winter_data)
  ),
  
  tar_target(
    hfi_tb_winter_metrics,
    simulate_hfi_metrics(
      model = hfi_tb_winter_final,
      prediction = hfi_tb_winter_predictions,
      n_draws = 2000L,
      seed = 12345L
    )
  ),
  
  ## 3.3.3 Descriptive observations for supplement -------------------------
  
  tar_target(
    hfi_tb_winter_observed,
    prepare_hfi_plot_observations(
      dat = hfi_tb_winter_data,
      model = hfi_tb_winter_final,
      prediction = hfi_tb_winter_predictions
    )
  ),
  
  # 4. Activity ------------------------------------------------
  
  ## 4.1 HFI class coverage (descriptive animal-day counts) ------------------
  
  tar_target(
    hfi_activity_support,
    summarise_hfi_support(act_hfi)
  ),
  
  ## 4.2 Summer: data and ML model selection --------------------------
  
  tar_target(
    hfi_activity_summer_data,
    prepare_hfi_model_data(act_hfi, "activity", "Summer")
  ),
  
  tar_target(
    hfi_activity_summer_selection,
    fit_hfi_selection(hfi_activity_summer_data, k = 6L)
  ),
  
  # Final basis dimensions and AR(1) rho are response/season-specific.
  # The no-AR comparison differs only in rho, not in model structure or k.
  
  tar_target(
    hfi_activity_summer_final,
    fit_hfi_final(
      hfi_activity_summer_data,
      model_id = hfi_activity_summer_selection$best_model_name,
      k_hour = 12L,
      k_hfi = 12L,
      k_season = 8L,
      k_interact = c(12L, 8L),
      rho_value = 0.20
    )
  ),
  
  tar_target(
    hfi_activity_summer_noAR,
    fit_hfi_final(
      hfi_activity_summer_data,
      model_id = hfi_activity_summer_selection$best_model_name,
      k_hour = 12L,
      k_hfi = 12L,
      k_season = 8L,
      k_interact = c(12L, 8L),
      rho_value = 0
    )
  ),
  
  ## 4.2.1 Validation and model diagnostics ----------------------------------
  
  tar_target(
    hfi_activity_summer_validation,
    validate_hfi_model(
      hfi_activity_summer_final,
      hfi_activity_summer_noAR,
      hfi_activity_summer_data,
      response = "activity"
    )
  ),
  
  tar_target(
    hfi_activity_summer_diagnostic_files,
    save_hfi_diagnostics(
      hfi_activity_summer_final,
      hfi_activity_summer_validation,
      response = "activity",
      season = "Summer"
    ),
    format = "file"
  ),
  
  ## 4.2.2 Standardised predictions and simulated metrics -------------------
  
  tar_target(
    hfi_activity_summer_predictions,
    predict_hfi_diel(hfi_activity_summer_final, hfi_activity_summer_data)
  ),
  
  tar_target(
    hfi_activity_summer_metrics,
    simulate_hfi_metrics(
      model = hfi_activity_summer_final,
      prediction = hfi_activity_summer_predictions,
      n_draws = 2000L,
      seed = 12345L
    )
  ),
  
  ## 4.2.3 Descriptive observations for supplement -------------------------
  
  tar_target(
    hfi_activity_summer_observed,
    prepare_hfi_plot_observations(
      dat = hfi_activity_summer_data,
      model = hfi_activity_summer_final,
      prediction = hfi_activity_summer_predictions
    )
  ),
  
  ## 4.3 Winter: data and ML model selection --------------------------
  
  tar_target(
    hfi_activity_winter_data,
    prepare_hfi_model_data(act_hfi, "activity", "Winter")
  ),
  
  tar_target(
    hfi_activity_winter_selection,
    fit_hfi_selection(hfi_activity_winter_data, k = 6L)
  ),
  
  # Final basis dimensions and AR(1) rho are response/season-specific.
  # The no-AR comparison differs only in rho, not in model structure or k.
  
  tar_target(
    hfi_activity_winter_final,
    fit_hfi_final(
      hfi_activity_winter_data,
      model_id = hfi_activity_winter_selection$best_model_name,
      k_hour = 8L,
      k_hfi = 8L,
      k_season = 6L,
      k_interact = c(8L, 6L),
      rho_value = 0.38
    )
  ),
  
  tar_target(
    hfi_activity_winter_noAR,
    fit_hfi_final(
      hfi_activity_winter_data,
      model_id = hfi_activity_winter_selection$best_model_name,
      k_hour = 8L,
      k_hfi = 8L,
      k_season = 6L,
      k_interact = c(8L, 6L),
      rho_value = 0
    )
  ),
  
  ## 4.3.1 Validation and model diagnostics ----------------------------------
  
  tar_target(
    hfi_activity_winter_validation,
    validate_hfi_model(
      hfi_activity_winter_final,
      hfi_activity_winter_noAR,
      hfi_activity_winter_data,
      response = "activity"
    )
  ),
  
  tar_target(
    hfi_activity_winter_diagnostic_files,
    save_hfi_diagnostics(
      hfi_activity_winter_final,
      hfi_activity_winter_validation,
      response = "activity",
      season = "Winter"
    ),
    format = "file"
  ),
  
  ## 4.3.2 Standardised predictions and simulated metrics -------------------
  
  tar_target(
    hfi_activity_winter_predictions,
    predict_hfi_diel(hfi_activity_winter_final, hfi_activity_winter_data)
  ),
  
  tar_target(
    hfi_activity_winter_metrics,
    simulate_hfi_metrics(
      model = hfi_activity_winter_final,
      prediction = hfi_activity_winter_predictions,
      n_draws = 2000L,
      seed = 12345L
    )
  ),
  
  ## 4.3.3 Descriptive observations for supplement -------------------------
  
  tar_target(
    hfi_activity_winter_observed,
    prepare_hfi_plot_observations(
      dat = hfi_activity_winter_data,
      model = hfi_activity_winter_final,
      prediction = hfi_activity_winter_predictions
    )
  ),
  
  # 5. Pooled HFI/feeding association -----------------------------------------
  # One descriptive 2-by-2 table per season from the shared model_input.
  
  tar_target(
    hfi_feeding_pooled_association,
    pooled_hfi_feeding_association(model_input)
  ),
  
  # 6. Combined six-panel manuscript and supplementary figures ----------------
  # Main: standardised model curves with pointwise 95% intervals.
  # Supplement: the SAME curves with descriptive observations in the background.
  # There are no separate contrast, residual or single-panel figure targets.
  
  tar_target(
    hfi_combined_main_figure,
    make_hfi_combined_figure(
      predictions = list(
        activity_summer = hfi_activity_summer_predictions,
        activity_winter = hfi_activity_winter_predictions,
        hr_summer = hfi_hr_summer_predictions,
        hr_winter = hfi_hr_winter_predictions,
        tb_summer = hfi_tb_summer_predictions,
        tb_winter = hfi_tb_winter_predictions
      )
    )
  ),
  
  tar_target(
    hfi_combined_supplement_figure,
    make_hfi_combined_figure(
      predictions = list(
        activity_summer = hfi_activity_summer_predictions,
        activity_winter = hfi_activity_winter_predictions,
        hr_summer = hfi_hr_summer_predictions,
        hr_winter = hfi_hr_winter_predictions,
        tb_summer = hfi_tb_summer_predictions,
        tb_winter = hfi_tb_winter_predictions
      ),
      observations = list(
        activity_summer = hfi_activity_summer_observed,
        activity_winter = hfi_activity_winter_observed,
        hr_summer = hfi_hr_summer_observed,
        hr_winter = hfi_hr_winter_observed,
        tb_summer = hfi_tb_summer_observed,
        tb_winter = hfi_tb_winter_observed
      )
    )
  ),
  
  tar_target(
    hfi_combined_main_files,
    save_hfi_combined_figure(hfi_combined_main_figure, "main"),
    format = "file"
  ),
  
  tar_target(
    hfi_combined_supplement_files,
    save_hfi_combined_figure(hfi_combined_supplement_figure, "supplement"),
    format = "file"
  )
)
