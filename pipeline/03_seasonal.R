# =============================================================================
# 03 | SEASONAL MODULATION
# =============================================================================
# Fit seasonal models to daily summaries and predict annual trajectories for
# feeding regimes and sexes, standardised over the other groups.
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
  ),
  
  tar_target(
    act_max_seasonal,
    make_model_data(model_input, "activity", "seasonal",
      daily_stat = "max", min_hours = 20L)
  ),
  
  # 2. Activity --------------------------------------------------------
  
  ## 2.1 Activity: ML candidate selection ---------------------------------
  
  tar_target(
    seasonal_activity_selection,
    fit_seasonal_selection(act_seasonal)
  ),
  
  tar_target(
    seasonal_activity_max_selection,
    fit_seasonal_selection(act_max_seasonal)
  ),
  
  ## 2.2 Activity: final and matched no-AR fits ---------------------------
  
  tar_target(
    seasonal_activity_final,
    fit_seasonal_final(
      act_seasonal,
      model_id = seasonal_activity_selection$best_model_name,
      k_doy = 12,
      k_feeding = 12,
      k_sex = 12,
      k_pop = 6,
      rho_value = 0.3
    )
  ),
  
  tar_target(
    seasonal_activity_noAR,
    fit_seasonal_final(
      act_seasonal,
      model_id = seasonal_activity_selection$best_model_name,
      k_doy = 12,
      k_feeding = 12,
      k_sex = 12,
      k_pop = 6,
      rho_value = 0
    )
  ),
  
  tar_target(
    seasonal_activity_max_final,
    fit_seasonal_final(
      act_max_seasonal,
      model_id = seasonal_activity_max_selection$best_model_name,
      k_doy = 12,
      k_feeding = 12,
      k_sex = 12,
      k_pop = 6,
      rho_value = 0.5
    )
  ),
  
  tar_target(
    seasonal_activity_max_noAR,
    fit_seasonal_final(
      act_max_seasonal,
      model_id = seasonal_activity_max_selection$best_model_name,
      k_doy = 12,
      k_feeding = 12,
      k_sex = 12,
      k_pop = 6,
      rho_value = 0
    )
  ),
  
  ## 2.3 Activity: validation and diagnostic files ------------------------
  
  tar_target(
    seasonal_activity_validation,
    validate_seasonal_model(
      seasonal_activity_final,
      seasonal_activity_noAR,
      act_seasonal,
      response = "activity"
    )
  ),
  
  tar_target(
    seasonal_activity_diagnostic_files,
    save_seasonal_diagnostics(
      seasonal_activity_final,
      seasonal_activity_validation,
      response = "activity"
    ),
    format = "file"
  ),
  
  tar_target(
    seasonal_activity_max_validation,
    validate_seasonal_model(
      seasonal_activity_max_final,
      seasonal_activity_max_noAR,
      act_max_seasonal,
      response = "activity"
    )
  ),
  
  tar_target(
    seasonal_activity_max_diagnostic_files,
    save_seasonal_diagnostics(
      seasonal_activity_max_final,
      seasonal_activity_max_validation,
      response = "activity_max"
    ),
    format = "file"
  ),
  
  ## 2.4 Activity: annual predictions and metrics -----------------------
  
  tar_target(
    seasonal_activity_annual,
    predict_seasonal_annual(
      seasonal_activity_final,
      act_seasonal
    )
  ),
  
  tar_target(
    seasonal_activity_max_annual,
    predict_seasonal_annual(
      seasonal_activity_max_final,
      act_max_seasonal
    )
  ),
  
  tar_target(
    seasonal_activity_metrics,
    extract_seasonal_metrics(seasonal_activity_annual, "activity")
  ),
  
  tar_target(
    seasonal_activity_intervals,
    simulate_seasonal_metrics(
      seasonal_activity_final, act_seasonal, seasonal_activity_metrics,
      response = "activity"
    )
  ),
  
  tar_target(
    seasonal_activity_max_metrics,
    extract_seasonal_metrics(
      seasonal_activity_max_annual,
      "activity"
    )
  ),
  
  tar_target(
    seasonal_activity_max_intervals,
    simulate_seasonal_metrics(
      seasonal_activity_max_final,
      act_max_seasonal,
      seasonal_activity_max_metrics,
      response = "activity"
    )
  ),
  
  # 3. Stationary heart rate -------------------------------------------
  
  ## 3.1 Stationary heart rate: ML candidate selection --------------------
  
  tar_target(
    seasonal_hr_selection,
    fit_seasonal_selection(
      hr_seasonal,
      family = mgcv::scat
    )
  ),
  
  ## 3.2 Stationary heart rate: final and matched no-AR fits --------------
  
  tar_target(
    seasonal_hr_final,
    fit_seasonal_final(
      hr_seasonal,
      model_id = seasonal_hr_selection$best_model_name,
      k_doy = 12,
      k_feeding = 12,
      k_sex = 12,
      k_pop = 6,
      rho_value = 0.7,
      family = mgcv::scat
    )
  ),
  
  tar_target(
    seasonal_hr_noAR,
    fit_seasonal_final(
      hr_seasonal,
      model_id = seasonal_hr_selection$best_model_name,
      k_doy = 12,
      k_feeding = 12,
      k_sex = 12,
      k_pop = 6,
      rho_value = 0,
      family = mgcv::scat
    )
  ),
  
  ## 3.3 Stationary heart rate: validation and diagnostic files -----------
  
  tar_target(
    seasonal_hr_validation,
    validate_seasonal_model(
      seasonal_hr_final,
      seasonal_hr_noAR,
      hr_seasonal,
      response = "hr"
    )
  ),
  
  tar_target(
    seasonal_hr_diagnostic_files,
    save_seasonal_diagnostics(
      seasonal_hr_final,
      seasonal_hr_validation,
      response = "hr"
    ),
    format = "file"
  ),
  
  ## 3.4 Stationary heart rate: annual predictions and metrics ------------
  
  tar_target(
    seasonal_hr_annual,
    predict_seasonal_annual(seasonal_hr_final, hr_seasonal)
  ),
  
  tar_target(
    seasonal_hr_metrics,
    extract_seasonal_metrics(seasonal_hr_annual, "HR")
  ),
  
  tar_target(
    seasonal_hr_intervals,
    simulate_seasonal_metrics(
      seasonal_hr_final,
      hr_seasonal,
      seasonal_hr_metrics,
      response = "HR"
    )
  ),
  
  # 4. Rumen temperature -----------------------------------------------
  
  ## 4.1 Rumen temperature: ML candidate selection ------------------------
  
  tar_target(
    seasonal_tb_selection,
    fit_seasonal_selection(
      tb_seasonal,
      family = mgcv::scat
    )
  ),
  
  ## 4.2 Rumen temperature: final and matched no-AR fits ------------------
  
  tar_target(
    seasonal_tb_final,
    fit_seasonal_final(
      tb_seasonal,
      model_id = seasonal_tb_selection$best_model_name,
      k_doy = 12,
      k_feeding = 12,
      k_sex = 12,
      k_pop = 6,
      rho_value = 0.5,
      family = mgcv::scat
    )
  ),
  
  tar_target(
    seasonal_tb_noAR,
    fit_seasonal_final(
      tb_seasonal,
      model_id = seasonal_tb_selection$best_model_name,
      k_doy = 12,
      k_feeding = 12,
      k_sex = 12,
      k_pop = 6,
      rho_value = 0,
      family = mgcv::scat
    )
  ),
  
  ## 4.3 Rumen temperature: validation and diagnostic files ---------------
  
  tar_target(
    seasonal_tb_validation,
    validate_seasonal_model(
      seasonal_tb_final,
      seasonal_tb_noAR,
      tb_seasonal,
      response = "tb"
    )
  ),
  
  tar_target(
    seasonal_tb_diagnostic_files,
    save_seasonal_diagnostics(
      seasonal_tb_final,
      seasonal_tb_validation,
      response = "tb"
    ),
    format = "file"
  ),
  
  ## 4.4 Rumen temperature: annual predictions and metrics ----------------
  
  tar_target(
    seasonal_tb_annual,
    predict_seasonal_annual(seasonal_tb_final, tb_seasonal)
  ),
  
  tar_target(
    seasonal_tb_metrics,
    extract_seasonal_metrics(seasonal_tb_annual, "TB")
  ),
  
  tar_target(
    seasonal_tb_intervals,
    simulate_seasonal_metrics(
      seasonal_tb_final,
      tb_seasonal,
      seasonal_tb_metrics,
      response = "TB"
    )
  ),
  
  # 5. Standardised feeding figures ---------------------------------------
  
  tar_target(
    seasonal_hr_feeding_all_plot,
    plot_seasonal_annual(
      seasonal_hr_annual, "feeding_all", "Heart rate (bpm)"
    )
  ),
  
  tar_target(
    seasonal_tb_feeding_all_plot,
    plot_seasonal_annual(
      seasonal_tb_annual, "feeding_all", "Rumen temperature (°C)"
    )
  ),
  
  tar_target(
    seasonal_hr_feeding_all_contrast_plot,
    plot_seasonal_contrast(
      seasonal_hr_annual, "feeding_all", "Fed - unfed (bpm)"
    )
  ),
  
  tar_target(
    seasonal_tb_feeding_all_contrast_plot,
    plot_seasonal_contrast(
      seasonal_tb_annual, "feeding_all", "Fed - unfed (°C)"
    )
  ),
  
  tar_target(
    seasonal_annual_figure,
    make_seasonal_annual_figure(
      seasonal_hr_metrics, seasonal_tb_metrics, focal = "feeding_all"
    )
  ),
  
  tar_target(
    seasonal_annual_files,
    save_seasonal_annual_figure(
      seasonal_annual_figure,
      stem = "seasonal_feeding_all_populations_HR_TB"
    ),
    format = "file"
  ),
  
  # 6. Standardised sex figures -------------------------------------------
  
  tar_target(
    seasonal_sex_figure,
    make_seasonal_annual_figure(
      seasonal_hr_metrics,
      seasonal_tb_metrics,
      focal = "sex_all"
    )
  ),
  
  tar_target(
    seasonal_sex_files,
    save_seasonal_annual_figure(
      seasonal_sex_figure,
      stem = "seasonal_sex_all_populations_HR_TB"
    ),
    format = "file"
  ),
  
  # 7. Standardised sex curves with model-adjusted observations ------------
  
  tar_target(
    seasonal_hr_sex_supp_plot,
    plot_seasonal_standardised_supplement(
      dat = hr_seasonal,
      model = seasonal_hr_final,
      annual = seasonal_hr_annual,
      focal = "sex_all",
      y_label = "Heart rate (bpm)"
    )
  ),
  
  tar_target(
    seasonal_tb_sex_supp_plot,
    plot_seasonal_standardised_supplement(
      dat = tb_seasonal,
      model = seasonal_tb_final,
      annual = seasonal_tb_annual,
      focal = "sex_all",
      y_label = "Rumen temperature (°C)"
    )
  ),
  
  tar_target(
    seasonal_activity_sex_supp_plot,
    plot_seasonal_standardised_supplement(
      dat = act_seasonal,
      model = seasonal_activity_final,
      annual = seasonal_activity_annual,
      focal = "sex_all",
      y_label = "Activity (%)"
    )
  ),
  
  tar_target(
    seasonal_activity_max_sex_supp_plot,
    plot_seasonal_standardised_supplement(
      dat = act_max_seasonal,
      model = seasonal_activity_max_final,
      annual = seasonal_activity_max_annual,
      focal = "sex_all",
      y_label = "Peak daily activity (%)"
    )
  ),
  
  # 8. Standardised feeding curves with model-adjusted observations --------
  
  tar_target(
    seasonal_hr_feeding_supp_plot,
    plot_seasonal_standardised_supplement(
      dat = hr_seasonal,
      model = seasonal_hr_final,
      annual = seasonal_hr_annual,
      focal = "feeding_all",
      y_label = "Heart rate (bpm)"
    )
  ),
  
  tar_target(
    seasonal_tb_feeding_supp_plot,
    plot_seasonal_standardised_supplement(
      dat = tb_seasonal,
      model = seasonal_tb_final,
      annual = seasonal_tb_annual,
      focal = "feeding_all",
      y_label = "Rumen temperature (°C)"
    )
  ),
  
  tar_target(
    seasonal_activity_feeding_supp_plot,
    plot_seasonal_standardised_supplement(
      dat = act_seasonal,
      model = seasonal_activity_final,
      annual = seasonal_activity_annual,
      focal = "feeding_all",
      y_label = "Activity (%)"
    )
  )
)
