# Run from the RStudio project root with targets::tar_make().
# This is the inventory/retention stage only: no GAMs are fitted yet.

library(targets)

# used packages
tar_option_set(
  packages = c(
    "dplyr",
    "tidyr",
    "purrr",
    "readr",
    "tibble",
    "lubridate",
    "mgcv",
    "ggplot2",
    "patchwork"
  )
)

# load all R scripts in R/
tar_source("R")


list(
  # Tracking a file target makes changes to the dataset invalidate summaries.
  tar_target(input_file, "data/final_df.rds", format = "file"),
  tar_target(raw_data, readRDS(input_file)),
  tar_target(data_prepared, prepare_overview_data(raw_data)),
  tar_target(day_coverage, make_day_coverage(data_prepared)),
  tar_target(data_with_coverage, add_day_coverage(data_prepared, day_coverage)),
  tar_target(data_summaries, make_all_summaries(data_with_coverage, day_coverage)),
  tar_target(summary_csvs, write_summary_csvs(data_summaries), format = "file"),
  
  # standardized modelling variables, exact sample counts, preflight QC.
  tar_target(model_input, prepare_model_input(raw_data, data_with_coverage)),
  tar_target(model_sample_sizes, summarise_model_samples(model_input)),
  tar_target(model_input_qc, model_preflight(model_input)),
  tar_target(model_preparation_csvs,
             write_model_preparation_reports(model_sample_sizes, model_input_qc),
             format = "file"),
  
  # Temporal: hourly observations
  tar_target(hr_temporal, make_model_data(model_input, "HR", "temporal")),
  tar_target(tb_temporal, make_model_data(model_input, "TB", "temporal")),
  tar_target(act_temporal, make_model_data(model_input, "activity", "temporal")),
  
  # Seasonal: one median per animal-day
  tar_target(hr_seasonal, make_model_data(model_input, "HR", "seasonal")),
  tar_target(tb_seasonal, make_model_data(model_input, "TB", "seasonal")),
  tar_target(act_seasonal, make_model_data(model_input, "activity", "seasonal")),
  
  # HFI: hourly observations, containing both seasons
  tar_target(hr_hfi, make_hfi_data(model_input, "HR")),
  tar_target(tb_hfi, make_hfi_data(model_input, "TB")),
  tar_target(act_hfi, make_hfi_data(model_input, "activity")),
  
  # create summaries for supplements
  tar_target(sample_support, make_sample_support(list(
      temporal = list(HR = hr_temporal, TB = tb_temporal, activity = act_temporal),
      seasonal = list(HR = hr_seasonal, TB = tb_seasonal, activity = act_seasonal),
      hfi = list(HR = hr_hfi, TB = tb_hfi, activity = act_hfi)))),
  tar_target(sample_support_csv, write_sample_support(sample_support), 
             format = "file"),
  
  # Temporal model selection
  tar_target(temporal_hr_selection, fit_temporal_selection(hr_temporal)),
  tar_target(temporal_tb_selection,fit_temporal_selection(tb_temporal)),
  tar_target(temporal_activity_selection,fit_temporal_selection(act_temporal)),
  
  # activtiy temporal model fitting and validation 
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
  
  # heart rate temporal model fitting and validation 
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
  
  tar_target(
    temporal_hr_annual,
    predict_temporal_annual(
      temporal_hr_final,
      hr_temporal
    )
  ),
  
  tar_target(
    temporal_hr_metrics,
    extract_temporal_metrics(temporal_hr_annual, "HR")
  ),
  
  # body temp temporal model fitting and validation 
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
  
  tar_target(
    temporal_tb_annual,
    predict_temporal_annual(
      temporal_tb_final,
      tb_temporal
    )
  ),
  
  tar_target(temporal_tb_metrics,extract_temporal_metrics(temporal_tb_annual, "TB")),
  
  # plot common temporal figure
  tar_target(temporal_annual_figure,make_temporal_annual_figure(temporal_hr_metrics,
      temporal_tb_metrics)),
  tar_target(temporal_annual_files, save_temporal_annual_figure(temporal_annual_figure),
    format = "file")
)
