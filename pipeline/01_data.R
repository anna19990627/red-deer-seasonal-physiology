# =============================================================================
# 01 | SHARED DATA AND SAMPLE SUPPORT
# =============================================================================
# Prepare hourly model input, summarise sampling coverage and export data checks.
# Analysis datasets are defined in pipeline modules 02–04.
# Sourced by _targets.R; dependencies determine execution order.

data_targets <- list(
  
  # 1. Input file and raw data -------------------------------------------
  
  tar_target(
    input_file,
    "data/final_df.rds",
    format = "file"
  ),
  
  tar_target(
    raw_data,
    readRDS(input_file)
  ),
  
  # 2. Shared model input ------------------------------------------------
  
  tar_target(
    data_prepared,
    prepare_hourly_data(raw_data)
  ),
  
  tar_target(
    day_coverage,
    make_day_coverage(data_prepared)
  ),
  
  tar_target(
    model_input,
    prepare_model_input(data_prepared, day_coverage)
  ),
  
  # 3. Data summaries and quality checks --------------------------------
  
  tar_target(
    model_input_qc,
    model_preflight(model_input)
  ),
  
  # Summarise sampling effort in the final analysis datasets.
  tar_target(
    sample_support,
    make_sample_support(
      list(
        temporal = list(HR = hr_temporal, TB = tb_temporal),
        seasonal = list(HR = hr_seasonal, TB = tb_seasonal,
                        activity = act_seasonal, activity_max = act_max_seasonal),
        hfi = list(HR = hr_hfi, TB = tb_hfi, activity = act_hfi)
      )
    )
  ),
  
  # Combine descriptive summaries and quality checks for reporting.
  tar_target(
    data_summaries,
    list(
      population_overview = make_population_overview(day_coverage),
      analysis_sample_support = sample_support,
      model_input_preflight = model_input_qc
    )
  ),
  
  tar_target(
    summary_csvs,
    write_summary_csvs(data_summaries),
    format = "file"
  )
  
)
