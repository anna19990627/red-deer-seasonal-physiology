# =============================================================================
# 01 | SHARED DATA AND SAMPLE SUPPORT
# =============================================================================
# Shared input, coverage, inventory, preflight and reporting.
# The final support table refers to analysis datasets declared in modules 02-04.
# Dependencies, not source-file order, determine execution order.
# Sourced by _targets.R. Do not run this as an independent pipeline.
# Functions used in this pipeline can be found in R/data_summary.R (sections 1,2,4)
# and R/data_preparation.R (sections 3)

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

  # 2. Inventory and four-quarter coverage -------------------------------

  tar_target(
    data_prepared,
    prepare_overview_data(raw_data)
  ),

  tar_target(
    day_coverage,
    make_day_coverage(data_prepared)
  ),

  tar_target(
    data_with_coverage,
    add_day_coverage(data_prepared, day_coverage)
  ),

  tar_target(
    data_summaries,
    make_all_summaries(data_with_coverage, day_coverage)
  ),

  tar_target(
    summary_csvs,
    write_summary_csvs(data_summaries),
    format = "file"
  ),

  # 3. Standardised model input and preflight ----------------------------

  tar_target(
    model_input,
    prepare_model_input(raw_data, data_with_coverage)
  ),

  tar_target(
    model_sample_sizes,
    summarise_model_samples(model_input)
  ),

  tar_target(
    model_input_qc,
    model_preflight(model_input)
  ),

  tar_target(
    model_preparation_csvs,
    write_model_preparation_reports(model_sample_sizes, model_input_qc),
    format = "file"
  ),

  # 4. Compact support for all analysis branches -------------------------

  tar_target(
    sample_support,
    make_sample_support(
      list(
        temporal = list(HR = hr_temporal, TB = tb_temporal),
        seasonal = list(HR = hr_seasonal, TB = tb_seasonal, activity = act_seasonal,
                        activity_max = act_max_seasonal),
        hfi = list(HR = hr_hfi, TB = tb_hfi, activity = act_hfi)
      )
    )
  ),

  tar_target(
    sample_support_csv,
    write_sample_support(sample_support),
    format = "file"
  )

)
