# =============================================================================
# DATA SUMMARY AND QUALITY CHECKS
# =============================================================================
# Describe study populations and the datasets used in the models.
# Report potential data-quality issues and export the summary tables.

# 1. Study population overview ----------------------------------------------

make_population_overview <- function(daily) {
  
  feeding_regime <- function(x) {
    x <- unique(x[x %in% c("yes", "no")])
    
    if (length(x) == 2) return("both")
    if (length(x) == 1) return(x)
    NA_character_
  }
  
  safe_range <- function(x, fun) {
    x <- x[is.finite(x)]
    if (length(x) == 0) return(NA_real_)
    fun(x)
  }
  
  daily |>
    dplyr::group_by(population) |>
    dplyr::summarise(
      n_animals = dplyr::n_distinct(ID),
      n_females = dplyr::n_distinct(ID[sex %in% "f"]),
      n_males = dplyr::n_distinct(ID[sex %in% "m"]),
      
      first_year = min(year),
      last_year = max(year),
      n_animal_days = dplyr::n(),
      
      winter_feeding = feeding_regime(winter_feeding),
      
      hfi_median = safe_median(daily_hfi),
      hfi_min = safe_range(daily_hfi, min),
      hfi_max = safe_range(daily_hfi, max),
      
      HR_days_available = sum(HR_records > 0),
      HR_days_4_quarters = sum(HR_quarters == 4),
      
      TB_days_available = sum(TB_records > 0),
      TB_days_4_quarters = sum(TB_quarters == 4),
      
      activity_days_available = sum(activity_records > 0),
      activity_days_4_quarters = sum(activity_quarters == 4),
      
      .groups = "drop"
    )
}

# 2. Sample sizes of the analysis datasets ----------------------------------

# Summarise the existing analysis datasets by response, season and sex.
make_sample_support <- function(datasets) {
  purrr::imap_dfr(datasets, function(responses, analysis) {
    purrr::imap_dfr(responses, function(dat, response) {
      dat |>
        dplyr::mutate(
          sex = dplyr::if_else(
            as.character(sex) %in% c("f", "m"),
            as.character(sex), "Unknown"
          ),
          season = if (analysis == "hfi") as.character(season) else "Full year"
        ) |>
        dplyr::group_by(season, sex) |>
        dplyr::summarise(
          n_animals = dplyr::n_distinct(ID),
          n_records = dplyr::n(),
          n_animal_days = dplyr::n_distinct(population, ID, date),
          n_populations = dplyr::n_distinct(population),
          first_date = min(date),
          last_date = max(date),
          .groups = "drop"
        ) |>
        dplyr::mutate(
          analysis = .env$analysis,
          response = .env$response,
          .before = 1
        )
    })
  })
}

# 3. Data quality checks ----------------------------------------------------

# Report missing or invalid values without removing records.
model_preflight <- function(model_input) {
  valid_times <- !is.na(model_input$ID) & !is.na(model_input$datetime)
  valid_keys <- model_input[which(valid_times), , drop = FALSE]
  duplicate_n <- nrow(valid_keys) -
    nrow(dplyr::distinct(valid_keys, ID, datetime))
  tibble::tibble(
    n_input_records = nrow(model_input),
    missing_datetime = sum(is.na(model_input$datetime)),
    non_normalized_leap_days = sum(is.na(model_input$doy) &
                                     !is.na(model_input$date)),
    duplicated_ID_datetime = duplicate_n,
    missing_season = sum(is.na(model_input$season)),
    missing_daily_HFI = sum(!is.finite(model_input$daily_hfi)),
    HFI_out_of_range = sum(is.finite(model_input$daily_hfi) &
                             (model_input$daily_hfi < 0 | model_input$daily_hfi > 50))
  )
}

# 4. Export summary tables --------------------------------------------------

# Write one CSV per named summary table.
write_summary_csvs <- function(summaries, folder = "outputs/data_summary") {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  files <- file.path(folder, paste0(names(summaries), ".csv"))
  for (i in seq_along(summaries)) {
    readr::write_csv(summaries[[i]], files[[i]], na = "")
  }
  unname(files)
}
