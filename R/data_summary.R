# =============================================================================
# DATA INVENTORY AND SAMPLE SUPPORT
# =============================================================================
# Input: prepared hourly records in data/final_df.rds.
# Describe the available data and assess data quality
# Preliminary retention counts describe hourly eligibility, not final daily model rows.
# Use sample_support and model_sample_sizes for final analysis-specific sample sizes.

# 0. Response definitions ------------------------------------------------------

RESPONSE_COLUMNS <- c(
  HR = "HeartRate_median",
  TB = "BodyTemp_median",
  activity = "ActivityPercent_median"
)

HFI_THRESHOLD <- 6.6

# 1. Small utilities: finite-value median --------------------------
# combines multiple valid numerical measurements into one median value

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) NA_real_ else stats::median(x)
}

# 2. Small utilities: consistent metadata --------------------------
# checks whether categorical metadata are consistent before combining hourly
# data to daily data

unique_or_na <- function(x) {
  x <- unique(as.character(stats::na.omit(x)))
  if (length(x) == 1L) x else NA_character_
}

# 3. Prepared-data inventory ---------------------------------------

prepare_overview_data <- function(raw) {
  
  # Checks the required columns
  required <- c(
    "ID", "population", "sex", "winter_feeding", "date", "Hour",
    "season", "hfi", unname(RESPONSE_COLUMNS)
  )
  missing <- setdiff(required, names(raw))
  if (length(missing)) {
    stop("Missing columns in final_df.rds: ", paste(missing, collapse = ", "))
  }
  
  #Select the relevant columns
  raw <- tibble::as_tibble(raw) |> dplyr::select(dplyr::all_of(required))
  
  # ensure that the columns have the correct data type and value names
  raw |>
    dplyr::mutate(
      ID = as.character(ID),
      population = as.character(population),
      sex = tolower(trimws(as.character(sex))),
      winter_feeding = tolower(trimws(as.character(winter_feeding))),
      date = as.Date(date),
      Hour = as.numeric(as.character(Hour)),
      hfi = as.numeric(as.character(hfi)),
      HeartRate_median = as.numeric(as.character(HeartRate_median)),
      BodyTemp_median = as.numeric(as.character(BodyTemp_median)),
      ActivityPercent_median = as.numeric(as.character(ActivityPercent_median)),
      season = dplyr::case_when(
        tolower(trimws(as.character(season))) == "summer" ~ "Summer",
        tolower(trimws(as.character(season))) == "winter" ~ "Winter",
        TRUE ~ NA_character_
      ),
      year = as.integer(format(date, "%Y")),
      quarter = dplyr::if_else(
        is.finite(Hour) & Hour >= 0 & Hour < 24,
        as.integer(floor(Hour / 6) + 1L),
        NA_integer_
      )
    )
}


# 4. Record-key checks ---------------------------------------------

# checks whether every row can be assigned to an identifiable deer at a valid 
# date and hour
valid_record_key <- function(data) {
  !is.na(data$ID) & nzchar(trimws(data$ID)) &
    !is.na(data$population) & nzchar(trimws(data$population)) &
    !is.na(data$date) &
    is.finite(data$Hour) & data$Hour >= 0 & data$Hour < 24
}


# 5. Response-specific validity ------------------------------------

valid_response <- function(data, response) {
  if (!response %in% names(RESPONSE_COLUMNS)) {
    stop("Unknown response: ", response)
  }
  x <- data[[RESPONSE_COLUMNS[[response]]]]
  valid <- is.finite(x)
  if (response == "activity") valid <- valid & x >= 0 & x <= 100
  valid
}


# 6. Four-quarter sampling coverage --------------------------------

make_day_coverage <- function(data) {
  data[which(valid_record_key(data)), , drop = FALSE] |>
    dplyr::group_by(population, ID, date) |>
    dplyr::summarise(
      year = dplyr::first(year),
      sex = unique_or_na(sex),
      winter_feeding = unique_or_na(winter_feeding),
      season = unique_or_na(season),
      daily_hfi = safe_median(hfi),
      HR_records = sum(is.finite(HeartRate_median)),
      TB_records = sum(is.finite(BodyTemp_median)),
      activity_records = sum(is.finite(ActivityPercent_median) &
                               ActivityPercent_median >= 0 &
                               ActivityPercent_median <= 100),
      HR_quarters = dplyr::n_distinct(quarter[is.finite(HeartRate_median)]),
      TB_quarters = dplyr::n_distinct(quarter[is.finite(BodyTemp_median)]),
      activity_quarters = dplyr::n_distinct(
        quarter[is.finite(ActivityPercent_median) &
                  ActivityPercent_median >= 0 &
                  ActivityPercent_median <= 100]
      ),
      .groups = "drop"
    )
}


# 7. Attach daily coverage to hourly records -----------------------

add_day_coverage <- function(data, daily) {
  if (anyDuplicated(daily[c("population", "ID", "date")])) {
    stop("Daily coverage must have one row per population, individual and date.")
  }
  coverage <- daily |>
    dplyr::select(population, ID, date, daily_hfi,
                  HR_quarters, TB_quarters, activity_quarters)
  dplyr::left_join(data, coverage, by = c("population", "ID", "date"))
}


# 8. Shared eligibility filters; no aggregation --------------------

filter_model_data <- function(data, response,
                              analysis = c("temporal", "seasonal", "hfi"),
                              season = NULL) {
  analysis <- match.arg(analysis)
  if (!response %in% names(RESPONSE_COLUMNS)) {
    stop("Unknown response: ", response)
  }

  keep <- valid_record_key(data) & valid_response(data, response) &
    !is.na(data[[paste0(response, "_quarters")]]) &
    data[[paste0(response, "_quarters")]] == 4L

  if (analysis == "seasonal") {
    keep <- keep & data$sex %in% c("f", "m") &
      data$winter_feeding %in% c("yes", "no")
  }
  if (analysis == "hfi") {
    if (!identical(season, "Summer") && !identical(season, "Winter")) {
      stop("HFI analysis requires season = 'Summer' or 'Winter'.")
    }
    # Fixed sex adjustment in every HFI candidate was explicitly requested.
    # Keep identical complete-case rows across M0-M2; coverage is retested later.
    keep <- keep & data$season == season & is.finite(data$daily_hfi) &
      data$sex %in% c("f", "m")
  }
  data[which(keep %in% TRUE), , drop = FALSE]
}


# 9. Count support for a filtering stage ---------------------------

count_support <- function(data, response, stage, denominator = NA_real_) {
  key <- !is.na(data$ID) & nzchar(trimws(data$ID)) &
    !is.na(data$population) & nzchar(trimws(data$population)) &
    !is.na(data$date)
  valid <- data[key, c("population", "ID", "date", "year"), drop = FALSE]
  animal_days <- dplyr::distinct(valid, population, ID, date)
  years <- valid$year[!is.na(valid$year)]

  tibble::tibble(
    response = response,
    stage = stage,
    n_records = nrow(data),
    retained_pct_of_eligible = if (is.na(denominator) || denominator == 0) {
      NA_real_
    } else {
      round(100 * nrow(data) / denominator, 1)
    },
    n_animal_days = nrow(animal_days),
    n_animals = dplyr::n_distinct(valid$ID),
    n_populations = dplyr::n_distinct(valid$population),
    first_year = if (length(years)) min(years) else NA_integer_,
    last_year = if (length(years)) max(years) else NA_integer_
  )
}


# 10. Preliminary record-retention audit ----------------------------

make_retention_summary <- function(data) {
  purrr::map_dfr(names(RESPONSE_COLUMNS), function(response) {
    eligible <- data[which(valid_record_key(data) &
                            valid_response(data, response)), , drop = FALSE]
    baseline <- if (response != "activity") filter_model_data(data, response, "temporal")
    seasonal <- filter_model_data(data, response, "seasonal")
    hfi_summer <- filter_model_data(data, response, "hfi", "Summer")
    hfi_winter <- filter_model_data(data, response, "hfi", "Winter")
    denom <- nrow(eligible)

    dplyr::bind_rows(
      count_support(data, response, "01 All prepared rows"),
      count_support(eligible, response, "02 Valid response + ID/date/hour", denom),
      if (response != "activity") {
        count_support(baseline, response, "03 Temporal: all four quarters", denom)
      },
      count_support(seasonal, response, "04 Seasonal: + sex + feeding", denom),
      count_support(hfi_summer, response, "05 HFI: summer + valid HFI", denom),
      count_support(hfi_winter, response, "06 HFI: winter + valid HFI", denom)
    )
  })
}


# 11. Preliminary retention by population ---------------------------

make_population_retention <- function(data) {
  purrr::map_dfr(names(RESPONSE_COLUMNS), function(response) {
    eligible <- data[which(valid_record_key(data) &
                            valid_response(data, response)), , drop = FALSE]
    subsets <- list(
      "Eligible" = eligible,
      "Temporal" = if (response != "activity") filter_model_data(data, response, "temporal"),
      "Seasonal" = filter_model_data(data, response, "seasonal"),
      "HFI Summer" = filter_model_data(data, response, "hfi", "Summer"),
      "HFI Winter" = filter_model_data(data, response, "hfi", "Winter")
    )
    purrr::imap_dfr(subsets, function(dat, stage_name) {
      if (is.null(dat) || !nrow(dat)) return(tibble::tibble())
      dat |>
        dplyr::group_by(population) |>
        dplyr::summarise(
          n_records = dplyr::n(),
          n_animal_days = dplyr::n_distinct(paste(ID, date)),
          n_animals = dplyr::n_distinct(ID),
          first_year = min(year),
          last_year = max(year),
          .groups = "drop"
        ) |>
        dplyr::mutate(response = response, stage = stage_name, .before = 1)
    })
  })
}


# 12. Population overview for Table S1 ------------------------------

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


# 13. Descriptive HFI overlap at animal-day level -------------------

make_hfi_support <- function(daily) {
  purrr::map_dfr(names(RESPONSE_COLUMNS), function(response) {
    daily |>
      dplyr::filter(.data[[paste0(response, "_quarters")]] == 4L,
                    season %in% c("Summer", "Winter"), is.finite(daily_hfi)) |>
      dplyr::mutate(
        response = response,
        HFI_class = if_else(daily_hfi > HFI_THRESHOLD, "High HFI", "Low HFI"),
        sex = dplyr::coalesce(sex, "Missing"),
        winter_feeding = dplyr::coalesce(winter_feeding, "Missing")
      ) |>
      dplyr::group_by(response, season, population, HFI_class,
                      sex, winter_feeding) |>
      dplyr::summarise(
        n_animal_days = dplyr::n(),
        n_animals = dplyr::n_distinct(ID),
        .groups = "drop"
      )
  })
}


# 14. Collect inventory summaries -----------------------------------

make_all_summaries <- function(data, daily) {
  list(
    retention = make_retention_summary(data),
    retention_by_population = make_population_retention(data),
    population_overview = make_population_overview(daily),
    hfi_support = make_hfi_support(daily)
  )
}


# 15. Export inventory summaries ------------------------------------

write_summary_csvs <- function(summaries, folder = "outputs/data_summary") {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  files <- file.path(folder, paste0(names(summaries), ".csv"))
  for (i in seq_along(summaries)) {
    readr::write_csv(summaries[[i]], files[[i]], na = "")
  }
  unname(files)
}


# 16. Exact support from the nine analysis datasets -----------------

make_sample_support <- function(datasets) {

  purrr::imap_dfr(datasets, function(responses, analysis) {

    purrr::imap_dfr(responses, function(dat, response) {

      dat %>%
        mutate(
          sex = if_else(
            as.character(sex) %in% c("f", "m"),
            as.character(sex), "Unknown"
          ),
          season = if (analysis == "hfi") {
            as.character(season)
          } else {
            "Full year"
          }
        ) %>%
        group_by(season, sex) %>%
        summarise(
          n_animals = n_distinct(ID),
          n_records = n(),
          .groups = "drop"
        ) %>%
        mutate(
          analysis = .env$analysis,
          response = .env$response,
          .before = 1
        )
    })
  })
}


# 17. Export the compact analysis-support table ---------------------

write_sample_support <- function(x) {

  path <- "outputs/data_summary/analysis_sample_support.csv"
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

  readr::write_csv(x, path)
  path
}
