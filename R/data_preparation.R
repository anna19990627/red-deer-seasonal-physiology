# Analysis-specific data preparation for red deer physiology.
# This script defines functions only; targets runs them on demand.
# Depends on helper functions/constants in R/data_summary.R.
# Source data are the already-cleaned hourly summaries in final_df.rds.

RESPONSE_N_COLUMNS <- c(
  HR = "HeartRate_n",
  TB = "BodyTemp_n",
  activity = "ActivityPercent_n"
)

# Rätikon is the reference population for the ordered-factor by-smooths.
POPULATION_REFERENCE_ORDER <- c(
  "raetikon", "allentsteig", "black_forest", "czechia",
  "kaprun", "switzerland"
)

# Attach model-specific variables that were intentionally excluded from the
# lightweight inventory dataframe, without dropping spring/autumn observations.
# The inventory target must preserve original row order and number of rows.
prepare_model_input <- function(raw_data, data_with_coverage) {
  required <- c("datetime", "season_day")
  missing <- setdiff(required, names(raw_data))
  if (length(missing)) {
    stop("Original dataset is missing model columns: ",
         paste(missing, collapse = ", "))
  }
  if (nrow(raw_data) != nrow(data_with_coverage)) {
    stop("The inventory data must contain the original rows in their original order.")
  }

  x <- tibble::as_tibble(data_with_coverage)
  x$datetime <- as.POSIXct(raw_data$datetime, tz = "UTC")
  x$season_day <- suppressWarnings(as.numeric(as.character(raw_data$season_day)))

  # Use a common 365-day calendar: remove 29 February at analysis time and
  # shift later dates in leap years by one day.
  yr <- as.integer(format(x$date, "%Y"))
  mo <- as.integer(format(x$date, "%m"))
  day <- as.integer(format(x$date, "%d"))
  ordinary_doy <- as.integer(format(x$date, "%j"))
  leap <- (yr %% 4L == 0L & yr %% 100L != 0L) | yr %% 400L == 0L
  x$doy <- ordinary_doy - as.integer(leap & mo > 2L)
  x$doy[!is.na(mo) & !is.na(day) & mo == 2L & day == 29L] <- NA_integer_

  # For each response, the number of raw measurements underlying an hourly
  # median is optional. Missing counts will receive an analysis weight of 1.
  for (response in names(RESPONSE_N_COLUMNS)) {
    count_name <- RESPONSE_N_COLUMNS[[response]]
    if (count_name %in% names(raw_data)) {
      x[[count_name]] <- suppressWarnings(
        as.numeric(as.character(raw_data[[count_name]]))
      )
    } else {
      x[[count_name]] <- rep(NA_real_, nrow(x))
    }
  }

  # Exactly one HFI class per animal-day, using the animal-day median.
  x$HFI_class <- dplyr::case_when(
    is.finite(x$daily_hfi) & x$daily_hfi >= 0 & x$daily_hfi <= 6.6 ~ "Low HFI",
    is.finite(x$daily_hfi) & x$daily_hfi > 6.6 & x$daily_hfi <= 50 ~ "High HFI",
    TRUE ~ NA_character_
  )
  x
}

# Create *one* modelling dataset for one response and one analysis.
# Keep hourly medians for the continuous hour-of-day GAM smooths.
# The four quarters are an eligibility rule, NOT a four-point time series.
# For example: make_model_data(model_input, "HR", "seasonal")
make_model_data <- function(model_input, response,
                            analysis = c("temporal", "seasonal", "hfi"),
                            season = NULL) {
  analysis <- match.arg(analysis)
  if (!response %in% names(RESPONSE_COLUMNS)) {
    stop("Unknown response: ", response)
  }

  # Reuse the central, response-specific four-quarter coverage filters.
  d <- filter_model_data(model_input, response, analysis, season)
  d <- d[which(!is.na(d$datetime) & !is.na(d$doy)), , drop = FALSE]

  # The HFI analysis additionally requires valid daily HFI and season timing.
  if (analysis == "hfi") {
    d <- d[which(!is.na(d$HFI_class) & is.finite(d$season_day)), , drop = FALSE]
  }

  # Retest all four quarters after *all* analysis-specific exclusions,
  # preventing a partially removed day from entering a model.
  if (nrow(d)) {
    good_days <- d |>
      dplyr::distinct(population, ID, date, quarter) |>
      dplyr::count(population, ID, date, name = "n_quarters_final") |>
      dplyr::filter(n_quarters_final == 4L) |>
      dplyr::select(population, ID, date)
    d <- dplyr::semi_join(d, good_days, by = c("population", "ID", "date"))
  }

  # The same response column name can then be used in all model functions.
  d$response <- response
  d$y <- d[[RESPONSE_COLUMNS[[response]]]]

  n_count <- d[[RESPONSE_N_COLUMNS[[response]]]]
  d$n_measurements <- ifelse(is.finite(n_count) & n_count > 0, n_count, 1)
  # Matches the weights used in the old HR/TB scripts. Re-evaluate during
  # modelling sensitivity analyses; these are not inverse-variance weights.
  d$w <- sqrt(d$n_measurements)

  # Preserve fixed reference levels for ordered-factor deviation smooths.
  population_levels <- c(
    POPULATION_REFERENCE_ORDER,
    setdiff(sort(unique(d$population)), POPULATION_REFERENCE_ORDER)
  )
  d$population <- factor(d$population, levels = population_levels)
  d$sex <- factor(d$sex, levels = c("f", "m"))
  d$winter_feeding <- factor(d$winter_feeding, levels = c("no", "yes"))
  d$sex_by <- ordered(as.character(d$sex), levels = c("f", "m"))
  d$feeding_by <- ordered(as.character(d$winter_feeding), levels = c("no", "yes"))
  d$population_by <- ordered(as.character(d$population),
                             levels = population_levels)
  d$HFI_class <- factor(d$HFI_class, levels = c("Low HFI", "High HFI"))
  
  # The AR(1) start vector MUST be recomputed after filtering and sorting.
  # Note: the AR1 rho used by bam is observation-index based, not elapsed-time
  # based. Compare residual ACF for different time-gap bins during validation.
  # SEASONAL: one median per animal-day
  if (analysis == "seasonal") {
    
    d <- d %>%
      group_by(
        population, ID, sex, winter_feeding,
        sex_by, feeding_by, population_by,
        date, doy
      ) %>%
      summarise(
        y = median(y, na.rm = TRUE),
        n_hourly_records = n(),
        .groups = "drop"
      ) %>%
      arrange(ID, date) %>%
      group_by(ID) %>%
      mutate(
        day_gap = as.integer(date - lag(date)),
        AR_start = is.na(day_gap) | day_gap != 1L,
        w = 1
      ) %>%
      ungroup()
    
    return(d)
  }
  
  # TEMPORAL & HFI: retain hourly observations
  d <- d %>%
    arrange(ID, datetime) %>%
    group_by(ID) %>%
    mutate(
      dt_hours = as.numeric(
        difftime(datetime, lag(datetime), units = "hours")
      ),
      AR_start = is.na(dt_hours) | dt_hours > 3 | dt_hours <= 0
    ) %>%
    ungroup()
  
  d
}

# Audit table: counts correspond EXACTLY to the output of make_model_data().
# Avoid storing 12 very large filtered copies in the targets cache for now.
summarise_model_samples <- function(model_input) {
  analyses <- tibble::tibble(
    analysis = c("temporal", "seasonal", "hfi", "hfi"),
    season = c(NA_character_, NA_character_, "Summer", "Winter")
  )
  purrr::map_dfr(names(RESPONSE_COLUMNS), function(response) {
    purrr::map_dfr(seq_len(nrow(analyses)), function(i) {
      analysis <- analyses$analysis[[i]]
      season <- analyses$season[[i]]
      dat <- make_model_data(model_input, response, analysis,
                             if (is.na(season)) NULL else season)
      valid_dates <- dat$date[!is.na(dat$date)]
      tibble::tibble(
        response = response,
        analysis = analysis,
        season = if (is.na(season)) "Full year" else season,
        n_records = nrow(dat),
        n_animal_days = nrow(dplyr::distinct(dat, population, ID, date)),
        n_animals = dplyr::n_distinct(dat$ID),
        n_populations = dplyr::n_distinct(dat$population),
        first_date = if (length(valid_dates)) min(valid_dates) else as.Date(NA),
        last_date = if (length(valid_dates)) max(valid_dates) else as.Date(NA)
      )
    })
  })
}

# A small preflight report for issues that must be checked before GAM fitting.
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

write_model_preparation_reports <- function(samples, qc,
                                            folder = "outputs/data_summary") {
  dir.create(folder, showWarnings = FALSE, recursive = TRUE)
  f1 <- file.path(folder, "analysis_ready_sample_sizes.csv")
  f2 <- file.path(folder, "model_input_preflight.csv")
  readr::write_csv(samples, f1, na = "")
  readr::write_csv(qc, f2, na = "")
  c(f1, f2)
}

# Optional sensitivity-only helper: one median per 6-hour quarter.
# Never fit a cyclic Hour GAM with k=6+ to just four quarter values per day.
make_quarter_medians <- function(model_input, response,
                                 analysis = "seasonal", season = NULL) {
  d <- make_model_data(model_input, response, analysis, season)
  d |>
    dplyr::group_by(population, ID, date, quarter) |>
    dplyr::summarise(
      quarter_median = stats::median(y),
      n_hourly_records = dplyr::n(),
      .groups = "drop"
    )
}

# Supplementary sample-support tables from the EXACT modelling subsets.
# Automatically loaded by tar_source("R").

count_model_support <- function(data, response, group_cols) {
  data |>
    dplyr::mutate(
      response = response,
      population = as.character(population),
      sex = dplyr::coalesce(as.character(sex), "Unknown"),
      season = as.character(season),
      HFI_class = as.character(HFI_class)
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(group_cols, "response")))) |>
    dplyr::summarise(
      n_animals = dplyr::n_distinct(ID),
      n_records = dplyr::n(),
      .groups = "drop"
    )
}

make_supplement_support_tables <- function(model_input) {
  responses <- names(RESPONSE_COLUMNS) # HR, TB, activity
  
  seasonal <- purrr::map_dfr(responses, function(response) {
    data <- make_model_data(model_input, response, "seasonal")
    count_model_support(data, response, c("population", "sex"))
  })
  
  hfi <- purrr::map_dfr(c("Summer", "Winter"), function(season_name) {
    purrr::map_dfr(responses, function(response) {
      data <- make_model_data(model_input, response, "hfi", season_name)
      count_model_support(
        data, response, c("season", "population", "sex", "HFI_class")
      )
    })
  })
  
  list(seasonal = seasonal, hfi = hfi)
}

write_supplement_support_tables <- function(tables,
                                            folder = "outputs/data_summary") {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  paths <- file.path(folder, c("seasonal_sample_support.csv",
                               "hfi_sample_support.csv"))
  readr::write_csv(tables$seasonal, paths[[1]])
  readr::write_csv(tables$hfi, paths[[2]])
  paths
}

make_hfi_data <- function(model_input, response) {
  dplyr::bind_rows(
    make_model_data(model_input, response, "hfi", "Summer"),
    make_model_data(model_input, response, "hfi", "Winter")
  )
}
