# =============================================================================
# ANALYSIS-SPECIFIC DATA PREPARATION
# =============================================================================
# Temporal: hourly responses. Seasonal: daily medians. HFI: hourly responses.
# Construct the datasets used for statistical modelling
# All branches apply the existing response-specific four-quarter coverage rule.
# Uses RESPONSE_COLUMNS and utility functions defined in data_summary.R.
# Functions only: sourcing this file does not run analyses.

# 0. Response counts and reference categories ----------------------------------

RESPONSE_N_COLUMNS <- c(
  HR = "HeartRate_n",
  TB = "BodyTemp_n",
  activity = "ActivityPercent_n"
)

POPULATION_REFERENCE_ORDER <- c(
  "raetikon", "allentsteig", "black_forest", "czechia",
  "kaprun", "switzerland"
)

# 1. Attach modelling variables to the unchanged row inventory -----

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
  # Coverage is attached without changing the row inventory. A matching row
  # count alone would not detect a reordered join and misattached timestamps.
  input_keys <- function(d) data.frame(
    population = as.character(d$population), ID = as.character(d$ID),
    date = as.Date(d$date), Hour = suppressWarnings(as.numeric(as.character(d$Hour)))
  )
  if (!identical(input_keys(raw_data), input_keys(data_with_coverage))) {
    stop("Coverage rows are not aligned with the original record keys/order.")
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


# 2. Create one analysis dataset for one response ------------------

make_model_data <- function(model_input, response,
                            analysis = c("temporal", "seasonal", "hfi"),
                            season = NULL,
                            daily_stat = c("median", "max"),
                            min_hours = 20L) {
  
  analysis <- match.arg(analysis)
  daily_stat <- match.arg(daily_stat)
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
  # based. 
  # SEASONAL: one median per animal-day
  if (analysis == "seasonal") {
    metadata <- dplyr::distinct(d, population, ID, date, sex, winter_feeding) |>
      dplyr::count(population, ID, date, name = "n_metadata")
    if (any(metadata$n_metadata != 1L)) {
      stop("Conflicting sex/feeding metadata within an animal-day; review privately before aggregation.")
    }
    
    # Require sufficient hourly coverage for daily maxima.
    if (daily_stat == "max") {
      
      d <- d %>%
        group_by(population, ID, date) %>%
        filter(n_distinct(floor(Hour)) >= min_hours) %>%
        ungroup()
      
    }

    d <- d %>%
      group_by(
        population, ID, sex, winter_feeding,
        sex_by, feeding_by, population_by,
        date, doy
      ) %>%
      summarise(
        y = if (daily_stat == "max") {
          max(y, na.rm = TRUE)
        } else {
          median(y, na.rm = TRUE)
        },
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


# 3. Combine summer and winter; retain hourly response records -----

make_hfi_data <- function(model_input, response) {
  dplyr::bind_rows(
    make_model_data(model_input, response, "hfi", "Summer"),
    make_model_data(model_input, response, "hfi", "Winter")
  )
}


# 4. Audit the exact model-ready datasets --------------------------

summarise_model_samples <- function(model_input) {
  analyses <- tibble::tibble(
    analysis = c("temporal", "seasonal", "hfi", "hfi"),
    season = c(NA_character_, NA_character_, "Summer", "Winter")
  )
  purrr::map_dfr(names(RESPONSE_COLUMNS), function(response) {
    purrr::map_dfr(seq_len(nrow(analyses)), function(i) {
      analysis <- analyses$analysis[[i]]
      if (analysis == "temporal" && response == "activity") return(NULL)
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


# 5. Check input keys, time variables and HFI ----------------------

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


# 6. Export preparation and preflight reports ----------------------

write_model_preparation_reports <- function(samples, qc,
                                            folder = "outputs/data_summary") {
  dir.create(folder, showWarnings = FALSE, recursive = TRUE)
  f1 <- file.path(folder, "analysis_ready_sample_sizes.csv")
  f2 <- file.path(folder, "model_input_preflight.csv")
  readr::write_csv(samples, f1, na = "")
  readr::write_csv(qc, f2, na = "")
  c(f1, f2)
}
