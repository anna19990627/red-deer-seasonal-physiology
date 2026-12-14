# =============================================================================
# DATA PREPARATION
# =============================================================================
# Standardise hourly input, calculate daily sampling coverage and prepare
# the datasets used in the temporal, seasonal and HFI analyses.
# Retain hourly observations for temporal and HFI models, aggregate to daily
# medians or maxima for seasonal models.
# All analyses require valid observations in each of the four six-hour periods.

# 1. Shared settings -------------------------------------------------------

# Columns containing the hourly response medians.
RESPONSE_COLUMNS <- c(
  HR = "HeartRate_median",
  TB = "BodyTemp_median",
  activity = "ActivityPercent_median"
)

# Columns containing the number of measurements per hourly median.
RESPONSE_N_COLUMNS <- c(
  HR = "HeartRate_n",
  TB = "BodyTemp_n",
  activity = "ActivityPercent_n"
)

# Population factor order, with Rätikon as the reference.
POPULATION_REFERENCE_ORDER <- c(
  "raetikon", "allentsteig", "black_forest", "czechia",
  "kaprun", "switzerland"
)

# Daily HFI threshold separating Low and High HFI.
HFI_THRESHOLD <- 6.6

# 2. Standardise the hourly input ------------------------------------------

prepare_hourly_data <- function(raw) {
  # Keep all columns needed for the summaries and models from the start.
  required <- c(
    "ID", "population", "sex", "winter_feeding", "date", "Hour",
    "season", "hfi", unname(RESPONSE_COLUMNS), "datetime", "season_day"
  )
  missing <- setdiff(required, names(raw))
  if (length(missing)) {
    stop("Missing columns in final_df.rds: ", paste(missing, collapse = ", "))
  }
  
  d <- tibble::as_tibble(raw) |>
    dplyr::select(dplyr::all_of(required),
                  dplyr::any_of(unname(RESPONSE_N_COLUMNS))) |>
    dplyr::mutate(
      ID = as.character(ID),
      population = as.character(population),
      sex = tolower(trimws(as.character(sex))),
      winter_feeding = tolower(trimws(as.character(winter_feeding))),
      date = as.Date(date),
      Hour = as.numeric(as.character(Hour)),
      hfi = as.numeric(as.character(hfi)),
      dplyr::across(dplyr::all_of(unname(RESPONSE_COLUMNS)),
                    ~ as.numeric(as.character(.x))),
      datetime = as.POSIXct(datetime, tz = "UTC"),
      season_day = suppressWarnings(as.numeric(as.character(season_day))),
      season = dplyr::case_when(
        tolower(trimws(as.character(season))) == "summer" ~ "Summer",
        tolower(trimws(as.character(season))) == "winter" ~ "Winter",
        TRUE ~ NA_character_
      ),
      year = as.integer(format(date, "%Y")),
      # Assign hours to one of four six-hour periods.
      quarter = dplyr::if_else(
        is.finite(Hour) & Hour >= 0 & Hour < 24,
        as.integer(floor(Hour / 6) + 1L),
        NA_integer_
      )
    )
  
  # Standardise day of year to a 365-day calendar without changing the dates.
  # Mark 29 February as NA for later exclusion from the models.
  mo <- as.integer(format(d$date, "%m"))
  day <- as.integer(format(d$date, "%d"))
  ordinary_doy <- as.integer(format(d$date, "%j"))
  leap <- (d$year %% 4L == 0L & d$year %% 100L != 0L) | d$year %% 400L == 0L
  d$doy <- ordinary_doy - as.integer(leap & mo > 2L)
  d$doy[!is.na(mo) & !is.na(day) & mo == 2L & day == 29L] <- NA_integer_
  
  # Add missing count columns as NA. Counts are used later for hourly weights.
  for (count_name in RESPONSE_N_COLUMNS) {
    if (count_name %in% names(d)) {
      d[[count_name]] <- suppressWarnings(as.numeric(as.character(d[[count_name]])))
    } else {
      d[[count_name]] <- rep(NA_real_, nrow(d))
    }
  }
  
  d
}

# 3. Record and response validity ------------------------------------------

# Identify records with valid animal, population, date and hour information.
valid_record_key <- function(data) {
  !is.na(data$ID) & nzchar(trimws(data$ID)) &
    !is.na(data$population) & nzchar(trimws(data$population)) &
    !is.na(data$date) &
    is.finite(data$Hour) & data$Hour >= 0 & data$Hour < 24
}

valid_response <- function(data, response) {
  if (!response %in% names(RESPONSE_COLUMNS)) {
    stop("Unknown response: ", response)
  }
  # Require finite values and activity must be between 0 and 100%.
  x <- data[[RESPONSE_COLUMNS[[response]]]]
  valid <- is.finite(x)
  if (response == "activity") valid <- valid & x >= 0 & x <= 100
  valid
}

# 4. Daily sampling coverage and HFI ---------------------------------------

# Calculate the median of finite values, or NA if none are available.
safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) NA_real_ else stats::median(x)
}

# Return a single consistent non-missing label, or NA if none or several exist.
unique_or_na <- function(x) {
  x <- unique(as.character(stats::na.omit(x)))
  if (length(x) == 1L) x else NA_character_
}

# Calculate daily HFI and response-specific sampling coverage for each animal-day.
make_day_coverage <- function(data) {
  d <- data[which(valid_record_key(data)), , drop = FALSE]
  
  for (response in names(RESPONSE_COLUMNS)) {
    d[[response]] <- valid_response(d, response)
  }
  
  d |>
    dplyr::group_by(population, ID, date) |>
    dplyr::summarise(
      year = dplyr::first(year),
      sex = unique_or_na(sex),
      winter_feeding = unique_or_na(winter_feeding),
      season = unique_or_na(season),
      daily_hfi = safe_median(hfi),
      
      # Count valid records and represented six-hour periods for each response.
      dplyr::across(
        dplyr::all_of(names(RESPONSE_COLUMNS)),
        list(
          records = ~ sum(.x),
          quarters = ~ dplyr::n_distinct(quarter[.x])
        ),
        .names = "{.col}_{.fn}"
      ),
      .groups = "drop"
    ) |>
    dplyr::relocate(HR_quarters, TB_quarters, activity_quarters, .after = activity_records)
}

# 5. Shared model input ----------------------------------------------------

prepare_model_input <- function(data, daily) {
  # Attach daily HFI and coverage without changing the hourly records.
  if (anyDuplicated(daily[c("population", "ID", "date")])) {
    stop("Daily coverage must have one row per population, individual and date.")
  }
  
  coverage <- daily |>
    dplyr::select(population, ID, date, daily_hfi,
                  HR_quarters, TB_quarters, activity_quarters)
  
  data |>
    dplyr::left_join(coverage, by = c("population", "ID", "date")) |>
    dplyr::relocate(year, quarter, daily_hfi, HR_quarters, TB_quarters,
                    activity_quarters, .after = ActivityPercent_median) |>
    dplyr::relocate(doy, dplyr::all_of(unname(RESPONSE_N_COLUMNS)),
                    .after = season_day) |>
    dplyr::mutate(
      # Classify daily HFI, values outside 0–50 receive NA.
      HFI_class = dplyr::case_when(
        is.finite(daily_hfi) & daily_hfi >= 0 & daily_hfi <= HFI_THRESHOLD ~ "Low HFI",
        is.finite(daily_hfi) & daily_hfi > HFI_THRESHOLD & daily_hfi <= 50 ~ "High HFI",
        TRUE ~ NA_character_
      )
    )
}

# 6. Prepare AR(1) sequences -------------------------------------------

# Sort hourly observations and identify the start of each AR(1) sequence.
# Start a new sequence for each animal, after gaps exceeding three hours
# or at non-increasing timestamps.

prepare_hourly_ar <- function(dat) {
  
  dat |>
    dplyr::arrange(ID, datetime) |>
    dplyr::group_by(ID) |>
    dplyr::mutate(
      dt_hours = as.numeric(
        difftime(datetime, dplyr::lag(datetime), units = "hours")
      ),
      AR_start = is.na(dt_hours) | dt_hours > 3 | dt_hours <= 0
    ) |>
    dplyr::ungroup()
}

# Sort daily observations and restart AR(1) sequences after missing days -------
prepare_seasonal_ar <- function(dat) {
  
  dat |>
    dplyr::arrange(population, ID, date) |>
    dplyr::group_by(population, ID) |>
    dplyr::mutate(
      dt_days = as.integer(date - dplyr::lag(date)),
      AR_start = is.na(dt_days) | dt_days != 1L
    ) |>
    dplyr::ungroup()
}

# 7. Analysis-specific datasets ----------------------------------------

# Prepare response-specific datasets for temporal, seasonal and HFI analyses.
make_model_data <- function(model_input, response,
                            analysis = c("temporal", "seasonal", "hfi"),
                            season = NULL,
                            daily_stat = c("median", "max"),
                            min_hours = 20L) {
  analysis <- match.arg(analysis)
  daily_stat <- match.arg(daily_stat)
  
  # Keep valid response values and time variables.
  keep <- valid_record_key(model_input) & valid_response(model_input, response) &
    !is.na(model_input$datetime) & !is.na(model_input$doy)
  
  # Seasonal analyses require known sex and feeding status.
  if (analysis == "seasonal") {
    keep <- keep & model_input$sex %in% c("f", "m") &
      model_input$winter_feeding %in% c("yes", "no")
  }
  
  # HFI analyses require the selected season, known sex and valid HFI and season day.
  if (analysis == "hfi") {
    if (!identical(season, "Summer") && !identical(season, "Winter")) {
      stop("HFI analysis requires season = 'Summer' or 'Winter'.")
    }
    keep <- keep & model_input$season == season &
      model_input$sex %in% c("f", "m") &
      !is.na(model_input$HFI_class) & is.finite(model_input$season_day)
  }
  
  # Require observations in all four six-hour periods after filtering.
  d <- model_input[which(keep), , drop = FALSE] |>
    dplyr::group_by(population, ID, date) |>
    dplyr::filter(dplyr::n_distinct(quarter) == 4L) |>
    dplyr::ungroup()
  
  # Store the selected response as y for use in the model functions.
  d$response <- rep(response, nrow(d))
  d$y <- d[[RESPONSE_COLUMNS[[response]]]]
  
  # Weight hourly observations by the square root of the underlying measurement count.
  # Use a weight of 1 if counts are missing or invalid.
  n_count <- d[[RESPONSE_N_COLUMNS[[response]]]]
  d$n_measurements <- ifelse(is.finite(n_count) & n_count > 0, n_count, 1)
  d$w <- sqrt(d$n_measurements)
  
  # Set consistent reference groups: Rätikon, females, unfed animals and Low HFI.
  population_levels <- c(
    POPULATION_REFERENCE_ORDER,
    setdiff(sort(unique(d$population)), POPULATION_REFERENCE_ORDER)
  )
  d$population <- factor(d$population, levels = population_levels)
  d$sex <- factor(d$sex, levels = c("f", "m"))
  d$winter_feeding <- factor(d$winter_feeding, levels = c("no", "yes"))
  # Ordered factors are used to model deviations from reference smooths.
  d$sex_by <- ordered(as.character(d$sex), levels = c("f", "m"))
  d$feeding_by <- ordered(as.character(d$winter_feeding), levels = c("no", "yes"))
  d$population_by <- ordered(as.character(d$population),
                             levels = population_levels)
  d$HFI_class <- factor(d$HFI_class, levels = c("Low HFI", "High HFI"))
  
  # SEASONAL: aggregate hourly values to one value per animal-day.
  if (analysis == "seasonal") {
    # Check that sex and feeding status are consistent within each animal-day.
    metadata <- dplyr::distinct(d, population, ID, date, sex, winter_feeding) |>
      dplyr::count(population, ID, date, name = "n_metadata")
    if (any(metadata$n_metadata != 1L)) {
      stop("Conflicting sex/feeding metadata within an animal-day; check metadata before aggregation.")
    }
    
    # For daily maxima, require at least min_hours distinct hourly bins (default: 20).
    if (daily_stat == "max") {
      d <- d |>
        dplyr::group_by(population, ID, date) |>
        dplyr::filter(dplyr::n_distinct(floor(Hour)) >= min_hours) |>
        dplyr::ungroup()
    }
    
    # Calculate daily medians or maxima of the retained hourly values.
    d <- d |>
      dplyr::group_by(
        population, ID, sex, winter_feeding,
        sex_by, feeding_by, population_by,
        date, doy
      ) |>
      dplyr::summarise(
        y = if (daily_stat == "max") {
          max(y, na.rm = TRUE)
        } else {
          median(y, na.rm = TRUE)
        },
        n_hourly_records = dplyr::n(),
        .groups = "drop"
      ) |>
      # Start a new AR(1) sequence for each animal and after gaps in daily records.
      # Give each animal-day a weight of 1.
      dplyr::arrange(ID, date) |>
      dplyr::group_by(ID) |>
      dplyr::mutate(
        day_gap = as.integer(date - dplyr::lag(date)),
        AR_start = is.na(day_gap) | day_gap != 1L,
        w = 1
      ) |>
      dplyr::ungroup()
    
    return(d)
  }
  
  # Temporal and HFI analyses: retain hourly observations
  # and prepare AR(1) sequences.
  prepare_hourly_ar(d)
}

# Combine summer and winter observations for one HFI response.
make_hfi_data <- function(model_input, response) {
  dplyr::bind_rows(
    make_model_data(model_input, response, "hfi", "Summer"),
    make_model_data(model_input, response, "hfi", "Winter")
  )
}

# Prepare a response- and season-specific HFI dataset for model fitting.
# Check data completeness, define model factors and prepare AR(1) sequences.
prepare_hfi_model_data <- function(dat, response, season) {
  
  # Check the requested response/season and required model columns.
  
  if (length(response) != 1 ||
      !response %in% c("HR", "TB", "activity") ||
      length(season) != 1 ||
      !season %in% c("Summer", "Winter")) {
    stop("Unknown HFI response or season.")
  }
  
  required <- c(
    "response", "season", "y", "w", "Hour", "season_day",
    "datetime", "date", "population", "ID", "sex", "HFI_class"
  )
  missing <- setdiff(required, names(dat))
  
  if (length(missing) > 0) {
    stop("Missing HFI model columns: ", paste(missing, collapse = ", "))
  }
  
  dat <- dat[
    !is.na(dat$response) & !is.na(dat$season) &
      as.character(dat$response) == response &
      as.character(dat$season) == season,
    , drop = FALSE
  ]
  
  if (nrow(dat) == 0 || anyNA(dat[required])) {
    stop("No complete HFI observations for the requested response and season.")
  }
  
  if (any(!is.finite(dat$y)) ||
      any(!is.finite(dat$w)) ||
      any(dat$w <= 0)) {
    stop("Invalid HFI response values or model weights.")
  }
  
  if (any(!is.finite(dat$Hour)) ||
      any(dat$Hour < 0 | dat$Hour >= 24) ||
      any(!is.finite(dat$season_day))) {
    stop("Invalid HFI time variables.")
  }
  
  # Low HFI and female are the reference levels for fixed effects.
  # An ordered factor activates only the High-HFI deviation smooth in M2.
  
  dat$population <- factor(dat$population)
  dat$ID <- factor(dat$ID)
  dat$sex <- factor(as.character(dat$sex), levels = c("f", "m"))
  dat$HFI_class <- factor(
    as.character(dat$HFI_class), levels = c("Low HFI", "High HFI")
  )
  dat$HFI_by <- ordered(
    as.character(dat$HFI_class), levels = c("Low HFI", "High HFI")
  )
  
  if (anyNA(dat[c("sex", "HFI_class", "HFI_by")]) ||
      nlevels(droplevels(dat$sex)) != 2 ||
      nlevels(droplevels(dat$HFI_class)) != 2) {
    stop("Both sexes and both HFI classes are needed for the HFI comparisons.")
  }
  
  # Sort the observations and mark the AR(1) sequence starts.
  
  prepare_hourly_ar(dat)
}