# =============================================================================
# SUPPLEMENTARY REPORT | TABLE AND FIGURE HELPERS
# =============================================================================
# Called only from supplements/supplement.qmd.
# These functions format saved results; they do not fit or modify models.
# All inputs are explicit arguments, rather than hidden global objects.

# 1. Read the completed pipeline ----------------------------------------------

read_selection_report <- function(target_name, store) {
  x <- targets::tar_read_raw(target_name, store = store)
  x[c("selection", "comparisons", "best_model_name")]
}

load_report_data <- function(store = "../_targets") {
  list(
    overview = targets::tar_read(data_summaries, store = store)$population_overview,
    support = targets::tar_read(sample_support, store = store),

    selection = list(
      activity = read_selection_report("temporal_activity_selection", store),
      hr = read_selection_report("temporal_hr_selection", store),
      tb = read_selection_report("temporal_tb_selection", store)
    ),

    models = list(
      activity = targets::tar_read(temporal_activity_final, store = store),
      hr = targets::tar_read(temporal_hr_final, store = store),
      tb = targets::tar_read(temporal_tb_final, store = store)
    ),

    validation = list(
      activity = targets::tar_read(temporal_activity_validation, store = store),
      hr = targets::tar_read(temporal_hr_validation, store = store),
      tb = targets::tar_read(temporal_tb_validation, store = store)
    ),

    intervals = list(
      hr = targets::tar_read(temporal_hr_intervals, store = store),
      tb = targets::tar_read(temporal_tb_intervals, store = store)
    ),

    observed_plots = list(
      hr = targets::tar_read(temporal_hr_obs_plot, store = store),
      tb = targets::tar_read(temporal_tb_obs_plot, store = store)
    ),
    
    diel = list(
      hr = targets::tar_read(temporal_hr_diel, store = store),
      tb = targets::tar_read(temporal_tb_diel, store = store)
    ),
    
    diel_observed_plots = list(
      hr = targets::tar_read(
        temporal_hr_diel_observed_plot,
        store = store
      ),
      tb = targets::tar_read(
        temporal_tb_diel_observed_plot,
        store = store
      )
    ),
    
    # Seasonal model objects ---------------------------------------
    
    seasonal_models = list(
      hr = targets::tar_read(
        seasonal_hr_final, store = store
      ),
      tb = targets::tar_read(
        seasonal_tb_final, store = store
      ),
      activity = targets::tar_read(
        seasonal_activity_final, store = store
      )
    ),
    
    # Seasonal model validation ------------------------------------
    
    seasonal_validation = list(
      hr = targets::tar_read(
        seasonal_hr_validation, store = store
      ),
      tb = targets::tar_read(
        seasonal_tb_validation, store = store
      ),
      activity = targets::tar_read(
        seasonal_activity_validation, store = store
      )
    ),
    
    seasonal_sex_supplement = list(
      hr = targets::tar_read(
        seasonal_hr_sex_supp_plot,
        store = store
      ),
      
      tb = targets::tar_read(
        seasonal_tb_sex_supp_plot,
        store = store
      ),
      
      activity = targets::tar_read(
        seasonal_activity_sex_supp_plot,
        store = store
      )
    ),
    
    seasonal_feeding_supplement = list(
      hr = targets::tar_read(
        seasonal_hr_feeding_supp_plot,
        store = store
      ),
      
      tb = targets::tar_read(
        seasonal_tb_feeding_supp_plot,
        store = store
      ),
      
      activity = targets::tar_read(
        seasonal_activity_feeding_supp_plot,
        store = store
      )
    )
  )
}

# 2. Shared display utilities -------------------------------------------------

report_number <- function(x, digits = 0L) {
  ifelse(
    is.finite(x),
    formatC(x, format = "f", digits = digits, big.mark = ",", decimal.mark = "."),
    "—"
  )
}

report_p_value <- function(x) {
  ifelse(is.na(x), "—", trimws(format.pval(x, digits = 3, eps = 0.001)))
}

report_day <- function(x) {
  d <- as.Date("2001-01-01") + ((round(x) - 1) %% 365)
  value <- paste(format(d, "%d"), month.abb[as.integer(format(d, "%m"))])
  value[!is.finite(x)] <- "—"
  value
}

readable_temporal_term <- function(x) {
  labels <- c(
    "(Intercept)" = "Intercept",
    "s(doy)" = "Annual rhythm",
    "s(Hour)" = "Diel rhythm",
    "ti(Hour,doy)" = "Seasonal modulation of the diel rhythm",
    "s(population)" = "Population (random intercept)",
    "s(ID)" = "Individual identity (random intercept)"
  )
  result <- unname(labels[x])
  missing <- is.na(result)
  result[missing] <- x[missing]
  result
}

# 3. Study populations and sample support -------------------------------------

create_overview_table <- function(complete_data) {
  population_labels <- c(
    allentsteig = "Allentsteig",
    black_forest = "Black Forest",
    czechia = "Šumava",
    kaprun = "Kaprun",
    raetikon = "Rätikon",
    switzerland = "St. Gallen"
  )

  table <- complete_data |>
    dplyr::arrange(match(population, names(population_labels))) |>
    dplyr::transmute(
      Population = dplyr::coalesce(
        unname(population_labels[as.character(population)]),
        as.character(population)
      ),
      `Study years` = dplyr::if_else(
        first_year == last_year,
        as.character(first_year),
        paste0(first_year, "–", last_year)
      ),
      `Females (n)` = n_females,
      `Males (n)` = n_males,
      `Animal-days` = report_number(n_animal_days),
      `Winter feeding` = dplyr::case_when(
        winter_feeding == "yes" ~ "Yes",
        winter_feeding == "no" ~ "No",
        winter_feeding == "both" ~ "Both",
        TRUE ~ "—"
      ),
      `HFI median (min–max)` = dplyr::if_else(
        is.finite(hfi_median) & is.finite(hfi_min) & is.finite(hfi_max),
        sprintf("%.1f (%.1f–%.1f)", hfi_median, hfi_min, hfi_max),
        "—"
      )
    )

  knitr::kable(table, align = c("l", "c", "r", "r", "r", "c", "r"))
}

show_support <- function(support, analysis_name) {
  
  # 1. Select analysis and relevant responses ------------------
  
  x <- support |>
    dplyr::filter(analysis == analysis_name) |>
    dplyr::filter(
      analysis_name == "seasonal" | response != "activity"
    ) |>
    
    # 2. Format table columns ----------------------------------
  
  dplyr::mutate(
    Variable = dplyr::recode(
      response,
      HR = "Heart rate",
      TB = "Rumen temperature",
      activity = "Activity"
    ),
    Sex = dplyr::recode(
      sex,
      f = "Female",
      m = "Male",
      .default = sex
    ),
    Animals = n_animals,
    Records = report_number(n_records)
  )
  
  # 3. Select columns according to analysis --------------------
  
  if (analysis_name == "hfi") {
    
    x <- x |>
      dplyr::select(
        Season = season, Variable, Sex, Animals, Records
      ) |>
      dplyr::arrange(Season, Variable, Sex)
    
  } else {
    
    x <- x |>
      dplyr::select(Variable, Sex, Animals, Records) |>
      dplyr::arrange(Variable, Sex)
  }
  
  # 4. Display table -------------------------------------------
  
  knitr::kable(
    x,
    align = c(rep("l", ncol(x) - 2), "r", "r")
  )
}

# 4. Candidate-model selection ------------------------------------------------

show_temporal_selection <- function(result) {
  x <- result$selection |>
    dplyr::arrange(AIC) |>
    dplyr::transmute(
      Model = model,
      Structure = structure,
      n = report_number(n),
      df = report_number(df, 2),
      AIC = report_number(AIC, 1),
      `ΔAIC` = report_number(delta_AIC, 1),
      `Akaike weight` = report_number(Akaike_weight, 3),
      `Residual deviance` = report_number(residual_deviance, 1),
      `Reduction vs M0 (%)` = report_number(reduction_vs_RE_only, 2)
    )

  knitr::kable(x, align = c("l", "l", rep("r", 7)))
}

show_temporal_comparisons <- function(result) {
  x <- result$comparisons |>
    dplyr::transmute(
      Comparison = comparison,
      `df added` = report_number(df_added, 2),
      `Deviance reduction` = report_number(deviance_reduction, 1),
      `Approximate p-value` = report_p_value(p_value)
    )

  knitr::kable(x, align = c("l", "r", "r", "r"))
}

# 5. Final-model summaries ----------------------------------------------------

# This helper prints two component tables. Keep the shared table caption in
# ordinary Markdown above the calling chunk; use results: asis in that chunk.
show_model_summary <- function(model, name) {
  s <- summary(model)
  digits <- if (name == "Rumen temperature") 4L else 3L

  cat("\n**Parametric coefficients**\n\n")
  p <- s$p.table
  parametric <- tibble::tibble(
    Term = readable_temporal_term(rownames(p)),
    Estimate = report_number(p[, 1], digits),
    `Std. error` = report_number(p[, 2], digits),
    `t-value` = report_number(p[, 3], 2),
    `p-value` = report_p_value(p[, 4])
  )
  cat(knitr::kable(parametric, format = "pipe", row.names = FALSE,
                   align = c("l", "r", "r", "r", "r")), sep = "\n")

  cat("\n\n**Smooth terms**\n\n")
  sm <- s$s.table
  smooth <- tibble::tibble(
    Term = readable_temporal_term(rownames(sm)),
    edf = report_number(sm[, 1], 2),
    `Ref. df` = report_number(sm[, 2], 2),
    `Test statistic` = report_number(sm[, 3], 2),
    `Approximate p-value` = report_p_value(sm[, 4])
  )
  cat(knitr::kable(smooth, format = "pipe", row.names = FALSE,
                   align = c("l", "r", "r", "r", "r")), sep = "\n")

  cat(sprintf(
    "\n\n**Model fit:** Adjusted R² = %.3f; deviance explained = %.1f%%; n = %s.\n\n",
    s$r.sq, 100 * s$dev.expl, report_number(stats::nobs(model))
  ))
}

# 6. Validation tables and residual plots -------------------------------------

# The numerical diagnostics come directly from the matching targets object.
# No duplicated CSV paths and no hidden response-specific global variables.

# Model validation: temporal and seasonal analyses ---------------

show_validation <- function(
    validation,
    response = c("hr", "tb", "activity"),
    analysis = c("temporal", "seasonal")
) {
  
  response <- match.arg(response)
  analysis <- match.arg(analysis)
  
  # 1. Extract diagnostics -------------------------------------
  
  fit <- validation$fit
  acf <- validation$acf
  basis <- validation$basis
  spread <- validation$residual_spread
  
  # 2. Basis-dimension adequacy --------------------------------
  
  # Temporal: annual, diel and interaction smooths.
  # Seasonal: annual baseline and all group-specific
  # annual deviation smooths.
  
  smooth_terms <- if (analysis == "temporal") {
    c("s(doy)", "s(Hour)", "ti(Hour,doy)")
  } else {
    grep("^s\\(doy\\)", rownames(basis), value = TRUE)
  }
  
  k_values <- basis[
    rownames(basis) %in% smooth_terms,
    "k-index"
  ]
  
  k_values <- k_values[is.finite(k_values)]
  
  k_text <- if (length(k_values)) {
    sprintf("%.3f", min(k_values))
  } else {
    "Not applicable"
  }
  
  # 3. Residual autocorrelation -------------------------------
  
  get_acf <- function(name) {
    
    x <- acf$lag1_correlation[
      acf$model == name
    ]
    
    if (length(x) != 1L) {
      stop("Missing or duplicated ACF result: ", name)
    }
    
    sprintf("%.3f", x)
  }
  
  # 4. Residual spread ----------------------------------------
  
  spread_values <- spread$residual_sd[
    is.finite(spread$residual_sd)
  ]
  
  digits <- if (response == "tb") 3L else 1L
  
  spread_text <- if (length(spread_values)) {
    paste(
      sprintf(
        paste0("%.", digits, "f"),
        range(spread_values)
      ),
      collapse = "–"
    )
  } else {
    "—"
  }
  
  unit <- switch(
    response,
    hr = "bpm",
    tb = "°C",
    activity = "percentage points"
  )
  
  # 5. Assemble diagnostic table ------------------------------
  
  table <- tibble::tibble(
    Diagnostic = c(
      "Observations",
      "Adjusted R²",
      "Deviance explained",
      paste0("Minimum ", analysis, " k-index"),
      "Lag-1 correlation before AR(1)",
      "Lag-1 correlation after AR(1)",
      paste0(
        "Residual SD across fitted-value deciles (",
        unit, ")"
      )
    ),
    
    Result = c(
      report_number(fit$n[1]),
      sprintf("%.3f", fit$adjusted_R2[1]),
      sprintf("%.1f%%", 100 * fit$deviance_explained[1]),
      k_text,
      get_acf("Without AR(1)"),
      get_acf("With AR(1)"),
      spread_text
    )
  )
  
  # 6. Additional diagnostics for activity --------------------
  
  if (response == "activity") {
    
    table <- dplyr::bind_rows(
      table,
      
      tibble::tibble(
        Diagnostic = c(
          "Range of fitted activity values",
          "Fitted values outside 0–100%"
        ),
        Result = c(
          sprintf(
            "%.1f–%.1f%%",
            fit$predicted_min[1],
            fit$predicted_max[1]
          ),
          sprintf(
            "%.2f%%",
            fit$percent_outside_0_100[1]
          )
        )
      )
    )
  }
  
  # 7. Display table ------------------------------------------
  
  knitr::kable(
    table,
    align = c("l", "r")
  )
}


plot_temporal_qq <- function(model, title) {
  r <- model$std.rsd
  r <- r[is.finite(r)]
  if (length(r) < 2L) stop("No usable AR(1)-adjusted residuals for the Q-Q plot.")

  set.seed(123)
  r <- sample(r, min(10000L, length(r)))
  stats::qqnorm(r, main = title, pch = 16, cex = 0.35)
  stats::qqline(r, col = "red", lwd = 1.5)
}

plot_model_qq <- function(model, title) {
  plot_temporal_qq(model, title)
}

# 7. Annual metric tables with model-based 95% intervals -----------------------

# Metric definitions and interval calculations remain in the analytical R/ files.
# This helper only selects, labels and formats their stored results.
show_temporal_metrics <- function(ci, response = c("HR", "TB")) {
  response <- match.arg(response)

  if (response == "HR") {
    specs <- tibble::tibble(
      field = c(
        "minimum_value", "maximum_value", "amplitude", "reduction_percent",
        "spring_duration", "post_duration", "turning_value", "winter_duration"
      ),
      Metric = c(
        "Annual minimum", "Spring maximum", "Annual amplitude",
        "Reduction from maximum", "Spring activation (20–80%)",
        "Post-peak decline (20–80%)", "Autumn shoulder",
        "Winter downregulation (20–80%)"
      ),
      unit = c("bpm", "bpm", "bpm", "%", "days", "days", "bpm", "days"),
      start = c(
        "minimum_day", "maximum_day", NA, NA,
        "spring_20", "post_20", "turning_day", "winter_20"
      ),
      end = c(NA, NA, NA, NA, "spring_80", "post_80", NA, "winter_80")
    )
  } else {
    specs <- tibble::tibble(
      field = c(
        "minimum_value", "maximum_value", "amplitude", "spring_duration",
        "autumn_duration", "elevated_phase_duration", "low_phase_duration"
      ),
      Metric = c(
        "Annual minimum", "Annual maximum", "Annual amplitude",
        "Spring transition (20–80%)", "Autumn transition (20–80%)",
        "Elevated-temperature phase", "Low-temperature phase"
      ),
      unit = c("°C", "°C", "°C", "days", "days", "days", "days"),
      start = c(
        "minimum_day", "maximum_day", NA, "spring_20", "autumn_20",
        "spring_80", "autumn_80"
      ),
      end = c(NA, NA, NA, "spring_80", "autumn_80", "autumn_20", "spring_20")
    )
  }

  get_metric <- function(field) {
    x <- ci[ci$field == field, ]
    if (nrow(x) != 1L) stop("Missing or duplicated metric: ", field)
    x
  }

  result <- purrr::pmap_dfr(specs, function(field, Metric, unit, start, end) {
    x <- get_metric(field)
    digits <- if (unit == "°C") 3L else 1L
    estimate_text <- if (all(is.finite(c(x$estimate, x$lower_95, x$upper_95)))) {
      sprintf(
        "%.*f (%.*f–%.*f) %s", digits, x$estimate,
        digits, x$lower_95, digits, x$upper_95, unit
      )
    } else {
      "Not estimable"
    }

    date_text <- ""
    if (!is.na(start) && is.na(end)) {
      d <- get_metric(start)
      date_text <- paste0(
        report_day(d$estimate), " (", report_day(d$lower_95),
        "–", report_day(d$upper_95), ")"
      )
    }
    if (!is.na(start) && !is.na(end)) {
      d1 <- get_metric(start)
      d2 <- get_metric(end)
      date_text <- paste0(report_day(d1$estimate), "–", report_day(d2$estimate))
    }

    tibble::tibble(
      Metric = Metric,
      `Estimate (95% CI)` = estimate_text,
      `Date / period` = date_text
    )
  })

  knitr::kable(result, align = c("l", "r", "l"))
}


# 9. Model-derived annual variation in diel amplitude ------------

show_temporal_diel_metrics <- function(
    metrics,
    response = c("HR", "TB")
) {
  
  response <- match.arg(response)
  
  # 1. Units and formatting -----------------------------------
  
  digits <- if (response == "HR") 1L else 3L
  unit <- if (response == "HR") "bpm" else "°C"
  
  report_clock <- function(hours) {
    
    minutes <- as.integer(
      round((hours %% 24) * 60)
    ) %% 1440L
    
    text <- sprintf(
      "%02d:%02d",
      minutes %/% 60L,
      minutes %% 60L
    )
    
    text[!is.finite(hours)] <- "—"
    
    text
  }
  
  # 2. Find a specific metric -------------------------------
  
  get_metric <- function(key) {
    
    x <- metrics[
      metrics$metric == key, ,
      drop = FALSE
    ]
    
    if (nrow(x) != 1L) {
      stop("Missing or repeated diel metric: ", key)
    }
    
    x
  }
  
  # 3. Format values and confidence intervals ----------------
  
  format_measurement <- function(x) {
    
    fmt <- paste0("%.", digits, "f")
    
    paste0(
      sprintf(fmt, x$estimate), " (",
      sprintf(fmt, x$lower_95), "–",
      sprintf(fmt, x$upper_95), ") ",
      unit
    )
  }
  
  format_date <- function(key) {
    
    if (is.na(key)) return("—")
    
    x <- get_metric(key)
    
    paste0(
      report_day(x$estimate), " (",
      report_day(x$lower_95), "–",
      report_day(x$upper_95), ")"
    )
  }
  
  format_time <- function(key) {
    
    if (is.na(key)) return("—")
    
    x <- get_metric(key)
    
    paste0(
      report_clock(x$estimate), " (",
      report_clock(x$lower_95), "–",
      report_clock(x$upper_95), ")"
    )
  }
  
  # 4. Define the table rows ----------------------------------
  
  specs <- tibble::tibble(
    
    Metric = c(
      "Mean daily diel amplitude",
      "Smallest diel amplitude",
      "Daily minimum on smallest-amplitude day",
      "Daily maximum on smallest-amplitude day",
      "Largest diel amplitude",
      "Daily minimum on largest-amplitude day",
      "Daily maximum on largest-amplitude day",
      "Largest minus smallest diel amplitude"
    ),
    
    value_key = c(
      "mean_amplitude",
      "minimum_amplitude",
      "weakest_daily_minimum_value",
      "weakest_daily_maximum_value",
      "maximum_amplitude",
      "strongest_daily_minimum_value",
      "strongest_daily_maximum_value",
      "amplitude_range"
    ),
    
    date_key = c(
      NA_character_,
      "minimum_day",
      "minimum_day",
      "minimum_day",
      "maximum_day",
      "maximum_day",
      "maximum_day",
      NA_character_
    ),
    
    clock_key = c(
      NA_character_,
      NA_character_,
      "weakest_daily_minimum_hour",
      "weakest_daily_maximum_hour",
      NA_character_,
      "strongest_daily_minimum_hour",
      "strongest_daily_maximum_hour",
      NA_character_
    )
  )
  
  # 5. Assemble the table -------------------------------------
  
  table <- purrr::pmap_dfr(
    specs,
    function(Metric, value_key, date_key, clock_key) {
      
      tibble::tibble(
        Metric = Metric,
        
        `Estimate (95% CI)` =
          format_measurement(get_metric(value_key)),
        
        `Date (95% CI)` =
          format_date(date_key),
        
        `Clock time (95% CI)` =
          format_time(clock_key)
      )
    }
  )
  
  knitr::kable(
    table,
    align = c("l", "r", "l", "l")
  )
}

