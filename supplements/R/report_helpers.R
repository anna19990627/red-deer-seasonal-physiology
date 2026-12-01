# =============================================================================
# SUPPLEMENTARY REPORT | TABLE AND FIGURE HELPERS
# =============================================================================

# 1. Read the completed pipeline ----------------------------------------------

REPORT_TARGETS <- list(
  overview = "data_summaries",
  support = "sample_support",
  selection = c(hr = "temporal_hr_selection", tb = "temporal_tb_selection"),
  models = c(hr = "temporal_hr_final", tb = "temporal_tb_final"),
  validation = c(hr = "temporal_hr_validation", tb = "temporal_tb_validation"),
  intervals = c(hr = "temporal_hr_intervals", tb = "temporal_tb_intervals"),
  observed_plots = c(hr = "temporal_hr_obs_plot", tb = "temporal_tb_obs_plot"),
  diel = c(hr = "temporal_hr_diel", tb = "temporal_tb_diel"),
  diel_observed_plots = c(
    hr = "temporal_hr_diel_observed_plot", tb = "temporal_tb_diel_observed_plot"
  ),
  mean_diel_plot = "temporal_mean_diel_supp_plot",
  seasonal_selection = c(
    hr = "seasonal_hr_selection", tb = "seasonal_tb_selection",
    activity = "seasonal_activity_selection",
    activity_max = "seasonal_activity_max_selection"
  ),
  seasonal_models = c(
    hr = "seasonal_hr_final", tb = "seasonal_tb_final", activity = "seasonal_activity_final",
    activity_max = "seasonal_activity_max_final"
  ),
  seasonal_validation = c(
    hr = "seasonal_hr_validation", tb = "seasonal_tb_validation",
    activity = "seasonal_activity_validation",
    activity_max = "seasonal_activity_max_validation"
  ),
  seasonal_intervals = c(
    hr = "seasonal_hr_intervals", tb = "seasonal_tb_intervals",
    activity = "seasonal_activity_intervals",
    activity_max = "seasonal_activity_max_intervals"
  ),
  seasonal_sex_supplement = c(
    hr = "seasonal_hr_sex_supp_plot", tb = "seasonal_tb_sex_supp_plot",
    activity = "seasonal_activity_sex_supp_plot",
    activity_max = "seasonal_activity_max_sex_supp_plot"
  ),
  seasonal_feeding_supplement = c(
    hr = "seasonal_hr_feeding_supp_plot", tb = "seasonal_tb_feeding_supp_plot",
    activity = "seasonal_activity_feeding_supp_plot"
  ),
  hfi_selection = c(
    hr_summer = "hfi_hr_summer_selection",
    hr_winter = "hfi_hr_winter_selection",
    tb_summer = "hfi_tb_summer_selection",
    tb_winter = "hfi_tb_winter_selection",
    activity_summer = "hfi_activity_summer_selection",
    activity_winter = "hfi_activity_winter_selection"
  ),
  hfi_models = c(
    hr_summer = "hfi_hr_summer_final",
    hr_winter = "hfi_hr_winter_final",
    tb_summer = "hfi_tb_summer_final",
    tb_winter = "hfi_tb_winter_final",
    activity_summer = "hfi_activity_summer_final",
    activity_winter = "hfi_activity_winter_final"
  ),
  hfi_validation = c(
    hr_summer = "hfi_hr_summer_validation",
    hr_winter = "hfi_hr_winter_validation",
    tb_summer = "hfi_tb_summer_validation",
    tb_winter = "hfi_tb_winter_validation",
    activity_summer = "hfi_activity_summer_validation",
    activity_winter = "hfi_activity_winter_validation"
  ),
  hfi_metrics = c(
    hr_summer = "hfi_hr_summer_metrics",
    hr_winter = "hfi_hr_winter_metrics",
    tb_summer = "hfi_tb_summer_metrics",
    tb_winter = "hfi_tb_winter_metrics",
    activity_summer = "hfi_activity_summer_metrics",
    activity_winter = "hfi_activity_winter_metrics"
  ),
  hfi_combined_main_figure = "hfi_combined_main_figure",
  hfi_combined_supplement_figure = "hfi_combined_supplement_figure",
  hfi_pooled_association = "hfi_feeding_pooled_association"
)

load_report_data <- function(store = "../_targets", reader = targets::tar_read_raw) {
  read_group <- function(target_names) {
    if (length(target_names) == 1L && is.null(names(target_names))) {
      return(reader(target_names, store = store))
    }
    lapply(target_names, function(name) reader(name, store = store))
  }
  report <- lapply(REPORT_TARGETS, read_group)
  report$overview <- report$overview$population_overview
  for (group in c("selection", "seasonal_selection", "hfi_selection")) {
    report[[group]] <- lapply(report[[group]], function(x) {
      x[c("selection", "best_model_name")]
    })
  }
  report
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
  
  out <- rep("—", length(x))
  
  valid <- is.finite(x) & x >= 0 & x <= 1
  
  # Very small p-values
  small <- valid & x < 0.001
  out[small] <- "<0.001"
  
  # More precision near 0.001
  medium <- valid & x >= 0.001 & x < 0.01
  out[medium] <- sprintf("%.4f", x[medium])
  
  # Other p-values
  large <- valid & x >= 0.01
  out[large] <- sprintf("%.3f", x[large])
  
  out
}

report_day <- function(x) {
  d <- as.Date("2001-01-01") + ((round(x) - 1) %% 365)
  value <- paste(format(d, "%d"), month.abb[as.integer(format(d, "%m"))])
  value[!is.finite(x)] <- "—"
  value
}

readable_temporal_term <- function(x) readable_model_term(x)

# 3. Study populations and sample support -------------------------------------

create_overview_table <- function(complete_data) {
  population_labels <- POPULATION_DISPLAY_NAMES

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

  report_table(table, align = c("l", "c", "r", "r", "r", "c", "r"))
}

show_support <- function(support, analysis_name) {
  
  # 1. Select analysis and relevant responses ------------------
  
  x <- support |>
    dplyr::filter(analysis == analysis_name) |>
    dplyr::filter(
      analysis_name != "temporal" | response != "activity"
    ) |>
    
    # 2. Format table columns ----------------------------------
  
  dplyr::mutate(
    Variable = dplyr::recode(
      response,
      HR = "Stationary heart rate",
      TB = "Rumen temperature",
      activity = if (analysis_name == "seasonal") {
        "Activity: daily median"
      } else {
        "Activity"
      },
      activity_max = "Activity: daily maximum of hourly medians"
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
  
  report_table(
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
      `Akaike weight` = report_number(Akaike_weight, 3)
    )
  
  report_table(
    x,
    align = c("l", "l", rep("r", 5))
  )
}

# 5. Final-model summaries ----------------------------------------------------

show_model_summary <- function(model, name, show_fit = TRUE) {
  s <- summary(model)
  digits <- if (name == "Rumen temperature") 4L else 3L

  cat("\n**Parametric coefficients**\n\n")
  p <- s$p.table
  parametric <- tibble::tibble(
    Term = readable_model_term(rownames(p), model),
    Estimate = report_number(p[, 1], digits),
    `Std. error` = report_number(p[, 2], digits),
    `t-value` = report_number(p[, 3], 2),
    `p-value` = report_p_value(p[, 4])
  )
  cat(report_table(parametric, format = "pipe", row.names = FALSE,
                   align = c("l", "r", "r", "r", "r")), sep = "\n")

  cat("\n\n**Smooth terms**\n\n")
  sm <- s$s.table
  smooth <- tibble::tibble(
    Term = readable_model_term(rownames(sm), model),
    edf = report_number(sm[, 1], 2),
    `Ref. df` = report_number(sm[, 2], 2),
    `Test statistic` = report_number(sm[, 3], 2),
    `Approximate p-value` = report_p_value(sm[, 4])
  )
  cat(report_table(smooth, format = "pipe", row.names = FALSE,
                   align = c("l", "r", "r", "r", "r")), sep = "\n")

  if (show_fit) {
    cat(sprintf(
      "\n\n**Model fit:** Adjusted R² = %.3f; deviance explained = %.1f%%; n = %s.\n\n",
      s$r.sq,
      100 * s$dev.expl,
      report_number(stats::nobs(model))
    ))
  }
}

# 6. Validation tables and residual plots -------------------------------------

# Model validation: temporal and seasonal analyses ---------------

show_validation <- function(
    validation,
    response = c("hr", "tb", "activity"),
    analysis = c("temporal", "seasonal", "hfi"), as_data = FALSE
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
  } else if (analysis == "seasonal") {
    grep("^s\\(doy\\)", rownames(basis), value = TRUE)
  } else {
    grep("^(s|ti)\\((Hour|season_day)", rownames(basis), value = TRUE)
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
      "Minimum k-index",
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
  
  if (as_data) return(table)

  # 7. Display table ------------------------------------------
  
  report_table(
    table,
    align = c("l", "r")
  )
}


show_full_validation <- function(validation, response, analysis = "temporal", model = NULL) {
  cat(as.character(show_validation(validation, response, analysis)), sep = "\n")
  cat("\n\n**Basis-dimension checks** (— denotes unavailable/not applicable)\n\n")
  basis <- tibble::rownames_to_column(as.data.frame(validation$basis), "Term")
  basis$Term <- readable_model_term(basis$Term, model)
  cat(report_table(basis, format = "pipe", digits = 3), sep = "\n")
  cat("\n\n**Concurvity** (full model checks, including penalised terms)\n\n")
  concurvity <- tibble::rownames_to_column(as.data.frame(t(validation$concurvity)), "Term")
  concurvity$Term <- readable_model_term(concurvity$Term, model)
  cat(report_table(concurvity, format = "pipe", digits = 3), sep = "\n")
  cat("\n\n")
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
  
  if (identical(model$family$family, "gaussian")) {
    
    plot_temporal_qq(model, title)
    
  } else {
    
    set.seed(123)
    
    mgcv::qq.gam(
      model,
      rep = 0,
      type = "deviance",
      main = title,
      pch = 16,
      cex = 0.35
    )
  }
}

# 7. Annual metric tables with model-based 95% intervals -----------------------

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
        "Annual reduction from maximum to minimum", "Spring activation (20–80%)",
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
    estimate_text <- if (is.finite(x$estimate)) {
      paste(report_interval(x$estimate, x$lower_95, x$upper_95, digits), unit)
    } else "—"

    date_text <- "—"
    if (!is.na(start) && is.na(end)) {
      d <- get_metric(start)
      date_text <- report_labelled_interval(d$estimate, d$lower_95, d$upper_95, report_day)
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

  report_table(result, align = c("l", "r", "l"))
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
    if (!is.finite(x$estimate)) return("—")
    paste(report_interval(x$estimate, x$lower_95, x$upper_95, digits), unit)
  }
  
  format_date <- function(key) {
    
    if (is.na(key)) return("—")
    
    x <- get_metric(key)
    
    report_labelled_interval(x$estimate, x$lower_95, x$upper_95, report_day)
  }
  
  format_time <- function(key) {
    
    if (is.na(key)) return("—")
    
    x <- get_metric(key)
    
    report_labelled_interval(x$estimate, x$lower_95, x$upper_95, report_clock)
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
  
  report_table(
    table,
    align = c("l", "r", "l", "l")
  )
}

## final model settings

show_model_settings <- function(report) {
  
  models <- c(
    setNames(
      report$models,
      paste("Temporal", names(report$models))
    ),
    setNames(
      report$seasonal_models,
      paste("Seasonal", names(report$seasonal_models))
    ),
    setNames(
      report$hfi_models,
      paste("HFI", names(report$hfi_models))
    )
  )
  
  get_basis <- function(s) {
    
    if (inherits(s, "random.effect")) {
      return(NA_character_)
    }
    
    if (!is.null(s$margin)) {
      
      k <- vapply(
        s$margin,
        function(m) m$bs.dim,
        numeric(1)
      )
      
      return(paste0(
        paste(s$term, collapse = " × "),
        ": ", paste(k, collapse = " × ")
      ))
    }
    
    label <- if (!is.null(s$by) &&
                 !is.na(s$by) &&
                 s$by != "NA") {
      paste(s$term, "by", s$by)
    } else {
      paste(s$term, collapse = ", ")
    }
    
    paste0(label, ": ", s$bs.dim)
  }
  
  settings <- dplyr::bind_rows(
    lapply(names(models), function(name) {
      
      model <- models[[name]]
      
      gaussian <- model$family$family == "gaussian"
      
      theta <- if (!gaussian) {
        model$family$getTheta(TRUE)
      } else {
        c(NA_real_, NA_real_)
      }
      
      basis <- vapply(
        model$smooth, get_basis, character(1)
      )
      
      tibble::tibble(
        Model = name,
        Family = if (gaussian) "Gaussian" else "Student-t",
        `Basis dimensions (k)` = paste(
          unique(basis[!is.na(basis)]),
          collapse = "; "
        ),
        `AR(1) rho` = model$AR1.rho,
        `Student-t df` = theta[1],
        `Student-t scale` = theta[2]
      )
    })
  )
  
  report_table(settings)
}