# =============================================================================
# SHARED SUPPLEMENTARY TABLE FORMATTING
# =============================================================================
# Input: prepared report summaries and model terms (not raw physiological data).
# Standardise numeric/text tables for HTML and Word; no model fitting or metrics.
# These functions are shared by temporal, seasonal and HFI report helpers.
# Functions only: sourcing this file does not render tables or analyses.
report_table <- function(x, align = NULL, digits = 3L, format = NULL, row.names = FALSE, ...) {
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  if (is.null(align)) align <- ifelse(vapply(x, is.numeric, logical(1)), "r", "l")
  for (j in seq_along(x)) {
    value <- x[[j]]
    if (is.numeric(value)) {
      precision <- if (all(!is.finite(value) | value == floor(value))) 0L else digits
      value <- if (grepl("p-value$", names(x)[j])) report_p_value(value) else report_number(value, precision)
    } else value <- as.character(value)
    value[is.na(value) | value %in% c("NA", "NaN", "Not applicable", "Not estimable", "Not supplied")] <- "—"
    x[[j]] <- value
  }
  headings <- c("k'" = "Basis rank", "worst" = "Worst", "observed" = "Observed", "estimate" = "Estimate")
  known <- names(x) %in% names(headings)
  names(x)[known] <- unname(headings[names(x)[known]])
  # Always pipe: auto-format HTML tables emitted through cat() can become raw
  # text under nested results:asis chunks. Pandoc converts this to native Word
  # tables and HTML tables using the same headings, alignment and text.
  knitr::kable(x, format = "pipe", align = align, row.names = row.names, ...)
}

emit_report_table <- function(x, ...) {
  cat("\n\n", as.character(report_table(x, ...)), "\n\n", sep = "\n")
  invisible(NULL)
}

report_interval <- function(estimate, lower, upper, digits = 3L) {
  report_labelled_interval(estimate, lower, upper, function(x) report_number(x, digits))
}

report_labelled_interval <- function(estimate, lower, upper, formatter) {
  interval <- ifelse(is.finite(lower) & is.finite(upper),
                     paste0(formatter(lower), "–", formatter(upper)), "—")
  ifelse(is.finite(estimate), paste0(formatter(estimate), " (", interval, ")"), "—")
}

# Avoid displaying negative zero after rounding.
report_selection_number <- function(x, digits = 2L) {
  out <- report_number(x, digits)
  rounded_zero <- is.finite(x) & round(x, digits) == 0
  
  out[rounded_zero] <- formatC(
    0, format = "f", digits = digits
  )
  
  out
}

# Show which candidate models are compared.
report_comparison_label <- function(x) {
  
  pairs <- c(
    # Temporal
    "Add annual rhythm" = "M0 → M1",
    "Add diel rhythm" = "M0 → M2",
    "Add temporal interaction" = "M3 → M4",
    
    # Seasonal
    "Feeding main effect" = "M0 → M1",
    "Feeding-specific annual trajectory" = "M1 → M2",
    "Sex main effect" = "M0 → M3",
    "Sex-specific annual trajectory" = "M3 → M4",
    "Sex effects added to feeding model" = "M2 → M5",
    "Feeding effects added to sex model" = "M4 → M5",
    "Population effects added to feeding model" = "M2 → M6",
    "Population effects added to feeding and sex model" = "M5 → M7",
    "Sex effects added to feeding and population model" = "M6 → M7",
    
    # HFI
    "Add mean HFI effect" = "M0 → M1",
    "Add HFI diel deviation" = "M1 → M2"
  )
  
  out <- as.character(x)
  matched <- !is.na(pairs[out])
  
  out[matched] <- paste0(
    unname(pairs[out[matched]]),
    ": ",
    out[matched]
  )
  
  out
}

# 2. Clock-time formatting -----------------------------------------------------
# Convert decimal hour to HH:MM on a circular 24-hour clock for report tables.

report_clock <- function(hours) {
  result <- rep("—", length(hours))
  valid <- is.finite(hours)
  minutes <- as.integer(round((hours[valid] %% 24) * 60)) %% 1440L
  result[valid] <- sprintf("%02d:%02d", minutes %/% 60L, minutes %% 60L)
  result
}

# 3. Human-readable population and model-term names ----------------------------
POPULATION_DISPLAY_NAMES <- c(allentsteig = "Allentsteig", black_forest = "Black Forest",
                              czechia = "Šumava", raetikon = "Rätikon", kaprun = "Kaprun", switzerland = "St.Gallen")

population_display_name <- function(x) {
  result <- unname(POPULATION_DISPLAY_NAMES[as.character(x)])
  result[is.na(result)] <- as.character(x)[is.na(result)]
  result
}

readable_model_term <- function(x, model = NULL) {
  reference <- if (!is.null(model$xlevels$population)) model$xlevels$population[1] else "raetikon"
  reference <- population_display_name(reference)
  labels <- c("(Intercept)" = "Intercept (reference groups)",
              "(para)" = "Parametric terms", "para" = "Parametric terms",
              "s(doy)" = "Annual rhythm", "s(Hour)" = "Diel rhythm",
              "s(season_day)" = "Within-season trend",
              "ti(Hour,doy)" = "Seasonal modulation of the diel rhythm",
              "ti(Hour,season_day)" = "Within-season modulation of the diel rhythm",
              "ti(season_day,Hour)" = "Within-season modulation of the diel rhythm",
              "s(population)" = "Population (random intercept)", "s(ID)" = "Individual (random intercept)",
              "winter_feedingyes" = "Fed vs unfed – baseline difference",
              "sexm" = "Male vs female – baseline difference",
              "s(doy):feeding_byyes" = "Feeding – seasonal deviation",
              "s(doy):sex_bym" = "Sex – seasonal deviation",
              "HFI_classHigh HFI" = "High vs low HFI – baseline difference",
              "s(Hour):HFI_classLow HFI" = "Low HFI – diel rhythm",
              "s(Hour):HFI_classHigh HFI" = "High HFI – diel rhythm",
              "s(Hour):HFI_byHigh HFI" = "High HFI – diel deviation from Low HFI")
  result <- unname(labels[x])
  for (i in which(is.na(result))) {
    if (grepl("^s\\(doy\\):population_by", x[i])) {
      population <- sub("^s\\(doy\\):population_by", "", x[i])
      result[i] <- paste0(population_display_name(population), " – seasonal deviation vs ", reference)
    } else if (grepl("^s\\(Hour\\):HFI_by", x[i])) {
      # Allow mgcv versions to use slightly different ordered-factor labels.
      result[i] <- "High HFI – diel deviation from Low HFI"
    } else if (grepl("^population[^_\\(]", x[i])) {
      population <- sub("^population", "", x[i])
      result[i] <- paste0(population_display_name(population), " – baseline difference vs ", reference)
    } else result[i] <- x[i] # Do not guess the meaning of an unknown model term.
  }
  # Under M2 the shared s(Hour) belongs to the Low-HFI reference class.
  if (!is.null(model) && length(model$smooth) > 0L) {
    smooth_labels <- vapply(model$smooth, function(s) s$label, character(1))
    if (any(grepl("^s\\(Hour\\):HFI_by", smooth_labels))) {
      result[x == "s(Hour)"] <- "Diel rhythm (Low HFI reference)"
    }
  }
  result
}

# =============================================================================
# HFI-specific report inputs, formatted using the same shared report_table()
# as the temporal and seasonal outputs. No hfi_table_helpers.R is required.
# =============================================================================

# 1. Combine paired-season results ---------------------------------------------
# Keep summer and winter together without changing target values.

hfi_season_rows <- function(results, field) {
  
  if (!all(c("Summer", "Winter") %in% names(results))) {
    stop("HFI report results must contain Summer and Winter.")
  }
  
  dplyr::bind_rows(lapply(c("Summer", "Winter"), function(season) {
    if (is.null(results[[season]][[field]])) {
      stop("Missing HFI report field: ", season, "$", field)
    }
    dplyr::mutate(results[[season]][[field]], Season = season, .before = 1L)
  }))
}

# 2. HFI candidate rankings and targeted comparisons --------------------------

show_hfi_ranking <- function(results) {
  
  ranking <- hfi_season_rows(results, "selection") |>
    dplyr::arrange(
      factor(Season, levels = c("Summer", "Winter")),
      AIC
    )
  
  required <- c(
    "model", "structure", "n", "df",
    "AIC", "delta_AIC", "Akaike_weight"
  )
  
  missing <- setdiff(required, names(ranking))
  
  if (length(missing)) {
    stop(
      "HFI ranking is missing: ",
      paste(missing, collapse = ", ")
    )
  }
  
  x <- ranking |>
    dplyr::transmute(
      Season,
      Model = model,
      Structure = structure,
      n = report_number(n),
      df = report_number(df, 2L),
      AIC = report_number(AIC, 1L),
      `ΔAIC` = report_number(delta_AIC, 1L),
      `Akaike weight` = report_number(Akaike_weight, 3L)
    )
  
  report_table(
    x,
    align = c("l", "l", "l", rep("r", 5L))
  )
}

# 3. Fitted HFI model summaries -------------------------------------------------
# Share the report_table() formatter, but do not emit an extra "Model fit"
# paragraph: in a Quarto table float it can overwrite the intended caption.
# Fit statistics remain available in the validation table.

show_hfi_models <- function(models, name) {
  for (season in c("Summer", "Winter")) {
    model <- models[[season]]
    if (is.null(model)) stop("Missing HFI model: ", season)
    s <- summary(model)
    digits <- if (identical(name, "Rumen temperature")) 4L else 3L
    
    cat("\n\n**", season, "**\n\n", sep = "")
    cat("**Parametric coefficients**\n\n")
    p <- s$p.table
    parametric <- tibble::tibble(
      Term = readable_model_term(rownames(p), model),
      Estimate = report_number(p[, 1L], digits),
      `Std. error` = report_number(p[, 2L], digits),
      `t-value` = report_number(p[, 3L], 2L),
      `p-value` = report_p_value(p[, 4L])
    )
    emit_report_table(parametric, align = c("l", "r", "r", "r", "r"))
    
    cat("\n\n**Smooth terms**\n\n")
    sm <- s$s.table
    smooth <- tibble::tibble(
      Term = readable_model_term(rownames(sm), model),
      edf = report_number(sm[, 1L], 2L),
      `Ref. df` = report_number(sm[, 2L], 2L),
      `Test statistic` = report_number(sm[, 3L], 2L),
      `Approximate p-value` = report_p_value(sm[, 4L])
    )
    emit_report_table(smooth, align = c("l", "r", "r", "r", "r"))
  }
  invisible(NULL)
}

# 4. Model validation -----------------------------------------------------------
# Put the summer/winter diagnostics side by side; list basis/concurvity below.

show_hfi_validation <- function(results, models, response) {
  
  summer <- show_validation(results$Summer, response, "hfi", as_data = TRUE) |>
    dplyr::rename(Summer = Result)
  
  winter <- show_validation(results$Winter, response, "hfi", as_data = TRUE) |>
    dplyr::rename(Winter = Result)
  
  paired <- dplyr::full_join(summer, winter, by = "Diagnostic")
  emit_report_table(paired, align = c("l", "r", "r"))
  
  for (field in c("basis", "concurvity")) {
    
    heading <- if (field == "basis") "Basis-dimension checks" else "Concurvity"
    cat("\n\n**", heading, "**\n", sep = "")
    
    table <- dplyr::bind_rows(lapply(c("Summer", "Winter"), function(season) {
      x <- results[[season]][[field]]
      if (is.null(x)) stop("Missing HFI validation field: ", season, "$", field)
      if (field == "concurvity") x <- t(x)
      
      x <- tibble::rownames_to_column(as.data.frame(x), "Term")
      x$Term <- readable_model_term(x$Term, models[[season]])
      dplyr::mutate(x, Season = season, .before = 1L)
    }))
    
    emit_report_table(table, align = c("l", "l", rep("r", ncol(table) - 2L)))
  }
}

# 5. HFI diel metrics and simulated intervals ----------------------------------
# Values and circular extrema-time intervals come from simulate_hfi_metrics().
# Do not re-estimate minima, maxima or uncertainty in the report layer.

show_hfi_metrics <- function(results) {
  
  required <- c(
    "metric", "hour", "hour_lower_95", "hour_upper_95",
    "estimate", "lower", "upper", "unit"
  )
  
  format_time <- function(hour, lower, upper) {
    if (!is.finite(hour)) return("—")
    report_labelled_interval(hour, lower, upper, report_clock)
  }
  
  table <- dplyr::bind_rows(lapply(c("Summer", "Winter"), function(season) {
    
    result <- results[[season]]
    if (is.null(result$class_metrics) || is.null(result$contrasts)) {
      stop("Missing HFI simulated metrics for ", season, ".")
    }
    
    metrics <- dplyr::bind_rows(
      dplyr::mutate(result$class_metrics, Comparison = HFI_class),
      dplyr::mutate(result$contrasts, Comparison = "High minus low HFI")
    )
    
    missing <- setdiff(required, names(metrics))
    if (length(missing)) {
      stop(
        "Missing HFI simulated-metric columns: ", paste(missing, collapse = ", "),
        ". Rebuild the hfi_*_metrics targets using simulate_hfi_metrics()."
      )
    }
    
    digits <- if (identical(as.character(result$class_metrics$response[1L]), "TB")) {
      3L
    } else {
      1L
    }
    
    metrics |>
      dplyr::transmute(
        Season = season,
        Comparison,
        Metric = metric,
        `Estimate (95% CI)` = report_interval(
          estimate, lower, upper, digits = digits
        ),
        `Clock time (95% CI)` = mapply(
          format_time, hour, hour_lower_95, hour_upper_95,
          USE.NAMES = FALSE
        ),
        Unit = dplyr::if_else(unit == "degrees C", "°C", unit)
      )
  }))
  
  report_table(table, align = c("l", "l", "l", "r", "l", "l"))
}

# 6. Select one response for the HFI Quarto subsections ------------------------
# Preserve the nested structure used in _07_hfi.qmd.

hfi_response_report <- function(report, response) {
  
  response <- match.arg(response, c("hr", "tb", "activity"))
  
  groups <- c(
    selection = "hfi_selection",
    models = "hfi_models",
    validation = "hfi_validation",
    metrics = "hfi_metrics"
  )
  
  lapply(groups, function(group) {
    keys <- paste0(response, c("_summer", "_winter"))
    values <- report[[group]][keys]
    if (length(values) != 2L || any(vapply(values, is.null, logical(1)))) {
      stop("Incomplete HFI report target group: ", group, ", response: ", response)
    }
    stats::setNames(values, c("Summer", "Winter"))
  })
}

# 7. Descriptive HFI-feeding association ----------------------------------------
# Show Cramér's V as a descriptive summary; no independence test is implied.

show_hfi_pooled_association <- function(x) {
  
  table <- dplyr::transmute(
    x,
    Season = season,
    Populations = n_populations,
    Animals = n_animals,
    `Animal-days` = n_animal_days,
    `Cramér's V` = report_number(cramers_v, 3L)
  )
  
  report_table(table, align = c("l", rep("r", 4L)))
}

# 8. Paired Q-Q plots -----------------------------------------------------------
# Display AR(1)-adjusted residuals of summer and winter in one figure.

plot_hfi_qq_pair <- function(models, response) {
  
  old <- graphics::par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
  on.exit(graphics::par(old), add = TRUE)
  
  plot_model_qq(models$Summer, paste(response, "— Summer"))
  plot_model_qq(models$Winter, paste(response, "— Winter"))
  
  invisible(NULL)
}
