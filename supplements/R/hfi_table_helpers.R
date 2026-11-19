# =============================================================================
# SUPPLEMENT FORMATTING | HFI RESULTS
# =============================================================================

# Input: completed HFI selection, model, validation and metric targets.
# Display paired summer/winter tables, confidence intervals and Q-Q figures.
# All scientific estimates are calculated in hfi_predictions.R or the model code.
# Depends on shared report_helpers.R and table_formatting.R for formatting.

# 1. Combine paired-season results ---------------------------------------------
# Keep summer and winter together.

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

# 2. Model selection and candidate comparisons ---------------------------------
# Format ML/AIC candidate rankings and the two targeted nested comparisons.

show_hfi_selection <- function(results) {

  ranking <- hfi_season_rows(results, "selection") |>
    dplyr::transmute(
      Season,
      Model = model,
      df = report_number(df, 2L),
      AIC = report_number(AIC, 1L),
      `ΔAIC` = report_number(delta_AIC, 1L),
      `Akaike weight` = report_number(Akaike_weight, 3L),
      `Residual deviance` = report_number(residual_deviance, 1L)
    )

  emit_report_table(ranking, align = c("l", "l", rep("r", 5L)))

  comparisons <- hfi_season_rows(results, "comparisons") |>
    dplyr::transmute(
      Season,
      Comparison = comparison,
      `df added` = report_number(df_added, 2L),
      `Deviance reduction` = report_number(deviance_reduction, 1L),
      `Approximate p-value` = report_p_value(p_value)
    )

  cat("\n\n**Targeted comparisons**\n")
  emit_report_table(comparisons, align = c("l", "l", "r", "r", "r"))

  selected <- vapply(
    results[c("Summer", "Winter")],
    function(x) x$best_model_name,
    character(1)
  )

  cat("\nSelected candidates: ", paste(names(selected), selected,
      collapse = "; "), ".\n\n", sep = "")
}

# 3. Fitted-model summaries -----------------------------------------------------
# Reuse the shared model-summary formatter and its readable term names.

show_hfi_models <- function(models, name) {

  for (season in c("Summer", "Winter")) {
    if (is.null(models[[season]])) stop("Missing HFI model: ", season)
    cat("\n\n**", season, "**\n\n", sep = "")
    show_model_summary(models[[season]], name)
  }
}

# 4. Model validation -----------------------------------------------------------
# Put the summer/winter diagnostics side by side; basis/concurvity below.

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
# Show Cramér's V as a descriptive summary.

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
# Display AR(1)-adjusted residuals of summer and winter.

plot_hfi_qq_pair <- function(models, response) {

  old <- graphics::par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
  on.exit(graphics::par(old), add = TRUE)

  plot_model_qq(models$Summer, paste(response, "— Summer"))
  plot_model_qq(models$Winter, paste(response, "— Winter"))

  invisible(NULL)
}
