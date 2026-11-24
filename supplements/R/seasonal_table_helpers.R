# =============================================================================
# SUPPLEMENT FORMATTING | SEASONAL RESULTS
# =============================================================================

show_seasonal_support <- function(support) {
  table <- support |>
    dplyr::transmute(
      Population = population_display_name(population),
      Feeding = dplyr::recode(winter_feeding, no = "Unfed", yes = "Fed"),
      Sex = dplyr::recode(sex, f = "Female", m = "Male"),
      Animals = report_number(n_animals),
      `Animal-days` = report_number(n_animal_days),
      Support = ifelse(n_animal_days == 0L, "Unobserved combination", "Observed")
    )
  report_table(table, align = c("l", "l", "l", "r", "r", "l"))
}

show_seasonal_metrics <- function(intervals,
                                  focal = c("feeding_all", "feeding_raetikon", "feeding", "sex_all", "sex", "population"),
                                  kind = c("contrast", "trajectory", "both"),
                                  response = c("HR", "TB", "activity")) {
  focal <- match.arg(focal)
  kind <- match.arg(kind)
  response <- match.arg(response)
  
  x <- intervals |>
    dplyr::filter(.data$focal == .env$focal,
                  .env$kind == "both" | .data$kind == .env$kind)
  if (!nrow(x)) stop("No seasonal metrics match focal=", focal, ", kind=", kind)
  
  units <- c(HR = "bpm", TB = "°C", activity = "%")
  unit <- units[[response]]
  
  metric_names <- c(
    annual_mean = "Annual mean",
    winter_mean = "Winter mean (Dec–Feb)",
    summer_mean = "Summer mean (Jun–Aug)",
    annual_minimum = "Annual minimum",
    minimum_doy = "Date of minimum",
    annual_maximum = "Annual maximum",
    maximum_doy = "Date of maximum",
    annual_amplitude = "Annual amplitude",
    maximum_absolute_contrast = "Largest absolute daily contrast",
    max_contrast_doy = "Date of largest daily contrast"
  )
  
  # Use the same calendar formatter as the temporal supplementary tables.
  # The date uncertainty is circular and has already been calculated upstream.

  format_interval <- function(estimate, low, high, field, metric_kind) {
    if (!is.finite(estimate)) return("—")
    
    if (grepl("_doy$", field)) {
      report_labelled_interval(estimate, low, high, report_day)
    } else {
      digits <- if (response == "TB") 3L else 1L
      
      metric_unit <- if (
        response == "activity" &&
        (metric_kind == "contrast" || field == "annual_amplitude")
      ) {
        "percentage points"
      } else {
        unit
      }
      
      paste(report_interval(estimate, low, high, digits), metric_unit)
    }
  }
  
  x <- x |>
    dplyr::mutate(
      `Comparison` = group,
      Metric = unname(metric_names[metric]),
      `Estimate (95% CI)` = mapply(
        format_interval, estimate, lower_95, upper_95, metric, kind,
        USE.NAMES = FALSE
      ),
      `Valid draws` = paste0(n_valid, "/", n_draws)
    ) |>
    dplyr::select(`Comparison`, Metric, `Estimate (95% CI)`, `Valid draws`)
  
  report_table(x, align = c("l", "l", "r", "r"))
}
