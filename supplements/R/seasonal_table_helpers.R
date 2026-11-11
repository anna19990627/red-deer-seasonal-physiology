# =============================================================================
# SUPPLEMENT FORMATTING | SEASONAL RESULTS
# =============================================================================
# Source from supplement.qmd in addition to report_helpers.R.
# Statistical calculations belong to R/seasonal_results.R, not here.

show_seasonal_metrics <- function(intervals,
                                  focal = c("feeding_all", "feeding_raetikon", "feeding", "sex", "population"),
                                  kind = c("contrast", "trajectory"),
                                  response = c("HR", "TB", "activity")) {
  focal <- match.arg(focal)
  kind <- match.arg(kind)
  response <- match.arg(response)
  
  x <- intervals |>
    dplyr::filter(.data$focal == .env$focal, .data$kind == .env$kind)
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
  
  format_day <- function(x) {
    if (!is.finite(x)) return("—")
    d <- as.Date("2001-01-01") + ((round(x) - 1L) %% 365L)
    paste(format(d, "%d"), month.abb[as.integer(format(d, "%m"))])
  }
  
  format_interval <- function(estimate, low, high, field) {
    if (grepl("_doy$", field)) {
      paste0(format_day(estimate), " (", format_day(low), "–",
             format_day(high), ")")
    } else {
      digits <- if (response == "TB") 3L else 1L
      paste0(
        sprintf(paste0("%.", digits, "f"), estimate), " (",
        sprintf(paste0("%.", digits, "f"), low), "–",
        sprintf(paste0("%.", digits, "f"), high), ") ", unit
      )
    }
  }
  
  x <- x |>
    dplyr::mutate(
      `Comparison` = group,
      Metric = unname(metric_names[metric]),
      `Estimate (95% interval)` = mapply(
        format_interval, estimate, lower_95, upper_95, metric,
        USE.NAMES = FALSE
      )
    ) |>
    dplyr::select(`Comparison`, Metric, `Estimate (95% interval)`)
  
  knitr::kable(x, align = c("l", "l", "r"))
}
