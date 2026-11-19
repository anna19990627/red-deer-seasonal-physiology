# =============================================================================
# SHARED SUPPLEMENTARY TABLE FORMATTING
# =============================================================================

# Input: prepared report summaries and model terms (not raw physiological data).
# Standardise numeric/text tables for HTML and Word; no model fitting or metrics.
# These functions are shared by temporal, seasonal and HFI report helpers.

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


# 2. Clock-time formatting -----------------------------------------------------
# Convert decimal hour to HH:MM on a circular 24-hour clock for report tables.

report_clock <- function(hours) {
  result <- rep("—", length(hours))
  valid <- is.finite(hours)
  minutes <- as.integer(round((hours[valid] %% 24) * 60)) %% 1440L
  result[valid] <- sprintf("%02d:%02d", minutes %/% 60L, minutes %% 60L)
  result
}

# 3. Readable population and model-term names ------------------------------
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
      result[i] <- "High HFI – diel deviation from Low HFI"
    } else if (grepl("^population[^_\\(]", x[i])) {
      population <- sub("^population", "", x[i])
      result[i] <- paste0(population_display_name(population), " – baseline difference vs ", reference)
    } else result[i] <- x[i] # Do not guess the meaning of an unknown model term.
  }
  if (!is.null(model) && length(model$smooth) > 0L) {
    smooth_labels <- vapply(model$smooth, function(s) s$label, character(1))
    if (any(grepl("^s\\(Hour\\):HFI_by", smooth_labels))) {
      result[x == "s(Hour)"] <- "Diel rhythm (Low HFI reference)"
    }
  }
  result
}
