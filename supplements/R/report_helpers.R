library(dplyr)
library(readr)
library(knitr)


create_overview_table <- function(complete_data) {
  population_labels <- c(
    allentsteig = "Allentsteig",
    black_forest = "Black Forest",
    czechia = "Šumava",
    kaprun = "Kaprun",
    raetikon = "Rätikon",
    switzerland = "St. Gallen"
  )
  table_s1 <- complete_data %>%
    arrange(match(population, names(population_labels))) %>%
    transmute(
      Population = unname(population_labels[population]),
      
      `Study years` = if_else(
        first_year == last_year,
        as.character(first_year),
        paste0(first_year, "–", last_year)
      ),
      
      `Females (n)` = n_females,
      `Males (n)` = n_males,
      
      `Animal-days` = format(
        n_animal_days,
        big.mark = ",",
        scientific = FALSE,
        trim = TRUE
      ),
      
      `Winter feeding` = case_when(
        winter_feeding == "yes" ~ "Yes",
        winter_feeding == "no" ~ "No",
        winter_feeding == "both" ~ "Both",
        TRUE ~ "—"
      ),
      
      `HFI median (min–max)` = if_else(
        is.finite(hfi_median) &
          is.finite(hfi_min) &
          is.finite(hfi_max),
        
        sprintf(
          "%.1f (%.1f–%.1f)",
          hfi_median, hfi_min, hfi_max
        ),
        
        "—"
      )
    )
  
  kable(
    table_s1,
    align = c("l", "c", "r", "r", "r", "c", "r")
  )
}

show_support <- function(analysis_name) {
  
  x <- support %>%
    filter(analysis == analysis_name) %>%
    mutate(
      Variable = recode(
        response,
        HR = "Heart rate",
        TB = "Rumen temperature",
        activity = "Activity"
      ),
      Sex = recode(
        sex, f = "Female", m = "Male",
        .default = sex
      ),
      Animals = n_animals,
      Records = format(
        n_records, big.mark = ",",
        scientific = FALSE, trim = TRUE
      )
    )
  
  if (analysis_name == "hfi") {
    x <- x %>%
      select(Season = season, Variable, Sex, Animals, Records) %>%
      arrange(Season, Variable, Sex)
  } else {
    x <- x %>%
      select(Variable, Sex, Animals, Records) %>%
      arrange(Variable, Sex)
  }
  
  knitr::kable(x, align = c(rep("l", ncol(x) - 2), "r", "r"))
}

show_model_summary <- function(model, name) {
  
  s <- summary(model)
  
  cat("\n**Model summary**\n\n")
  
  # Parametric coefficients
  cat("**Parametric coefficients**\n\n")
  
  p <- data.frame(
    Term = rownames(s$p.table),
    s$p.table,
    check.names = FALSE
  )
  
  cat(knitr::kable(p, digits = 3), sep = "\n")
  
  # Smooth terms
  cat("\n\n**Smooth terms**\n\n")
  
  sm <- data.frame(
    Term = rownames(s$s.table),
    s$s.table,
    check.names = FALSE
  )
  
  cat(knitr::kable(sm, digits = 3), sep = "\n")
  
  # Model fit
  cat(sprintf(
    "\n\n**Model fit:** Adjusted R² = %.3f; deviance explained = %.1f%%; n = %s.\n\n",
    s$r.sq,
    100 * s$dev.expl,
    format(nobs(model), big.mark = ",")
  ))
}


show_validation <- function(response) {
  
  path <- file.path(
    "../outputs/diagnostics/temporal", response
  )
  
  fit <- readr::read_csv(
    file.path(path, "fit_statistics.csv"),
    show_col_types = FALSE
  )
  
  acf <- readr::read_csv(
    file.path(path, "acf_summary.csv"),
    show_col_types = FALSE
  )
  
  basis <- readr::read_csv(
    file.path(path, "basis_check.csv"),
    show_col_types = FALSE
  )
  
  spread <- readr::read_csv(
    file.path(path, "residual_spread.csv"),
    show_col_types = FALSE
  )
  
  # Check basis dimensions of temporal smooths
  temporal_terms <- c(
    "s(doy)", "s(Hour)", "ti(Hour,doy)"
  )
  
  k_values <- basis$`k-index`[
    basis$term %in% temporal_terms
  ]
  
  # Extract one AR(1) correlation value
  get_acf <- function(name) {
    value <- acf$lag1_correlation[acf$model == name]
    if (length(value) != 1) {
      stop("Missing or duplicated ACF result: ", name)
    }
    sprintf("%.3f", value)
  }
  
  diagnostics <- tibble::tibble(
    Diagnostic = c(
      "Observations",
      "Adjusted R²",
      "Deviance explained",
      "Minimum temporal k-index",
      "Lag-1 correlation before AR(1)",
      "Lag-1 correlation after AR(1)",
      "Residual SD range"
    ),
    Result = c(
      format(fit$n[1], big.mark = ","),
      sprintf("%.3f", fit$adjusted_R2[1]),
      sprintf("%.1f%%", 100 * fit$deviance_explained[1]),
      sprintf("%.3f", min(k_values, na.rm = TRUE)),
      get_acf("Without AR(1)"),
      get_acf("With AR(1)"),
      sprintf("%.1f–%.1f",
              min(spread$residual_sd),
              max(spread$residual_sd))
    )
  )
  
  # Additional diagnostic for bounded activity values
  if (response == "activity") {
    diagnostics <- dplyr::bind_rows(
      diagnostics,
      tibble::tibble(
        Diagnostic = "Predictions outside 0–100%",
        Result = sprintf(
          "%.2f%%", fit$percent_outside_0_100[1]
        )
      )
    )
  }
  
  cat(knitr::kable(diagnostics, format = "pipe"),
      sep = "\n")
}


plot_temporal_qq <- function(model, title) {
  
  r <- model$std.rsd
  r <- r[is.finite(r)]
  
  set.seed(123)
  r <- sample(r, min(10000L, length(r)))
  
  qqnorm(r, main = title, pch = 16, cex = 0.35)
  qqline(r, col = "red", lwd = 1.5)
}

plot_temporal_qq <- function(model, title) {
  
  r <- model$std.rsd
  r <- r[is.finite(r)]
  
  set.seed(123)
  r <- sample(r, min(10000L, length(r)))
  
  qqnorm(r, main = title, pch = 16, cex = 0.35)
  qqline(r, col = "red", lwd = 1.5)
}
