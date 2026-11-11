# =============================================================================
# SHARED MODEL REPORTING | TEMPORAL, SEASONAL AND HFI
# =============================================================================
# Diagnostic exports only: keeps model fitting and Quarto formatting separate.
# Existing temporal file targets still call save_temporal_diagnostics().

# 1. General model diagnostic exporter ----------------------------------------

save_model_diagnostics <- function(
    model, validation, response, analysis = c("temporal", "seasonal", "hfi")
) {
  analysis <- match.arg(analysis)
  out <- file.path("outputs", "diagnostics", analysis, response)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  
  files <- file.path(out, c(
    "model_summary.txt", "gam_check.txt", "gam_check.pdf",
    "fit_statistics.csv", "basis_check.csv", "concurvity.csv",
    "acf_summary.csv", "residual_spread.csv", "ar1_residual_qq.pdf"
  ))
  names(files) <- c(
    "summary", "check_text", "check_plot", "fit", "basis",
    "concurvity", "acf", "spread", "qq"
  )
  
  writeLines(capture.output(summary(model)), files[["summary"]])
  
  # Diagnostic figure; close the graphics device even when gam.check fails.
  grDevices::pdf(files[["check_plot"]], width = 9, height = 7)
  check_text <- tryCatch({
    set.seed(123)
    capture.output(mgcv::gam.check(model))
  }, finally = grDevices::dev.off())
  writeLines(check_text, files[["check_text"]])
  
  r <- as.numeric(model$std.rsd)
  r <- r[is.finite(r)]
  if (!length(r)) stop("No finite AR(1)-adjusted residuals for the Q-Q plot.")
  set.seed(123)
  r <- sample(r, min(10000L, length(r)))
  
  grDevices::pdf(files[["qq"]], width = 6, height = 5)
  tryCatch({
    stats::qqnorm(r, pch = 16, cex = 0.3, main = "AR(1)-adjusted residuals")
    stats::qqline(r, col = "red")
  }, finally = grDevices::dev.off())
  
  readr::write_csv(validation$fit, files[["fit"]])
  readr::write_csv(validation$acf, files[["acf"]])
  readr::write_csv(validation$residual_spread, files[["spread"]])
  
  readr::write_csv(
    tibble::rownames_to_column(as.data.frame(validation$basis), "term"),
    files[["basis"]]
  )
  readr::write_csv(
    tibble::rownames_to_column(as.data.frame(t(validation$concurvity)), "term"),
    files[["concurvity"]]
  )
  unname(files)
}

# 2. Thin wrappers preserve existing targets ----------------------------------

save_temporal_diagnostics <- function(model, validation, response) {
  save_model_diagnostics(model, validation, response, analysis = "temporal")
}

save_seasonal_diagnostics <- function(model, validation, response) {
  save_model_diagnostics(model, validation, response, analysis = "seasonal")
}
