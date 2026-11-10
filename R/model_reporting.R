# =============================================================================
# DIAGNOSTIC FILE EXPORTS
# =============================================================================
# Input: a fitted temporal model and its validation object.
# Output: files under outputs/diagnostics/temporal/<response>/.
# Functions only: sourcing this file does not run analyses.

# 1. Export summaries, diagnostic plots and CSVs -------------------

save_temporal_diagnostics <- function(model, validation, response) {

  out <- file.path("outputs", "diagnostics", "temporal", response)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)

  files <- file.path(out, c(
    "model_summary.txt",
    "gam_check.txt",
    "gam_check.pdf",
    "fit_statistics.csv",
    "basis_check.csv",
    "concurvity.csv",
    "acf_summary.csv",
    "residual_spread.csv",
    "ar1_residual_qq.pdf"
  ))

  names(files) <- c(
    "summary", "check_text", "check_plot", "fit",
    "basis", "concurvity", "acf", "spread", "qq"
  )

  writeLines(capture.output(summary(model)), files["summary"])

  # Standard mgcv diagnostics
  grDevices::pdf(files["check_plot"], width = 9, height = 7)
  set.seed(123)
  check_text <- capture.output(mgcv::gam.check(model))
  grDevices::dev.off()

  writeLines(check_text, files["check_text"])

  # AR(1)-adjusted Q-Q plot
  r <- as.numeric(model$std.rsd)
  r <- r[is.finite(r)]
  set.seed(123)
  r <- sample(r, min(10000L, length(r)))

  grDevices::pdf(files["qq"], width = 6, height = 5)
  qqnorm(r, pch = 16, cex = 0.3,
         main = "AR(1)-adjusted residuals")
  qqline(r, col = "red")
  grDevices::dev.off()

  # Tables
  readr::write_csv(validation$fit, files["fit"])
  readr::write_csv(validation$acf, files["acf"])
  readr::write_csv(validation$residual_spread, files["spread"])

  readr::write_csv(
    tibble::rownames_to_column(
      as.data.frame(validation$basis), "term"
    ),
    files["basis"]
  )

  readr::write_csv(
    tibble::rownames_to_column(
      as.data.frame(t(validation$concurvity)), "term"
    ),
    files["concurvity"]
  )

  unname(files)
}
