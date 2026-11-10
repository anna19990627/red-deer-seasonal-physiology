# =============================================================================
# STRUCTURAL CHECKS | NO MODEL FITTING
# =============================================================================
# Run from the project root: source("tools/check_structure.R")
# Uses your installed R/targets environment to parse code and read the manifest.

local({
  if (!file.exists("_targets.R") || !dir.exists("pipeline")) {
    stop("Run this check from the RStudio project root.")
  }

  # 1. Parse all active R files ------------------------------------------------
  function_files <- list.files("R", pattern = "\\.[Rr]$", recursive = TRUE,
                               full.names = TRUE)
  pipeline_files <- list.files("pipeline", pattern = "\\.[Rr]$",
                               full.names = TRUE)
  r_files <- c("_targets.R", function_files, pipeline_files,
               "supplements/R/report_helpers.R")

  for (file in r_files) {
    parse(file = file, keep.source = FALSE, encoding = "UTF-8")
  }
  message("R syntax: parsed ", length(r_files), " active files.")

  # 2. Catch old, duplicate function files left inside R/ ----------------------
  definitions <- lapply(function_files, function(file) {
    lines <- readLines(file, warn = FALSE, encoding = "UTF-8")
    hits <- grep("^[A-Za-z.][A-Za-z0-9._]*[[:space:]]*<-[[:space:]]*function",
                 lines, value = TRUE)
    data.frame(
      name = sub("[[:space:]]*<-.*$", "", hits),
      file = rep(file, length(hits)),
      stringsAsFactors = FALSE
    )
  })
  definitions <- do.call(rbind, definitions)
  repeated <- duplicated(definitions$name) |
    duplicated(definitions$name, fromLast = TRUE)
  if (any(repeated)) {
    print(definitions[repeated, ], row.names = FALSE)
    stop("Duplicate function definitions: move the obsolete files outside R/.")
  }
  message("R functions: no duplicate top-level definitions.")

  # 3. Parse Quarto code and check unique chunk labels ------------------------
  qmd_files <- c(
    "supplements/supplement.qmd",
    list.files("supplements/sections", pattern = "\\.qmd$", full.names = TRUE)
  )
  labels <- character()
  for (file in qmd_files) {
    lines <- readLines(file, warn = FALSE, encoding = "UTF-8")
    starts <- grep("^```\\{r\\}", lines)
    for (start in starts) {
      endings <- which(seq_along(lines) > start & grepl("^```[[:space:]]*$", lines))
      if (!length(endings)) stop("Unclosed R chunk in ", file, ":", start)
      end <- endings[1]
      code <- if (end > start + 1L) lines[(start + 1L):(end - 1L)] else character()
      parse(text = code, keep.source = FALSE)
      label <- grep("^#\\|[[:space:]]*label:", code, value = TRUE)
      labels <- c(labels, trimws(sub("^#\\|[[:space:]]*label:[[:space:]]*", "", label)))
    }
  }
  if (anyDuplicated(labels)) {
    stop("Duplicate Quarto labels: ", paste(unique(labels[duplicated(labels)]), collapse = ", "))
  }
  message("Quarto R chunks: parsed; labels are unique.")

  # 4. Read the targets manifest without running models -----------------------
  if (!requireNamespace("targets", quietly = TRUE)) stop("Install/restore targets first.")
  manifest <- targets::tar_manifest()
  if (anyDuplicated(manifest$name)) stop("Duplicate target names in the manifest.")
  message("Pipeline manifest: ", nrow(manifest), " uniquely named targets.")
  print(manifest[, "name", drop = FALSE], n = Inf)
  message("Structural checks finished. No target was built and no model was fitted.")
})
