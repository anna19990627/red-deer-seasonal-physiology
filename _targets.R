# =============================================================================
# RED DEER PHYSIOLOGY | MAIN TARGETS PIPELINE
# =============================================================================
# Run from the RStudio project root: targets::tar_make()
# One pipeline, one _targets/ store, four readable target-definition modules.
# R/ contains functions; pipeline/ contains target declarations.

# 1. Pipeline packages --------------------------------------------------------

library(targets)

tar_option_set(
  packages = c(
    "dplyr",
    "tidyr",
    "purrr",
    "readr",
    "tibble",
    "lubridate",
    "mgcv",
    "ggplot2",
    "patchwork"
  )
)

# 2. Load functions -----------------------------------------------------------

# Do not put old copies or target-definition files inside R/.
tar_source("R")

# 3. Load target-definition modules -------------------------------------------

source("pipeline/01_data.R", local = TRUE)
source("pipeline/02_temporal.R", local = TRUE)
source("pipeline/03_seasonal.R", local = TRUE)
source("pipeline/04_hfi.R", local = TRUE)

# 4. Return the complete pipeline ---------------------------------------------

c(
  data_targets,
  temporal_targets,
  seasonal_targets,
  hfi_targets
)
