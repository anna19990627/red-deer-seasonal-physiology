# Red deer physiology: restructured analysis project

## 1. What this update does

This is a **code organisation and reporting update**, not a new analysis.
It reorganises the seven uploaded source files into one main `targets` pipeline,
four analysis-definition modules, focused R function files, and a modular Quarto
supplement.

All **49 original target names and command expressions** are retained. All **38
active analytical function definitions** are retained apart from whitespace and
comments. Filtering, aggregation, formula construction, candidate comparisons,
final-model settings, metric calculations, simulation settings, and figure styling
have not been changed.

Four superseded, unused data helpers are preserved in
`notes/legacy_data_helpers.R.txt`, outside the sourced `R/` directory. Report
formatting helpers were cleaned up and extended, and reporting errors are listed
below.

No raw data, fitted models, targets cache, package library, or renv configuration
is included. Keep these from your existing project.

## 2. Folder structure and responsibilities

```text
project/
├── _targets.R                         Main pipeline coordinator
├── pipeline/
│   ├── 01_data.R                      Shared input, coverage, inventories and support
│   ├── 02_temporal.R                  Temporal models, validation, metrics and figures
│   ├── 03_seasonal.R                  Daily seasonal datasets; future model targets
│   └── 04_hfi.R                       Hourly HFI datasets; future model targets
├── R/
│   ├── data_summary.R                 Inventory, coverage and sample summaries
│   ├── data_preparation.R             Nine analysis-ready datasets
│   ├── model_temporal.R               ML selection and fREML final fitting
│   ├── model_validation.R             Numerical diagnostics
│   ├── model_reporting.R              Diagnostic-file exports
│   ├── temporal_predictions.R         Annual averaged predictions and lpmatrix
│   ├── temporal_metrics.R             Annual extrema and transition definitions
│   ├── temporal_uncertainty.R         Model-based coefficient simulations
│   └── plot_temporal.R                Annual manuscript and observation figures
├── supplements/
│   ├── supplement.qmd                 Short main report; render this file
│   ├── R/report_helpers.R             All report loading/formatting/QQ helpers
│   └── sections/
│       ├── _01_methods.qmd
│       ├── _02_model_selection.qmd
│       ├── _03_activity.qmd
│       ├── _04_heart_rate.qmd
│       ├── _05_rumen_temperature.qmd
│       ├── _06_seasonal_modulation.qmd Draft, not included yet
│       └── _07_hfi.qmd                 Draft, not included yet
├── tools/check_structure.R            Optional local checks, without fitting
├── notes/                             Migration record and preserved legacy text
├── data/final_df.rds                   Your existing input; not supplied
├── _targets/                          Your existing cache; do not delete it
├── outputs/                           Your generated results; keep them
├── renv.lock                          Your existing package lockfile
└── your-project.Rproj                 Your existing RStudio project
```

**R/** answers “how is this calculated?”; **pipeline/** answers “which calculation
is run, and what does it depend on?”; **supplements/** answers “how are the saved
results presented?”

The four pipeline files are sourced by `_targets.R`; they are not independent
projects and do not have separate stores. Targets are linked by their object names,
so the sample-support target in `01_data.R` can depend on datasets declared in the
other modules.

## 3. Install into your existing project

### 3.1 Make a safe checkpoint

Commit the current source files through RStudio's Git pane, or back up the existing
source directories outside `R/`. Do not remove `data/`, `_targets/`, `outputs/`,
`.git/`, `.Rprofile`, `renv/`, `renv.lock` or the `.Rproj` file.

### 3.2 Replace and add code

Replace `_targets.R` with the supplied coordinator. Add `pipeline/` and use the
new function files in `R/`. In particular, move the old
`R/model_temporal_results.R` **outside `R/`**: its functions are now split among
`temporal_metrics.R`, `temporal_uncertainty.R` and `plot_temporal.R`.

Do not leave `_old.R`, backup `.R` files, or duplicate copies of the supplied
functions in `R/`: `tar_source("R")` sources that directory recursively and an old
copy can overwrite the new function definition. Preserve unrelated code that was
not supplied for this refactor; check it for duplicate function names before use.

Use the supplied `supplements/supplement.qmd`, replace
`supplements/R/report_helpers.R`, and add the `supplements/sections/` directory.
Preserve any unrelated bibliography files, Word reference templates or other
supplement resources already in your project. Merge this README with your existing
README rather than overwriting any project-specific information you need.

No changes to `.gitignore` or `renv.lock` have been made. The previously used
allowlist should admit `.R` and `.qmd` source files; review the Git pane to ensure
the documentation you want to keep is also tracked. Do not commit data or caches.

### 3.3 Check before rebuilding

In the RStudio Console, from the project root:

```r
source("tools/check_structure.R")

targets::tar_manifest()
targets::tar_outdated()
```

The structure check parses the R code and Quarto R chunks, detects duplicate
function names/labels, and reads the manifest. It does not fit models. The supplied
version contains 49 targets.

Then run:

```r
targets::tar_make()
```

The original names and commands were retained to preserve cache compatibility.
However, do not assume that absolutely nothing will rerun: inspect `tar_outdated()`
in your own environment before starting. Do not use `tar_destroy()` for this update.

### 3.4 Render the supplement

Open **`supplements/supplement.qmd`** and use RStudio's Render button after the
pipeline has completed. Do not render the `_01_...qmd` section files separately.
They are inserted into the main document with Quarto include shortcodes.

The existing file-relative layout is retained: the report reads `../_targets`
from `supplements/`. No project-root Quarto configuration was added. A pre-existing
`_quarto.yml` that changes the execution directory would need to be considered
separately; none was supplied.

The supplement reads saved target objects, including the ggplots. No manual image
copying and no separate model fitting are performed during rendering.

## 4. Where to make future changes

| Change | File and location |
|---|---|
| Input RDS path | `pipeline/01_data.R`, section 1 |
| Coverage/filtering or response aggregation | `R/data_summary.R` and `R/data_preparation.R` |
| Candidate temporal models | `R/model_temporal.R`, section 1 |
| Activity final `k` / `rho` | `pipeline/02_temporal.R`, section 2.2 |
| HR final `k` / `rho` | `pipeline/02_temporal.R`, section 3.2 |
| TB final `k` / `rho` | `pipeline/02_temporal.R`, section 4.2 |
| Residual validation calculations | `R/model_validation.R` |
| Saved diagnostic files | `R/model_reporting.R` |
| Autumn shoulder or transition definitions | `R/temporal_metrics.R` |
| Number of coefficient simulations | `R/temporal_uncertainty.R` or explicit target arguments |
| HR label positions | `R/plot_temporal.R`, section 1.2: `hr_points`, `hr_phase_labels` |
| TB label positions | `R/plot_temporal.R`, section 1.3: `bt_points`, `bt_phase_labels` |
| Figure size or export device | `R/plot_temporal.R`, section 2 |
| Captions and scientific prose | The relevant `supplements/sections/` file |
| Table formatting / readable term names | `supplements/R/report_helpers.R` |
| Seasonal or HFI model targets | `pipeline/03_seasonal.R` / `pipeline/04_hfi.R` |

When changing a basis dimension, keep the final and matched no-AR model settings
consistent. Their intended difference is `rho`, not the formula or basis sizes.

## 5. Current analysis settings: unchanged

| Response | `k_doy` | `k_hour` | `k_interact` (Hour, DOY) | Final `rho` |
|---|---:|---:|---|---:|
| Activity | 12 | 8 | `c(8, 12)` | 0.38 |
| HR | 12 | 6 | `c(6, 12)` | 0.68 |
| TB | 10 | 6 | `c(6, 8)` | 0.69 |

Candidate models retain ML, initial `k = 6`, no AR(1), the existing Gaussian
family and the original targeted deviance comparisons. Final models retain fREML,
`discrete = TRUE` and the supplied weights.

Temporal and HFI datasets retain **hourly response medians**. Seasonal datasets
retain **one median of the retained hourly responses per animal-day**, with equal
daily weights. Four-quarter coverage is an eligibility rule. This refactor does
not change seasonal aggregation to a median of four quarter medians.

## 6. Report corrections made in this update

- The TB summary, validation table and QQ plot now use TB objects instead of the
  accidentally copied HR references.
- Each response has its own results section, with model summary, validation and QQ
  plot; HR and TB additionally retain annual metric tables and observed-versus-fitted
  plots.
- Existing temporal selection/comparison targets are now shown in Supplement II.
  The uploaded document had captions there but no table-producing chunks.
- Sample-support captions distinguish hourly temporal/HFI records from daily
  seasonal records.
- The duplicate `plot_temporal_qq()` definition was removed.
- `show_support()` receives the support table explicitly. Validation tables receive
  their matching validation objects rather than reading separately hard-coded CSVs.
- Model term labels are readable, and p-values are formatted as `<0.001` rather
  than rounded to `0.000`. This changes presentation, not the test results.
- Table/figure captions are ordinary Markdown, outside chunk YAML. This avoids
  backslash-escape errors and the old mix of table/figure caption options.
- Manual numbers are now unique: Tables S1–S18 and Figures S1–S5. They are not
  automatic cross-references; update numbering when adding material.
- Old methods and result captions that describe earlier sex/feeding/HFI models
  are retained in `notes/_legacy_methods.qmd`, not silently presented as completed
  analyses in the new pipeline.
- The combined HR/TB manuscript figure stays in `outputs/temporal_figures/` and is
  not inserted into the supplement.

## 7. What remains intentionally unfinished

The supplied pipeline has prepared seasonal and HFI datasets, but **no seasonal
or HFI model-fitting targets yet**. Their modules are ready for those additions;
this refactor does not invent final models or results.

The uploaded code currently computes annual point estimates and model-based
intervals for HR and TB. Diel-amplitude extrema, their intervals, and equivalent
annual activity metrics/observation plots were not implemented in these sources
and have not been added here.

The existing numerical choices are preserved, not statistically certified by this
reorganisation. Items for a later methodological review include the response
weighting, activity distribution, missingness/support, AR(1) time-gap approximation,
feeding/population overlap, autumn-shoulder definition and sensitivity, and date
intervals that cross the calendar boundary. No silent changes were made to these.

Your uploaded `save_temporal_annual_figure()` still uses
`grDevices::cairo_pdf`. That setting is retained. If your local working version
contains the later standard-PDF device fix, preserve that local device change when
merging the exporter; it is independent of the folder restructure.

## 8. Verification performed

The source checks verified that all 49 original target command expressions and
38 active analytical function bodies are identical when comments and whitespace
are disregarded. There are no duplicate active function names, no duplicate Quarto
chunk labels, no missing included section files, and no gaps/duplicates in the
current table/figure numbering. The static dependency graph is acyclic. Quarto
front matter and chunk-option YAML were parsed successfully.

These are **static checks**, not an executed R/Quarto test. R and Quarto executables,
the real dataset, the `_targets/` cache and `renv.lock` were not available here.
The supplied local check script lets you perform R parsing and manifest validation
in your installed project before rebuilding.

See `notes/refactor_checks.json` for the static verification record.
