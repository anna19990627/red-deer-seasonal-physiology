# Seasonal physiology in free-ranging red deer varies with sex and anthropogenic context

This repository contains the R code used to analyse annual and daily variation in stationary heart rate, rumen temperature and activity in European red deer (*Cervus elaphus*) in six central European populations. The Manuscript that is based on the analysis results, as well as the supplementary document are planned to be published in 2027.

The analysis is organised into three parts:

| Analysis | Research question | Data used in the models |
|------------------------|------------------------|------------------------|
| Temporal | How do heart rate and rumen temperature vary throughout the year and across the day? | Hourly medians |
| Seasonal modulation | How do annual patterns of heart rate, rumen temperature and activity differ between sexes and supplementary winter-feeding regimes? | Daily medians and daily maxima of hourly median activity |
| Human footprint (HFI) | How are diel patterns of physiology and activity associated with human footprint in summer and winter? | Hourly medians + a daily HFI classification |

All analyses are coordinated by the R package `targets`. This means that the scripts do not need to be run individually or in a particular order. The pipeline organizes data preparation, model selection, model fitting, diagnostics, predictions, uncertainty estimation and figure generation autonomously. The supplementary material is generated afterwards using Quarto.

## 1. Getting started

### Step 1: Install the software

You need three programmes:

- [R](https://cran.r-project.org/) – the programming language used for the analyses. The R version recorded in `renv.lock` is **4.6.1**.
- [RStudio Desktop](https://posit.co/download/rstudio-desktop/) – an interface for working with R. It is recommended but not required.
- [Quarto](https://quarto.org/docs/get-started/) – used to generate the supplementary material as HTML or Word documents.

You do not need to install the individual R packages manually. The project includes a package lockfile (`renv.lock`) for that purpose.

### Step 2: Download the repository

On the GitHub repository web page, select **Code → Download ZIP**. Extract the ZIP file to a folder on your computer. Alternatively, clone the repository using Git if you are familiar with it.

Open the file `clean_code_functional_ecology.Rproj`. This opens the R project and tells R where to find all the files that belong to the project.

### Step 3: Restore the R packages

The project uses `renv` to record and recover the packages and their exact versions used in the analysis. When you open the project, R automatically sets up its own package environment. So even if you have previously used these packages before for other projects, `renv` will make sure you are using the same version used in this analysis to ensure reproducibility.

In the RStudio Console, run:

``` r
renv::restore()
```

This actually installs the required package versions. Confirm the installation if R asks you to and wait for it to finish. Check the environment afterwards:

``` r
renv::status()
```

### Step 4: Add the input data

The analysis is based on the complete unfiltered hourly dataset saved in `data` as an R data file:

``` text
data/final_df.rds
```

The dataset is **not** included in this repository. You will need to obtain it from the study authors. To reproduce the results presented in our Manuscript, this data set is necessary. Create a folder named `data` in the main project folder and place `final_df.rds` inside that folder.

The input contains one record per animal and hour. The following columns are present in the data set:

| Column | Description |
|------------------------------------|------------------------------------|
| `ID` | Unique individual identifier |
| `population` | Study population identifier |
| `sex` | Sex, coded as `f` or `m` |
| `winter_feeding` | Supplementary winter-feeding status, coded as `yes` or `no` |
| `date` | Calendar date of the record |
| `datetime` | Timestamp of the hourly record (POSIXct/UTC) |
| `Hour` | Hour of day, from 0 to 23 |
| `season` | `Summer` or `Winter` for the HFI analysis |
| `season_day` | Numeric day within the respective season |
| `hfi` | Human footprint value associated with the hourly record |
| `HeartRate_median` | Median stationary heart rate for that hour (beats per minute) |
| `BodyTemp_median` | Median rumen temperature for that hour (°C) |
| `ActivityPercent_median` | Median activity percentage for that hour (0–100%) |

The pipeline filters animal-days separately for each response. It requires at least one hourly observation in each of four six-hour periods. Seasonal analyses combine the hourly response values to daily medians. For the HFI analysis, the median of the hourly `hfi` values is calculated per animal-day and afterwards classified as Low HFI (0–6.6) or High HFI (\>6.6–50). The physiological responses remain hourly.

## 2. Run the analysis

Once the packages are installed and the dataset is in the `data/` folder, run this command in the **RStudio Console**:

``` r
targets::tar_make()
```

This is the main command needed to reproduce the analysis. It reads `_targets.R`, loads the functions in `R/` and runs the four pipeline modules stored in `pipeline/`. These pipelines tell R the order and dependencies of the several working steps.

The first run prepares analysis specific datasets, fits all models, calculates the predictions, and diagnostics and builds figures. It can be computationally demanding and will take some time. Leave the R session running until the pipeline finishes.

The results of individual steps are saved in a folder called `_targets/` as target objects. These are the results of completed analysis steps and can be everything from a model, over a data frame to a figure. If you later change a part of the script, running `targets::tar_make()` again will only rerun the steps that need to be updated.

## 3. Find the results

The pipeline creates the `outputs/` folder automatically. It contains the following subfolders:

| Folder | Contents |
|------------------------------------|------------------------------------|
| `data_summary/` | Population summaries, sample sizes, data coverage and input quality checks |
| `diagnostics/` | Model summaries, diagnostic plots, autocorrelation, basis-dimension and more |
| `temporal_figures/` | Annual physiological curves, diel-amplitude figures |
| `seasonal_figures/` | Seasonal figures for sex and supplementary feeding |
| `combined_hfi_figures/` | Combined HFI figures for summer and winter |

Not every result is exported to a separate file. You can load objects you are interested in directly into R. Use `targets::tar_manifest()` to find the names of other available objects or see the object names in the pipeline scripts. A few examples:

``` r
# Input quality checks and sample support
targets::tar_read(model_input_qc)
targets::tar_read(sample_support)

# Final temporal heart-rate model
hr_model <- targets::tar_read(temporal_hr_final)
summary(hr_model)

# Annual predictions and metric intervals
targets::tar_read(temporal_hr_annual)
targets::tar_read(temporal_hr_intervals)

# Show the combined annual physiological figure
print(targets::tar_read(temporal_annual_figure))
```

## 4. Generate the supplementary material

The supplement is generated from the results already stored in `_targets/`, so the analysis in Section 2 must have completed successfully before rendering.

Open `supplements/supplement.qmd` in RStudio. Click the **Render** button to build the HTML version. Use the menu next to Render to select Word if you want a `.docx` document instead.

Alternatively, open the **Terminal** tab in RStudio and run:

``` bash
quarto render supplements/supplement.qmd --to html
quarto render supplements/supplement.qmd --to docx
```

The resulting documents are saved in the `supplements/` folder:

- `supplements/supplement.html`
- `supplements/supplement.docx`

Both documents contain the detailed study methods, sample summaries, model comparisons, diagnostics and modelling results. To generate the supplement, always render `supplement.qmd`. The individual sections are stored in `supplements/sections/` and are automatically combined when you render the file.

## 5. How the repository is organised

``` text
clean_code_functional_ecology/
├── clean_code_functional_ecology.Rproj
├── _targets.R                 # Main pipeline structure
├── renv.lock                  # Recorded R package versions
├── renv/                      # Package environment setup
├── data/                      # Dataset (not included)
│   └── final_df.rds
├── R/                         # Functions used in the analysis
├── pipeline/                  # Defines the analysis steps and dependencies
│   ├── 01_data.R              # Input, data preparation and sample summaries
│   ├── 02_temporal.R          # Temporal analysis
│   ├── 03_seasonal.R          # Seasonal modulation analysis
│   └── 04_hfi.R               # Human footprint analysis
├── supplements/
│   ├── supplement.qmd         # Main Quarto document to render
│   ├── R/                     # Report loading, formatting and table helpers
│   └── sections/              # Methods, model selection and results text
├── _targets/                  # Generated locally: stored analysis objects
└── outputs/                   # Generated locally: figures and diagnostic files
```

The `R/` folder contains the functions that define how calculations are performed. The `pipeline/` directory defines when those functions are called and which results they depend on. The `supplements/` directory defines how the results are presented. The main script `_targets.R` connects everything.

The function files use consistent names across the three analyses:

| File or group of files | Purpose |
|------------------------------------|------------------------------------|
| `data_summary.R`, `data_preparation.R` | Input checks, data coverage, analysis-specific datasets |
| `model_helpers.R`, `model_diagnostics.R` | Shared modelling utilities and diagnostics |
| `*_model.R` | Model comparison and final model fitting |
| `*_predictions.R` | Model predictions and uncertainty estimation |
| `temporal_diel_predictions.R` | Annual variation in diel amplitudes, extrema and timing |
| `*_observations.R` | Observed or model-adjusted data summaries |
| `*_figures.R` | Figures |
| `figure_helpers.R` | Shared figure formatting, calendar labels, panel arrangement and export functions |
