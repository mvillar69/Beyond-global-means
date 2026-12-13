# Beyond-global-means
# Water temperature analysis: Beyond global means

## Overview

This repository contains the data and R code used to investigate long-term water temperature trends and spatial heterogeneity in four high-mountain lakes.

The analysis evaluates sensor-specific warming rates, differences among lakes and depths, temporal autocorrelation, and the robustness of estimated temperature trends.

## Repository contents

- `temperature_analysis_display.R`: Complete statistical analysis and figure generation.
- `data/`: Seven quality-controlled water temperature datasets.
- `data/README.md`: Dataset documentation.
- `LICENSE`: Software licensing information.

## Software requirements

The analysis requires R and the following packages:

```r
install.packages(c(
  "readxl",
  "dplyr",
  "tidyr",
  "lubridate",
  "ggplot2",
  "glmmTMB",
  "emmeans",
  "patchwork",
  "DHARMa"
))
```

DHARMa is optional and is used for simulation-based residual diagnostics.

## Reproducing the analysis

Download or clone this repository and set the R working directory to the repository root.

Execute:

```r
Sys.setenv(LAKE_DATA_DIR = "data")
Sys.setenv(LAKE_OUTPUT_DIR = "publication_temperature_results")
Sys.setenv(LAKE_SHOW_PLOTS = "true")
Sys.setenv(LAKE_RUN_BOOTSTRAP = "true")
Sys.setenv(LAKE_BOOTSTRAP_REPS = "999")

source("temperature_analysis_display.R")
```

All tables, statistical results and figures are automatically saved in the `publication_temperature_results/` directory.

Figures are also displayed during interactive R sessions.

## Statistical methodology

The analysis uses observed monthly water temperatures without interpolation, retaining months with at least 75% daily coverage.

Gaussian mixed-effects models account for sensor-specific seasonality, temporal autocorrelation and shared calendar-month variability.

The workflow includes:

- Sensor-specific warming rates in °C per decade.
- Equal-weight four-lake and seven-sensor mean warming rates.
- Model-based confidence intervals.
- Bonferroni-adjusted pairwise comparisons.
- Alternative covariance model comparisons.
- Common-period sensitivity analysis.
- Within-lake depth contrasts.
- Parametric bootstrap inference.

## Reproducibility

The script records R session information, software citations and model results. A fixed random seed is used for bootstrap inference.

## Associated publication

Full manuscript citation and DOI to be added upon publication.

## Data and code availability

The datasets and analytical code supporting the study are provided in this repository.

## Contact

Manuel Villar-Argaiz
Department of Ecology
Facultad de Ciencias
Avda. Fuentenueva s/n
18071 Granada, SPAIN
