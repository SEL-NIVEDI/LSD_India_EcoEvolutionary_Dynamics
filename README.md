# Evolutionary Bottlenecks and Ecological Corridors Drive the Continental Invasion of Lumpy Skin Disease Virus in India

This repository contains the epidemiological dataset, district spatial boundary files, NCBI GenBank sequence accession table, and R analysis scripts supporting the study **"Evolutionary bottlenecks and ecological corridors drive the continental invasion of Lumpy Skin Disease virus in India"** (2019–2025).

---

## Repository Structure

```text
LSD_India_EcoEvolutionary_Dynamics/
├── README.md                                        # Methodology overview, variable dictionary, and execution instructions
├── data/
│   ├── Book5_Final.csv                              # Primary district-level outbreak, demographic, and proximity/elevation dataset (3,883 rows; 1,257 district-month records)
│   ├── LSD_genomic_metadata.csv                     # NCBI GenBank accession numbers and metadata for 27 Indian LSDV genomes (Table S2)
│   ├── 2011_Dist/                                   # District-level administrative boundary shapefile (.shp, .shx, .dbf, .prj)
│   ├── da/                                          # Gridded monthly MODIS/GLDAS environmental parameter CSVs (12 parameters) + optional DatesMonth.csv
│   └── satscan/                                     # SaTScan v10.1.2 retrospective cluster outputs (Phase_I.col.dbf, Phase_I.gis.dbf, etc.)
└── code/
    ├── 01_Phase_Delineation_and_KM.R                # Phase stratification (10th pct), demographic coverage (Table 1), and Kaplan–Meier survival (Figure S1)
    ├── 02_Negative_Binomial_Regression.R            # Univariate Negative Binomial regression for roads, national highways, and elevation (Table S3)
    ├── 03_Spatial_Autocorrelation_and_LDA.R         # Gridded parameter aggregation (data/da/), Global & Local Moran's I (Table S4), and LDA (Table S6)
    ├── 04_ML_Climatic_Suitability_and_R0.R          # 11-model ML climatic suitability, RF+CT+SVM ensemble risk mapping (Figure 4), and district R0 (Table S10)
    └── 05_GARMA_Rt_Forecast.R                       # Negative Binomial GARMA forecast of monthly Rt through December 2030 with 90% CI (Figure 5)
```

---

## Variable Dictionary (`data/Book5_Final.csv`)

The primary dataset (`Book5_Final.csv`) comprises **3,883** georeferenced outbreak entries (**8,077** outbreaks; **4,013,979** affected bovines; **214,350** deaths) spanning **1,257** unique district–month records across India from December 2019 to August 2025:

| Column Name | Type | Units / Format | Description |
| :--- | :--- | :--- | :--- |
| `Id` | Integer | — | Unique record identifier (`1`–`3883`) |
| `State` | String | — | Indian State or Union Territory name (31 states/UTs) |
| `District` | String | — | District name harmonized to the 2011 Census district boundary layer |
| `lat` | Numeric | Decimal degrees (°N) | Outbreak / district latitude (WGS 84) |
| `long` | Numeric | Decimal degrees (°E) | Outbreak / district longitude (WGS 84) |
| `Month` | Integer | `1`–`12` | Calendar month of outbreak report (`1` = January, `12` = December) |
| `Year` | Integer | `2019`–`2025` | Calendar year of outbreak report |
| `Date` | String | `YYYY-M` | Year–month identifier of outbreak occurrence |
| `OB` | Integer | Count | Number of reported Lumpy Skin Disease outbreaks |
| `Attack` | Integer | Count | Number of affected bovines (cases) |
| `Death` | Integer | Count | Number of bovine deaths |
| `Pop` | Integer | Headcount | District bovine (cattle and buffalo) population from the 20th Livestock Census |
| `Road` | Numeric | Meters (m) | Shortest Euclidean distance to local roadway network (OpenStreetMap) |
| `NH` | Numeric | Meters (m) | Shortest Euclidean distance to National Highway network (OpenStreetMap) |
| `Railway` | Numeric | Meters (m) | Shortest Euclidean distance to railway network (OpenStreetMap) |
| `Elevation` | Numeric | Meters (m) | Topographic elevation derived from DIVA-GIS DEM (`-9999` denotes sea-level/coastal nodata cells grouped within `<500 m`) |

---

## Environmental Covariate Folder (`data/da/`) & SaTScan Folder (`data/satscan/`)

* **`data/da/`:** Place the 12 gridded MODIS/GLDAS parameter CSV files (`Air Temperature`, `EVI`, `LAI`, `LST`, `NDVI`, `PET`, `Potential evaporation rate`, `Rain precipitation rate`, `Soil moisture`, `Specific humidity`, `Surface Pressure`, `Wind speed`) into `data/da/` (and `DatesMonth.csv` into `data/`). Script `03_Spatial_Autocorrelation_and_LDA.R` automatically aggregates these layers by phase (`India_Phase_I_pars.csv`, `India_Phase_II_pars.csv`, `India_Phase_III_pars.csv`) and extracts point-matched covariates for Linear Discriminant Analysis. *(Note: Because GitHub enforces a 100 MB per-file limit, if any raw multi-year grid CSV in `da/` exceeds 100 MB, include the phase-averaged `India_Phase_I_pars.csv`, `India_Phase_II_pars.csv`, and `India_Phase_III_pars.csv` files directly in `data/` or archive the raw grid CSVs on Zenodo.)*
* **`data/satscan/`:** Place the phase-wise SaTScan v10.1.2 cluster output files (`Phase_I.col.dbf`, `Phase_I.gis.dbf`, `Phase_II.col.dbf`, `Phase_II.gis.dbf`, `Phase_III.col.dbf`, `Phase_III.gis.dbf`) here for automated LDA classification linkage.

---

## Analytical Workflow & Methodology Summary

1. **Temporal Stratification & Kaplan–Meier Survival (`code/01_Phase_Delineation_and_KM.R`):**
   * Adopts the 10th percentile of monthly national case counts (`65.5` cases) as the minimum sustained transmission threshold to partition the epidemic into **Phase I** (Dec 2019–Feb 2021), **Phase II** (Jul 2021–Nov 2021), and **Phase III** (Jan 2022–Mar 2025) (`Table 1`, `Figure 1`).
   * Fits phase-specific threshold-based Kaplan–Meier survival curves using 90th-percentile monthly attack cutoffs (`Figure S1`), coding only the first month of consecutive supra-threshold months as an incident episode.
2. **Negative Binomial Regression (`code/02_Negative_Binomial_Regression.R`):**
   * Fits univariate Negative Binomial regression models (`MASS::glm.nb`) across proximity bands for local roadways (`Road`), national highways (`NH`), and topographic elevation (`Elevation`), using `<2,000 m` and `<500 m` as reference categories (`Table S3`).
3. **Environmental Aggregation, Spatial Autocorrelation & LDA (`code/03_Spatial_Autocorrelation_and_LDA.R`):**
   * Aggregates the 12 gridded environmental layers in `data/da/` across Phases I–III, computes Global Moran's I and Anselin Local Moran's I (LISA) across districts using inverse-distance spatial weights (`Table S4`, `Figure S3`), links retrospective space–time discrete Poisson clusters from **SaTScan v10.1.2** (`Figure 3`, `Table S5`), and runs phase-wise Linear Discriminant Analysis (`MASS::lda`) and ANOVA screening at $p \le 0.05$ (`Table S6`).
4. **Predictive Climatic Suitability Modelling & District $R_0$ (`code/04_ML_Climatic_Suitability_and_R0.R`):**
   * Generates buffered pseudo-absences (`50–70 km` exclusion buffer, two replications per presence point, balanced at 0.5 prevalence) and evaluates **11 machine learning algorithms** (`GLM`, `GAM`, `RF`, `GBM`, `NNET`, `MARS`, `FDA`, `CT`, `SVM`, `NB`, `ADA`) across 8 metrics (`Accuracy`, `AUC`, `ERROR_RATE`, `F1_SCORE`, `KAPPA`, `LOGLOSS`, `ROC`, `TSS`; `Tables S7–S9`).
   * Combines **Random Forest (RF)**, **Classification Tree (CT)**, and **Support Vector Machine (SVM)** via ensemble averaging to generate phase-wise climatic suitability surfaces (`Figure 4`), and estimates district-level basic reproduction numbers ($R_0$) via Attack Rate (`AR`), Exponential Growth (`EG`), and Maximum Likelihood (`ML`) methods (`Table S10`).
5. **Time-Varying Reproduction Number ($R_t$) & GARMA Forecasting (`code/05_GARMA_Rt_Forecast.R`):**
   * Fits a Negative Binomial GARMA model (`MASS::glm.nb`) to monthly $R_t$ (`EpiEstim` input series `data/ARMA_Rt_up.csv` with columns `Time`, `Cases`, `NDVI`, `AirT`, `EVI`, `RF`, `PET`, `SoilM`, `SurP`, `Wind`, `PotEvp`) incorporating annual and semi-annual harmonic terms, AR(1) lag, MA(1) deviance residual lag, and climatic covariates to project $R_t$ through December 2030 with 90% confidence intervals (`Figure 5`).
6. **Phase-wise Genomic Vulnerability Assessment (`data/LSD_genomic_metadata.csv`, `Table 2`):**
   * All 27 complete Indian LSDV genome sequences analysed across Phases I ($n = 5$), II ($n = 3$), and III ($n = 19$) are publicly available in NCBI GenBank under the accession numbers listed in `data/LSD_genomic_metadata.csv` (and `Table S2`).
   * The genomic analysis used **PathoGVI** (Genomic Virulence Index Calculator), an in-house computational platform developed to estimate genomic virulence indices from pathogen sequence data using multiple algorithms and user-defined parameters. The software is currently under consideration for copyright registration, and the formal application is yet to be submitted. Therefore, the source code and access credentials are not publicly available at this stage. Upon reasonable request, restricted access to the platform may be granted to the editors and reviewers for scientific verification and reproducibility of the reported results, subject to confidentiality conditions.

---

## How to Run

1. Clone or download this repository and set your R working directory to the root `LSD_India_EcoEvolutionary_Dynamics/` folder.
2. Install required R packages (`R >= 4.3.0`):
   ```r
   install.packages(c(
     "dplyr", "tidyr", "data.table", "openxlsx", "ggplot2", "MASS",
     "survival", "survminer", "foreign", "sf", "spdep", "terra",
     "geosphere", "mgcv", "gbm", "randomForest", "mda", "earth",
     "nnet", "rpart", "caret", "kernlab", "e1071", "ada", "pROC",
     "psych", "Metrics", "ModelMetrics", "R0", "zoo", "lubridate"
   ))
   ```
3. Run the scripts sequentially:
   ```r
   source("code/01_Phase_Delineation_and_KM.R")
   source("code/02_Negative_Binomial_Regression.R")
   source("code/03_Spatial_Autocorrelation_and_LDA.R")
   source("code/04_ML_Climatic_Suitability_and_R0.R")
   source("code/05_GARMA_Rt_Forecast.R") # Requires data/ARMA_Rt_up.csv
   ```
