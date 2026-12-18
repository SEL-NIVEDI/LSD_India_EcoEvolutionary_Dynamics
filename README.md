# Evolutionary Bottlenecks and Ecological Corridors Drive the Continental Invasion of Lumpy Skin Disease Virus in India

This archive contains the complete processed epidemiological datasets, district spatial boundary shapefiles, monthly gridded environmental layers, retrospective SaTScan cluster outputs, MAFFT-aligned viral genome sequences and phase metadata, PathoGVI verification guide, and R analysis scripts supporting the manuscript **"Evolutionary bottlenecks and ecological corridors drive the continental invasion of Lumpy Skin Disease virus in India"** (December 2019–August 2025).

**Licence:** All datasets and original analysis scripts in this archive are shared under a **Creative Commons Attribution 4.0 International (CC-BY 4.0)** licence upon publication.

---

## Repository Structure

```text
LSD_India_EcoEvolutionary_Dynamics/
├── README.md                                        # Full data dictionary, GUI parameters, PathoGVI guide, and execution instructions
├── data/
│   ├── Book5_Final.csv                              # Primary processed district-level outbreak, demographic, and connectivity dataset (3,883 rows; 1,257 district-month records)
│   ├── ARMA_Rt_up.csv                               # National monthly Rt (from Script 05) and 12 environmental covariates (2020-01 to 2025-12) for GARMA forecasting
│   ├── LSD_genomic_metadata.csv                     # Master NCBI GenBank accession table for all 27 Indian LSDV genomes (Table S2)
│   ├── 2011_Dist/                                   # District-level administrative boundary shapefile (.shp, .shx, .dbf, .prj)
│   ├── da/                                          # 12 monthly gridded MODIS/GLDAS environmental parameter CSVs (2019-12 to 2025-03)
│   ├── satscan/                                     # SaTScan v10.1.2 retrospective cluster outputs for Phase I, Phase II, and Phase III
│   └── genomics/                                    # Phase-wise MAFFT-aligned multi-FASTA files, metadata CSVs, and PathoGVI Quick Manual
│       ├── phase1_aligned.fasta                     # Phase I alignment (n = 5 complete Indian LSDV genomes)
│       ├── phase1_metadata.csv                      # Phase I sequence metadata for PathoGVI
│       ├── phase2_aligned.fasta                     # Phase II alignment (n = 3 complete Indian LSDV genomes)
│       ├── phase2_metadata.csv                      # Phase II sequence metadata for PathoGVI
│       ├── phase3_aligned.fasta                     # Phase III alignment (n = 19 complete Indian LSDV genomes)
│       ├── phase3_metadata.csv                      # Phase III sequence metadata for PathoGVI
│       └── PathoGVI_Quick_Manual.txt                # Direct PathoGVI web-tool URL, password, and step-by-step reproducibility guide
└── code/
    ├── 01_Phase_Delineation_and_KM.R                # Phase stratification (10th pct = 65.5), demographic coverage (Table 1), and Kaplan–Meier survival (Figure S1)
    ├── 02_Negative_Binomial_Regression.R            # Univariate Negative Binomial regression for roads, national highways, and elevation (Table S3)
    ├── 03_Spatial_Autocorrelation_and_LDA.R         # Phase environmental aggregation (data/da/), Global & Local Moran's I (Table S4), SaTScan linkage, and LDA (Table S6)
    ├── 04_ML_Climatic_Suitability_and_R0.R          # 11-model ML climatic suitability, RF+CT+SVM ensemble mapping (Figure 4), and district R0 (Table S10)
    ├── 05_National_Rt_Estimation_EpiEstim.R         # Parametric gamma serial interval, R0 estimation, and monthly national Rt estimation (EpiEstim)
    └── 06_GARMA_Rt_Forecast.R                       # Negative Binomial GARMA forecast of monthly Rt through December 2030 with 90% CI (Figure 5)
```

---

## Variable Dictionaries

### 1. Primary Processed Outbreak Dataset (`data/Book5_Final.csv`)

Comprises **3,883** georeferenced processed entries (**8,077** outbreaks; **4,013,979** affected bovines; **214,350** deaths) spanning **1,257** unique district–month records across India (December 2019–August 2025).

| Column Name | Type | Units / Format | Description |
| :--- | :--- | :--- | :--- |
| `Id` | Integer | — | Unique record identifier (`1`–`3883`) |
| `State` | String | — | Indian State or Union Territory name |
| `District` | String | — | District name harmonized to `data/2011_Dist/2011_Dist.shp` |
| `lat` | Numeric | Decimal degrees (°N) | Outbreak / district latitude (WGS 84) |
| `long` | Numeric | Decimal degrees (°E) | Outbreak / district longitude (WGS 84) |
| `Month` | Integer | `1`–`12` | Calendar month (`1` = January, `12` = December) |
| `Year` | Integer | `2019`–`2025` | Calendar year |
| `Date` | String | `YYYY-M` | Year–month identifier |
| `OB` | Integer | Count | Number of reported Lumpy Skin Disease outbreaks |
| `Attack` | Integer | Count | Number of affected bovines (cases) |
| `Death` | Integer | Count | Number of bovine deaths |
| `Pop` | Integer | Headcount | District bovine (cattle + buffalo) population (20th Livestock Census, DAHD) |
| `Road` | Numeric | Meters (m) | Shortest Euclidean distance to local roadways (OpenStreetMap) |
| `NH` | Numeric | Meters (m) | Shortest Euclidean distance to National Highways (OpenStreetMap) |
| `Railway` | Numeric | Meters (m) | Shortest Euclidean distance to railways (OpenStreetMap) |
| `Elevation` | Numeric | Meters (m) | Topographic elevation from DIVA-GIS DEM (`-9999` denotes coastal/sea-level nodata cells grouped in `<500 m`) |

### 2. Monthly National Rt and Climatic Time Series (`data/ARMA_Rt_up.csv`)

Contains 72 monthly rows (`2020-01` to `2025-12`) linking the monthly national Rt series estimated in `code/05_National_Rt_Estimation_EpiEstim.R` with national monthly environmental covariates used by `code/06_GARMA_Rt_Forecast.R`.

| Column Name | Type | Units / Range | Description |
| :--- | :--- | :--- | :--- |
| `Time` | String | `YYYY-MM` | Year and month |
| `Cases` | Numeric | Dimensionless (Rt) | Monthly national effective reproduction number (Rt) estimated via `EpiEstim` |
| `LST` | Numeric | °C | Land surface temperature (MODIS `MOD11A2`) |
| `NDVI` | Numeric | `-1` to `1` | Normalized Difference Vegetation Index (MODIS `MOD13A1`) |
| `Humidity` | Numeric | `kg/kg` | Specific humidity (GLDAS v2 `GLDAS_NOAH025_M 2.1`) |
| `AirT` | Numeric | `K` | Near-surface air temperature (GLDAS v2) |
| `EVI` | Numeric | `-1` to `1` | Enhanced Vegetation Index (MODIS `MOD13A1`) |
| `LAI` | Numeric | `m²/m²` | Leaf Area Index (MODIS `MOD15A2H`) |
| `RF` | Numeric | `kg/m²/s` | Rainfall precipitation rate (GLDAS v2) |
| `PET` | Numeric | `mm` | Potential evapotranspiration (MODIS `MOD16A2`) |
| `SoilM` | Numeric | `kg/m²` | Soil moisture, 0–10 cm (GLDAS v2) |
| `SurP` | Numeric | `Pa` | Surface atmospheric pressure (GLDAS v2) |
| `Wind` | Numeric | `m/s` | Near-surface wind speed (GLDAS v2) |
| `PotEvp` | Numeric | `W/m²` | Potential evaporation rate (GLDAS v2) |

### 3. Monthly Gridded Environmental Layers (`data/da/`)

Twelve CSV files (`India_AirT_f_inst.csv`, `India_EVI.csv`, `India_LAI.csv`, `India_LST.csv`, `India_NDVI.csv`, `India_PET.csv`, `India_PotEvap_tavg.csv`, `India_Rainf_f_tavg.csv`, `India_SoilMoi0_10cm_inst.csv`, `India_Sphqair_f_inst.csv`, `India_SurfP_f_inst.csv`, `India_Wind_f_inst.csv`), each containing 7 spatial header columns (`DISTRICT`, `ST_NM`, `ST_CEN_CD`, `DT_CEN_CD`, `censuscode`, `long`, `lat`) followed by 64 monthly columns (`2019-12` through `2025-03`) in the units listed above (see also Table S1).

---

## Software Versions & GUI Parameter Documentation

* **R (`v4.3`):** All statistical modelling, machine learning, R0/Rt estimation, and GARMA forecasting (`code/01`–`06`).
* **SaTScan (`v10.1.2`):** Retrospective space–time discrete Poisson model; time aggregation = 2 months; maximum spatial cluster size = 8% of population at risk (Phase I, Phase II) / 7–8% sensitivity check (Phase III); maximum temporal window = 50% of phase duration; circular spatial window; 999 Monte Carlo replications; significance threshold p <= 0.05. Full outputs are archived in `data/satscan/Phase I/`, `Phase II/`, and `Phase III/`.
* **ArcMap (`v10.8.2`) & QGIS (`v3.14`):** Global Moran's I and Anselin Local Moran's I (LISA) using inverse-distance spatial weights (`p <= 0.05`), Euclidean distance extraction for roads/highways, and cartographic visualization (Figures 2–4, Figures S2–S3).
* **MAFFT (`v7`):** Phase-wise multiple sequence alignment of the 27 complete Indian LSDV genomes retrieved from NCBI GenBank (`data/genomics/phase1_aligned.fasta`, `phase2_aligned.fasta`, `phase3_aligned.fasta`).

---

## Phase-Wise Genomic Analysis (`data/genomics/` & PathoGVI Quick Manual)

All 27 complete Indian LSDV genome sequences (Phase I: n = 5; Phase II: n = 3; Phase III: n = 19) are publicly available from **NCBI GenBank** under the accessions listed in `data/LSD_genomic_metadata.csv` (and Electronic Supplementary Material Table S2). Aligned multi-FASTA files and phase metadata CSVs are included directly in `data/genomics/`.

The six genomic indices reported in **Table 2** were calculated using the **PathoGVI** web platform:

* **Web Tool URL:** `https://14.139.153.105/gvi/login.html`
* **Password:** `Sel#2027_nivedi`

### GVI Quick Manual
1. Open the web tool (`https://14.139.153.105/gvi/login.html`) and log in with the password above.
2. Upload the aligned multi-FASTA (`data/genomics/phase1_aligned.fasta`, `phase2_aligned.fasta`, or `phase3_aligned.fasta`).
3. Upload the metadata CSV (`data/genomics/phase1_metadata.csv`, `phase2_metadata.csv`, or `phase3_metadata.csv`).
4. Set **Organism class** to `Virus` and **Genome type** to `DNA`.
5. Set **Host codon table** to `Cattle` and **Generation time** to `LSD`.
6. Leave all advanced options and index weights at default.
7. Press **Compute GVI** and wait for it to finish.
8. Interpret the result (reproducing Table 2: nucleotide diversity pi, pairwise genetic distance, mutation burden, dN/dS ratio, Codon Adaptation Index [CAI], and GC deviation).

---

## How to Run the R Pipeline

1. Download and unzip this archive, and set your R working directory to the root `LSD_India_EcoEvolutionary_Dynamics/` folder.
2. Install required packages (`R >= 4.3.0`):
   ```r
   install.packages(c(
     "dplyr", "tidyr", "tidyverse", "data.table", "openxlsx", "ggplot2",
     "plotly", "scales", "chron", "MASS", "survival", "survminer", "foreign",
     "sf", "spdep", "terra", "geosphere", "mgcv", "gbm", "randomForest",
     "mda", "earth", "nnet", "rpart", "caret", "kernlab", "e1071", "ada",
     "pROC", "psych", "Metrics", "ModelMetrics", "R0", "EpiEstim",
     "incidence", "zoo", "lubridate"
   ))
   ```
3. Run scripts `01` through `06` sequentially:
   ```r
   source("code/01_Phase_Delineation_and_KM.R")
   source("code/02_Negative_Binomial_Regression.R")
   source("code/03_Spatial_Autocorrelation_and_LDA.R")
   source("code/04_ML_Climatic_Suitability_and_R0.R")
   source("code/05_National_Rt_Estimation_EpiEstim.R")
   source("code/06_GARMA_Rt_Forecast.R")
   ```
