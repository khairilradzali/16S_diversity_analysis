# 16S Project Pipeline

## Overview
This repository contains an **R-based pipeline** for processing and analyzing **16S amplicon sequencing data**. It performs:

- Preprocessing of phyloseq objects
- Alpha and beta diversity analyses
- Taxonomic composition visualization (Phylum & Genus level)
- PERMANOVA and dispersion tests
- Export of top taxa tables and plots

The scripts are designed for **interactive use in RStudio** or **batch execution**.

---

## Repository Structure

16S_project_pipeline/
├── data/ # Input data (not included; confidential)
├── out/ # Output files (plots, CSV tables)
├── scripts/ # Analysis scripts
│ ├── 01_load_packages.R
│ ├── 02_load_data.R
│ ├── 03_preprocess_ps.R
│ ├── 04_alpha_diversity.R
│ ├── 05_taxonomic_composition.R
│ ├── 06_beta_diversity.R
│ └── 07_export_results.R
└── README.md

yaml
Copy code

---

## Getting Started

### Prerequisites
- R ≥ 4.2
- RStudio recommended
- Internet connection to install missing packages

### Install Required Packages
```r
source("scripts/01_load_packages.R")
Data
Place your phyloseq object (phyloseq_object.rds) and optional soil physicochemical data (soil_physicochemical_analysis.csv) in the data/ folder.

Note: data/ is not included in the repository due to confidentiality.

Running the Pipeline
Run the scripts in order:

r
Copy code
source("scripts/02_load_data.R")
source("scripts/03_preprocess_ps.R")
source("scripts/04_alpha_diversity.R")
source("scripts/05_taxonomic_composition.R")
source("scripts/06_beta_diversity.R")
source("scripts/07_export_results.R")
Each script performs a specific analysis and generates outputs in the out/ folder.

Outputs
Plots: Alpha diversity, PCoA, stacked barplots for Phylum & Genus

Tables: Top phyla and genera per treatment (CSV format)

Summary: PERMANOVA and dispersion test results

Notes
The pipeline is designed for interactive exploration; users may modify plotting parameters as needed.

Confidential raw sequencing data is not included in this repository.

You can extend the pipeline by adding new diversity metrics, ordination methods, or taxa plots.