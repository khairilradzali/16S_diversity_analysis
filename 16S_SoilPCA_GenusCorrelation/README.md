# Soil PCA + Microbial Genus Correlation

This repository contains scripts and outputs for performing **Principal Component Analysis (PCA)** on soil physicochemical properties and correlating microbial genera (16S rRNA amplicon data) with soil PCA axes.

---

## Project Overview

- Collapse amplicon sequence variants (ASVs) to genus level.
- Filter soil variables based on significance between fertilized vs unfertilized samples.
- Perform PCA on soil data.
- Correlate genus abundances with PCA axes.
- Visualize soil PCA with arrows representing significant microbial genera.

---

## Files

| File | Description |
|------|-------------|
| `01_SoilPCA_GenusCorrelation.R` | Main R script for soil PCA and microbial genus correlation. |
| `soil_physicochemical_analysis.csv` | Input CSV with soil physicochemical data. |
| `Significant_Genus_PCA_Correlation.csv` | Output table of significant genera correlations with PCA axes. |
| `Soil_PCA_GenusCorrelation.png` | Output high-resolution PCA plot. |

---

## Usage

1. Clone the repository:

```bash
git clone https://github.com/<your-username>/<repo-name>.git
Open 01_SoilPCA_GenusCorrelation.R in RStudio or another R environment.

Ensure you have installed required libraries:

r
Copy code
install.packages(c("dplyr","tidyr","phyloseq","FactoMineR","factoextra","ggrepel","ggnewscale","tibble"))
Run the script. The outputs (.csv and .png) will be saved in the working directory.

Notes
Adjust selected_samples, topN, and arrow_scale parameters at the top of the script as needed.

Ensure that the sample names in your soil CSV and phyloseq object match.

Plot aesthetics and scaling for arrows can be modified in the script.