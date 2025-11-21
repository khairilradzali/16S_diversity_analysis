# 16S Differential Abundance Analysis

This repository contains code and outputs for **differential abundance analysis** of 16S rRNA amplicon sequencing data using **DESeq2** in R. The analysis compares microbial communities across treatments (Fertilized vs Unfertilized) and niches (Bulk soil, Rhizosphere, Rhizoplane, Endosphere).

---

## Repository Structure

16S_Differential_Analysis/
├── data/ # Input data (e.g., phyloseq object, raw sequencing data)
│ └── phyloseq_object.rds # Example: preprocessed phyloseq object
├── out/ # Output folder for results
│ ├── Top20_Genus_Log2FC.csv # Top 20 differential genera (overall)
│ ├── Top20_Genus_Log2FC.png # Plot of top 20 genera
│ └── DESeq2_by_niche/ # Niche-specific results
│ ├── Top20_Genus_Log2FC_<niche>.csv
│ └── Top20_Genus_Combined.png # Combined figure of 4 niches
├── 01_DESeq2_analysis.R # Main R script performing DESeq2 analysis
├── .gitignore # Git ignore file (ignores intermediate/large files)
└── README.md # This file

yaml
Copy code

---

## Setup

1. Install required R packages if not already installed:

```r
install.packages(c("phyloseq", "DESeq2", "dplyr", "ggplot2", "forcats", "patchwork"))
Place your phyloseq object (.rds file) in the data/ folder.
Example: data/phyloseq_object.rds

Usage
Open 01_DESeq2_analysis.R in RStudio or an R session.

Load your phyloseq object:

r
Copy code
ps <- readRDS("data/phyloseq_object.rds")
Run the script. The following outputs will be generated in the out/ folder:

Top20_Genus_Log2FC.csv → Top 20 differential genera across all samples.

Top20_Genus_Log2FC.png → Plot of top 20 differential genera.

DESeq2_by_niche/Top20_Genus_Log2FC_<niche>.csv → Niche-specific results.

DESeq2_by_niche/Top20_Genus_Combined.png → Combined figure of all niches.

Notes
The script filters ASVs with adjusted p-value < 0.05.

Genera labeled as "Unassigned" are excluded from plots.

Plots are saved in PNG format with publication-ready aesthetics.