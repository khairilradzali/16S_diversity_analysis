# Paths
data_dir <- "data"
out_dir <- "out"

# Load phyloseq object
ps_file <- file.path(out_dir, "phyloseq_object.rds")
ps <- readRDS(ps_file)

# Load soil data (anonymized)
soil_file <- file.path(data_dir, "soil_physicochemical_analysis.csv")
soil <- read.csv(soil_file, row.names = 1)
