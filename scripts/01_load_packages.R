# Install & load all required packages
packages <- c("phyloseq","vegan","ggplot2","DESeq2","picante","dplyr","tidyr",
              "ape","DECIPHER","phangorn","pheatmap","randomForest","ggpubr","tibble","forcats","S4Vectors","ggrepel","ggtext")

for (pkg in packages) {
  if (!require(pkg, character.only = TRUE)) {
    if (pkg %in% c("phyloseq","DESeq2","DECIPHER","phangorn")) BiocManager::install(pkg)
    else install.packages(pkg)
  }
  library(pkg, character.only = TRUE)
}
