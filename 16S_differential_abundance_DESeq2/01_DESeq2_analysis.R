# --------------------------------------------------------
# 01_DESeq2_analysis.R
# Differential Abundance Analysis for 16S Amplicon Data
# --------------------------------------------------------

# -------------------------------
# 0️⃣ Load libraries
# -------------------------------
library(phyloseq)
library(DESeq2)
library(dplyr)
library(ggplot2)
library(forcats)
library(patchwork)  # for combining plots

# -------------------------------
# 1️⃣ Setup
# -------------------------------
# Input: phyloseq object 'ps' should be loaded beforehand
# Example: ps <- readRDS("data/phyloseq_object.rds")

# Create output directories if not exists
if(!dir.exists("out")) dir.create("out")
if(!dir.exists("out/DESeq2_by_niche")) dir.create("out/DESeq2_by_niche")

# -------------------------------
# 2️⃣ Differential abundance (overall)
# -------------------------------
dds <- phyloseq_to_deseq2(ps, ~ Treatment + Niche)
dds <- DESeq(dds)

# Results: Fertilized vs Unfertilized
res <- results(dds, contrast = c("Treatment", "Fertilized", "Unfertilized"))
res_df <- as.data.frame(res)
res_df$ASV <- rownames(res_df)

# Filter significant ASVs
sig_asvs <- res_df %>%
  filter(!is.na(padj) & padj < 0.05)

# Merge taxonomy
tax_tab <- as.data.frame(tax_table(ps))
tax_tab$ASV <- rownames(tax_tab)

sig_tax <- sig_asvs %>%
  left_join(tax_tab, by = "ASV") %>%
  mutate(
    log2FoldChange = as.numeric(log2FoldChange),
    Genus = ifelse(is.na(Genus), "Unassigned", as.character(Genus)),
    Phylum = ifelse(is.na(Phylum), "Unassigned", as.character(Phylum))
  )

# Aggregate to genus level
genus_summary <- sig_tax %>%
  group_by(Genus, Phylum) %>%
  summarise(log2FoldChange = mean(log2FoldChange), .groups = "drop") %>%
  arrange(desc(abs(log2FoldChange)))

# Top 20 genera
top20_genus <- genus_summary %>% 
  filter(Genus != "Unassigned") %>%
  slice_head(n = 20) %>%
  mutate(Genus_label = Genus)

# Plot top 20 genera
p_overall <- ggplot(top20_genus, aes(x = fct_reorder(Genus_label, log2FoldChange),
                                     y = log2FoldChange, fill = Phylum)) +
  geom_col(color = "black", width = 0.8) +
  coord_flip() +
  labs(
    title = "Top 20 Differential Genera (Fertilized vs Unfertilized)",
    x = "Genus",
    y = "Log2 Fold Change",
    fill = "Phylum"
  ) +
  scale_fill_brewer(palette = "Set3") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.y = element_text(face = "italic"),
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

# Save outputs
write.csv(top20_genus, file = "out/Top20_Genus_Log2FC.csv", row.names = FALSE)
ggsave("out/Top20_Genus_Log2FC.png", p_overall, width = 10, height = 8, dpi = 300)

# -------------------------------
# 3️⃣ Differential abundance by niche
# -------------------------------
niches <- unique(sample_data(ps)$Niche)
all_plots <- list()

for (niche in niches) {
  
  cat("Running DESeq2 for niche:", niche, "\n")
  
  ps_sub <- subset_samples(ps, Niche == niche)
  
  # Ensure Treatment factor
  sample_data(ps_sub)$Treatment <- factor(sample_data(ps_sub)$Treatment,
                                          levels = c("Unfertilized", "Fertilized"))
  
  if(length(unique(sample_data(ps_sub)$Treatment)) < 2){
    cat("Skipping niche", niche, "due to <2 treatment levels\n")
    next
  }
  
  dds <- phyloseq_to_deseq2(ps_sub, ~ Treatment)
  dds <- DESeq(dds)
  
  res <- results(dds, contrast = c("Treatment", "Fertilized", "Unfertilized"))
  res_df <- as.data.frame(res)
  res_df$ASV <- rownames(res_df)
  
  sig_asvs <- res_df %>%
    filter(!is.na(padj) & padj < 0.05)
  
  if(nrow(sig_asvs) == 0){
    cat("No significant ASVs for niche:", niche, "\n")
    next
  }
  
  tax_tab <- as.data.frame(tax_table(ps_sub))
  tax_tab$ASV <- rownames(tax_tab)
  
  sig_tax <- sig_asvs %>%
    left_join(tax_tab, by = "ASV") %>%
    mutate(
      log2FoldChange = as.numeric(log2FoldChange),
      Genus = ifelse(is.na(Genus), "Unassigned", as.character(Genus)),
      Phylum = ifelse(is.na(Phylum), "Unassigned", as.character(Phylum))
    )
  
  genus_summary <- sig_tax %>%
    group_by(Genus, Phylum) %>%
    summarise(log2FoldChange = mean(log2FoldChange), .groups = "drop") %>%
    arrange(desc(abs(log2FoldChange)))
  
  top20_genus <- genus_summary %>%
    filter(Genus != "Unassigned") %>%
    slice_head(n = 20) %>%
    mutate(Genus_label = Genus)
  
  # Plot
  p <- ggplot(top20_genus, aes(x = fct_reorder(Genus_label, log2FoldChange),
                               y = log2FoldChange, fill = Phylum)) +
    geom_col(color = "black", width = 0.8) +
    coord_flip() +
    labs(title = niche, x = "Genus", y = "Log2 Fold Change", fill = "Phylum") +
    scale_fill_brewer(palette = "Set3") +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.y = element_text(face = "italic"),
      axis.title = element_text(face = "bold"),
      legend.title = element_text(face = "bold")
    )
  
  all_plots[[niche]] <- p
  
  # Save CSV
  write.csv(top20_genus,
            file = paste0("out/DESeq2_by_niche/Top20_Genus_Log2FC_", gsub(" ", "_", niche), ".csv"),
            row.names = FALSE)
}

# -------------------------------
# 4️⃣ Combine plots (2x2)
# -------------------------------
# Ensure consistent niche order
niche_order <- c("1_Bulk soil", "2_Rhizosphere", "3_Rhizoplane", "4_Endosphere")
niche_order <- niche_order[niche_order %in% names(all_plots)]

combined_plot <- (all_plots[[niche_order[1]]] | all_plots[[niche_order[2]]]) /
                 (all_plots[[niche_order[3]]] | all_plots[[niche_order[4]]])

# Save combined figure
ggsave("out/DESeq2_by_niche/Top20_Genus_Combined.png", combined_plot,
       width = 16, height = 12, dpi = 300)

cat("Differential abundance analysis completed. Outputs saved in 'out/' folder.\n")
