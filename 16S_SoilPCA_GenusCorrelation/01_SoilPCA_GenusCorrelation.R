# ============================================
# 01_SoilPCA_GenusCorrelation.R
# Soil PCA + Microbial Genus Correlation
# Robust end-to-end (paste & run)
# ============================================

# -------------------------------
# 0. Load libraries
# -------------------------------
library(dplyr)
library(tidyr)
library(phyloseq)
library(FactoMineR)
library(factoextra)
library(ggrepel)
library(ggnewscale)
library(tibble)

# -------------------------------
# 1. User control
# -------------------------------
selected_samples <- c("BC1","BC2","BC3","BF1","BF2","BF3")
topN <- 15         # number of genera to show if fallback used
arrow_scale <- 2.5

# -------------------------------
# 2. Prepare genus table
# -------------------------------
ps_genus <- tax_glom(ps, taxrank = "Genus")
genus_table <- as.data.frame(otu_table(ps_genus))
if(taxa_are_rows(ps_genus)) genus_table <- t(genus_table)

# assign genus names
tax_df <- as.data.frame(tax_table(ps_genus))
genus_names <- make.unique(replace(tax_df$Genus, is.na(tax_df$Genus) | tax_df$Genus=="", "Unclassified"))

if(ncol(genus_table) == length(genus_names)) colnames(genus_table) <- genus_names
genus_table <- genus_table %>%
  tibble::rownames_to_column("SampleID") %>%
  pivot_longer(-SampleID, names_to="Genus", values_to="Abundance") %>%
  group_by(SampleID, Genus) %>%
  summarise(Abundance=sum(Abundance, na.rm=TRUE), .groups="drop") %>%
  pivot_wider(names_from=Genus, values_from=Abundance, values_fill=0) %>%
  column_to_rownames("SampleID") %>%
  .[rownames(.) %in% selected_samples, , drop=FALSE] %>%
  .[, colSums(.) > 0, drop=FALSE]

# -------------------------------
# 3. Import soil data
# -------------------------------
soil <- read.csv("soil_physicochemical_analysis.csv", stringsAsFactors = FALSE)

# determine sample column
sample_col <- if("SampleID" %in% colnames(soil)) "SampleID" else if("Treatment" %in% colnames(soil)) "Treatment" else stop("Soil CSV must contain SampleID or Treatment column")
soil <- soil %>% filter(get(sample_col) %in% selected_samples)
rownames(soil) <- soil[[sample_col]]
soil <- soil %>% select(-all_of(sample_col))
soil <- soil %>% mutate(across(everything(), ~as.numeric(suppressWarnings(as.character(.))))) %>% select(where(~!any(is.na(.)))

# match sample order
genus_table <- genus_table[rownames(soil), , drop=FALSE]

# -------------------------------
# 4. Filter soil variables by t-test
# -------------------------------
soil$Treatment <- ifelse(grepl("^BC", rownames(soil)), "Unfertilized", "Fertilized")

t_results <- soil %>% select(-Treatment) %>%
  summarise(across(everything(), ~ {
    res <- try(t.test(. ~ soil$Treatment), silent=TRUE)
    if(inherits(res, "try-error")) tibble(p.value=NA, mean_diff=NA) else tibble(p.value=res$p.value, mean_diff=diff(rev(res$estimate)))
  }, .names="{.col}")) %>%
  pivot_longer(everything(), names_to="Variable", values_to="Result") %>%
  tidyr::unnest_wider(Result)

sig_soil <- t_results %>% filter(!is.na(p.value) & p.value < 0.05) %>% pull(Variable)
soil_sig <- if(length(sig_soil)>0) soil %>% select(all_of(sig_soil)) else soil %>% select(-Treatment)

# -------------------------------
# 5. PCA on soil
# -------------------------------
soil_treatment <- factor(ifelse(grepl("^BC", rownames(soil_sig)), "Unfertilized", "Fertilized"),
                         levels=c("Unfertilized","Fertilized"))
res.pca <- PCA(soil_sig, scale.unit=TRUE, graph=FALSE)

# -------------------------------
# 6. Prepare genus data for correlation
# -------------------------------
genus_scaled <- scale(genus_table)
genus_scaled <- genus_scaled[, apply(genus_scaled,2,sd,na.rm=TRUE)>0, drop=FALSE]

cor_with_p_safe <- function(x,y){
  if(all(is.na(x)) || sd(x,na.rm=TRUE)==0) return(c(cor=NA,p.value=NA))
  res <- try(cor.test(x,y), silent=TRUE)
  if(inherits(res,"try-error")) return(c(cor=NA,p.value=NA))
  c(cor=as.numeric(res$estimate), p.value=as.numeric(res$p.value))
}

valid_genus <- lapply(seq_len(ncol(genus_scaled)), function(i){
  g <- genus_scaled[,i]
  if(all(is.na(g)) || sd(g,na.rm=TRUE)==0) return(NULL)
  r1 <- cor_with_p_safe(g, res.pca$ind$coord[,1])
  r2 <- cor_with_p_safe(g, res.pca$ind$coord[,2])
  c(PC1=r1["cor"], p1=r1["p.value"], PC2=r2["cor"], p2=r2["p.value"])
})
valid_genus <- valid_genus[!sapply(valid_genus,is.null)]
fit_df <- do.call(rbind, valid_genus) %>% as.data.frame()
colnames(fit_df) <- c("PC1","p1","PC2","p2")
fit_df$Genus <- colnames(genus_scaled)
fit_df$corr_strength <- sqrt(fit_df$PC1^2 + fit_df$PC2^2)

# -------------------------------
# 7. Smart selection for plotting
# -------------------------------
fit_sig <- fit_df %>% filter((abs(PC1)>=0.4 & p1<0.1)|(abs(PC2)>=0.4 & p2<0.1))
if(nrow(fit_sig)>0) fit_top <- fit_sig %>% arrange(desc(corr_strength)) %>% slice_head(n=topN) else {
  fit_top <- fit_df %>% arrange(desc(corr_strength)) %>% slice_head(n=topN)
  message("⚠️ No significant genera; using topN by correlation strength.")
}
fit_top$corr_axis <- ifelse(abs(fit_top$PC1)>abs(fit_top$PC2),"PC1","PC2")

# -------------------------------
# 8. PCA Plot with soil & genus arrows
# -------------------------------
soil_vars <- as.data.frame(res.pca$var$coord)
soil_vars$Soil <- rownames(soil_vars)
soil_scale <- 3
arrow_scale <- 1.2

library(ggplot2)
library(ggrepel)
library(ggnewscale)

p <- fviz_pca_ind(res.pca, geom="point", habillage=soil_treatment,
                  palette=c("#1F77B4","#D62728"), addEllipses=FALSE, pointsize=3, repel=TRUE) +
  theme_minimal(base_size=14) +
  geom_segment(data=soil_vars, aes(x=0,y=0,xend=Dim.1*soil_scale,yend=Dim.2*soil_scale),
               arrow=arrow(length=unit(0.3,"cm")), color="black", size=1.5, alpha=0.9) +
  geom_text_repel(data=soil_vars, aes(x=Dim.1*soil_scale, y=Dim.2*soil_scale, label=Soil),
                  color="black", fontface="bold", size=5, box.padding=0.3, segment.color="grey30") +
  ggnewscale::new_scale_color() +
  geom_segment(data=fit_top, aes(x=0,y=0,xend=PC1*arrow_scale,yend=PC2*arrow_scale,color=corr_axis),
               arrow=arrow(length=unit(0.25,"cm")), size=1.2, alpha=0.9) +
  geom_text_repel(data=fit_top, aes(x=PC1*arrow_scale, y=PC2*arrow_scale, label=Genus),
                  size=4.5, fontface="bold.italic", color="darkblue", segment.color="grey50",
                  box.padding=0.4, min.segment.length=0.2) +
  scale_color_manual(values=c("PC1"="#E69F00","PC2"="#56B4E9"), name="Genus correlation axis") +
  labs(title="Soil PCA with correlated microbial genera",
       subtitle="Genera passing relaxed significance (|r| >= 0.4, p < 0.1)",
       x="PC1", y="PC2") +
  theme(plot.title=element_text(face="bold", size=16,hjust=0.5),
        legend.title=element_text(face="bold", size=13),
        legend.text=element_text(size=12),
        legend.key.size=unit(1,"cm"),
        legend.position="right",
        axis.title=element_text(face="bold", size=13),
        panel.grid.minor=element_blank())

# Save outputs
print(p)
ggsave("Soil_PCA_GenusCorrelation.png", p, width=9, height=7, dpi=600)
write.csv(fit_top, "Significant_Genus_PCA_Correlation.csv", row.names=FALSE)
