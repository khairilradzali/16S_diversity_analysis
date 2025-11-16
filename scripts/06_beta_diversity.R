# Bray-Curtis PCoA
ordu <- ordinate(ps_rel, method="PCoA", distance="bray")
plot_ordination(ps_rel, ordu, color="Treatment", shape="Niche")

# PERMANOVA & betadisper per niche
niche_order <- c("1_Bulk soil","2_Rhizosphere","3_Rhizoplane","4_Endosphere")
beta_summary <- data.frame()
# Loop over niches as in your script
