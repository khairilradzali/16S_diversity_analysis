# Rarefy
ps_rarefied <- rarefy_even_depth(ps, sample.size = 8000, rngseed = 123, replace = FALSE)

# Shannon & Simpson
richness <- estimate_richness(ps_rarefied, measures = c("Shannon","Simpson"))
richness$Sample <- rownames(richness)
richness <- cbind(richness, sample_data(ps_rarefied)[rownames(richness), "Treatment", drop = FALSE])

# Plot per niche
niche_order <- c("1_Bulk soil", "2_Rhizosphere", "3_Rhizoplane", "4_Endosphere")
# (Loop over niches to generate plots, as in your original script)
