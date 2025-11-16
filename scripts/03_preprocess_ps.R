# Remove contaminants & low-abundance ASVs
ps <- subset_taxa(ps, !(Family %in% c("Mitochondria") | Order %in% c("Chloroplast")))
ps <- filter_taxa(ps, function(x) sum(x) > 5, TRUE)

# Optional: relative abundance
ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))
