# Phylum-level plots
physeq_phylum <- ps %>%
  tax_glom("Phylum") %>%
  transform_sample_counts(function(x) x / sum(x)) %>%
  psmelt() %>%
  filter(Abundance > 0.02)
# Generate stacked barplot as in your original script

# Genus-level plots & top genera tables
physeq_genus <- ps %>%
  tax_glom("Genus") %>%
  transform_sample_counts(function(x) x / sum(x)) %>%
  psmelt()
# Top 15 genera + plotting
