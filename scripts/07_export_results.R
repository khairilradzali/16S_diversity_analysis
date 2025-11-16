# Save top taxa tables
write.csv(top_phyla_table, file.path(out_dir, "Top_Phyla_Fertilized_vs_Unfertilized.csv"), row.names=FALSE)
write.csv(top_genera_table, file.path(out_dir, "Top_Genera_Fertilized_vs_Unfertilized.csv"), row.names=FALSE)

# Save plots
# ggsave(file.path(out_dir, "StackedBarplot_Phylum.png"), p_phylum)
# ggsave(file.path(out_dir, "StackedBarplot_Genus.png"), p_genus)
