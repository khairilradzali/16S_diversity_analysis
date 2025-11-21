# =======================================================
# MICROBIOME CO-OCCURRENCE NETWORK (CLR-normalized)
# =======================================================
# Author: Your Name
# Date: YYYY-MM-DD
# Purpose: Construct genus-level microbiome networks per Niche × Treatment.
#          Filter top 25% nodes by degree. Export nodes, edges, keystones, stats,
#          and Phylum color legend for Gephi.
# =======================================================

# -------------------------------
# 1. Load required libraries
# -------------------------------
packages <- c("phyloseq","microbiome","igraph","Hmisc","dplyr","tidyr","scales","ggplot2")
lapply(packages, library, character.only = TRUE)

# -------------------------------
# 2. Define paths and parameters
# -------------------------------
phyloseq_rds_path <- "C:/Users/User/Desktop/microbiome_pipeline/out/phyloseq_object.rds"
metadata_path     <- "C:/Users/User/OneDrive/Desktop/metadata.csv"
output_dir        <- "C:/Users/User/Desktop/microbiome_networks"

pseudocount         <- 1
r.threshold         <- 0.8
p.threshold         <- 0.01
min_total_abundance <- 10
top_keystones       <- 20
top_degree_fraction <- 0.25   # top 25% nodes by degree

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------
# 3. Load phyloseq object + metadata
# -------------------------------
ps <- readRDS(phyloseq_rds_path)
meta <- read.csv(metadata_path, row.names = 1, stringsAsFactors = FALSE)
sample_data(ps) <- sample_data(meta)
saveRDS(ps, file.path(output_dir, "phyloseq_object_with_meta.rds"))
cat("✅ Metadata integrated. Sample variables:\n"); print(sample_variables(ps))

# -------------------------------
# 4. Phylum color palette
# -------------------------------
phylum_colors <- c(
  "Proteobacteria"="#1f77b4","Acidobacteriota"="#ff7f0e","Actinobacteriota"="#2ca02c",
  "Firmicutes"="#d62728","Bacteroidota"="#9467bd","Verrucomicrobiota"="#8c564b",
  "Crenarchaeota"="#e377c2","Desulfobacterota"="#7f7f7f","Cyanobacteria"="#17becf",
  "Myxococcota"="#bcbd22","Spirochaetota"="#aec7e8","Planctomycetota"="#ffbb78",
  "Sumerlaeota"="#98df8a","Chloroflexi"="#ff9896","Fibrobacterota"="#c5b0d5",
  "Patescibacteria"="#c49c94","Deinococcota"="#f7b6d2","Gemmatimonadota"="#c7c7c7",
  "Campilobacterota"="#dbdb8d","Bdellovibrionota"="#9edae5","Armatimonadota"="#17becf",
  "Nitrospirota"="#393b79"
)

# -------------------------------
# 5. Function: Build network and export
# -------------------------------
build_network_from_phyloseq <- function(ps_input, subdir, niche, treat,
                                        pseudocount = 1,
                                        r.threshold = 0.7,
                                        p.threshold = 0.05,
                                        min_total_abundance = 10,
                                        top_keystones = 20,
                                        top_degree_fraction = 0.25) {
  
  message("\nRunning network analysis in: ", subdir)
  dir.create(subdir, showWarnings = FALSE, recursive = TRUE)
  
  # Aggregate at Genus + CLR
  ps_genus <- tax_glom(ps_input, "Genus")
  ps_genus_pc <- transform_sample_counts(ps_genus, function(x) x + pseudocount)
  ps_clr <- microbiome::transform(ps_genus_pc, "clr")
  
  otu_clr <- as.data.frame(otu_table(ps_clr))
  if (taxa_are_rows(ps_clr)) otu_clr <- t(otu_clr)
  
  otu_counts <- as.data.frame(otu_table(ps_genus))
  if (taxa_are_rows(ps_genus)) otu_counts <- t(otu_counts)
  
  # Filter low-abundance taxa
  keep_taxa <- colSums(otu_counts, na.rm = TRUE) >= min_total_abundance
  otu_clr <- otu_clr[, keep_taxa, drop = FALSE]
  if (ncol(otu_clr) < 3) return(NULL)  # skip small networks
  
  # -------------------------------
  # 5a. Compute correlations
  # -------------------------------
  rc <- Hmisc::rcorr(as.matrix(otu_clr), type = "spearman")
  r.val <- rc$r; p.val <- rc$P
  r.val[p.val >= p.threshold] <- 0
  r.val[abs(r.val) < r.threshold] <- 0
  adjm <- r.val
  diag(adjm) <- 0
  
  # Build igraph
  net.grph <- graph.adjacency(adjm, mode="undirected", weighted=TRUE, diag=FALSE)
  net.grph <- delete.vertices(net.grph, degree(net.grph)==0)
  if (vcount(net.grph) < 3) return(NULL)
  
  # Preserve signed weights
  E(net.grph)$weight_signed <- E(net.grph)$weight
  E(net.grph)$weight <- abs(E(net.grph)$weight_signed)
  E(net.grph)$Sign <- ifelse(E(net.grph)$weight_signed >= 0, "Positive", "Negative")
  E(net.grph)$color <- ifelse(E(net.grph)$Sign == "Positive", "#1f77b4", "#ff3b3b")
  E(net.grph)$width <- scales::rescale(E(net.grph)$weight, to=c(1,6))
  
  # Node attributes
  tax_df <- as.data.frame(tax_table(ps_genus)); tax_df$Node <- rownames(tax_df)
  for (tax_col in setdiff(colnames(tax_df), "Node")) {
    net.grph <- set_vertex_attr(net.grph, tax_col, value=tax_df[[tax_col]][match(V(net.grph)$name, tax_df$Node)])
  }
  V(net.grph)$color <- phylum_colors[V(net.grph)$Phylum]
  V(net.grph)$color[is.na(V(net.grph)$color)] <- "#cccccc"
  
  # -------------------------------
  # 5b. Node metrics + keystones
  # -------------------------------
  g_abs <- net.grph
  E(g_abs)$invw <- 1 / ifelse(E(g_abs)$weight > 0, E(g_abs)$weight, 1)
  V(net.grph)$degree <- degree(net.grph)
  V(net.grph)$strength <- strength(g_abs)
  V(net.grph)$pagerank <- page_rank(g_abs)$vector
  V(net.grph)$closeness <- closeness(g_abs, weights=E(g_abs)$invw, normalized=TRUE)
  V(net.grph)$betweenness <- betweenness(g_abs, weights=E(g_abs)$invw, normalized=TRUE)
  V(net.grph)$eigenvector <- eigen_centrality(g_abs)$vector
  
  # Keystone score (normalized)
  norm_col <- function(x) if (diff(range(x, na.rm=TRUE))==0) rep(0,length(x)) else (x - min(x, na.rm=TRUE))/diff(range(x, na.rm=TRUE))
  v_metrics <- data.frame(Node=V(net.grph)$name,
                          Degree=V(net.grph)$degree,
                          Betweenness=V(net.grph)$betweenness,
                          Eigenvector=V(net.grph)$eigenvector,
                          PageRank=V(net.grph)$pagerank,
                          stringsAsFactors = FALSE)
  v_metrics$KeystoneScore <- rowMeans(v_metrics[,c("Degree","Betweenness","Eigenvector","PageRank")] %>% lapply(norm_col), na.rm=TRUE)
  keystones <- v_metrics %>% arrange(desc(KeystoneScore)) %>% head(top_keystones)
  
  # -------------------------------
  # 5c. Filter top-degree nodes
  # -------------------------------
  degree_cutoff <- quantile(V(net.grph)$degree, probs=1-top_degree_fraction)
  keep_nodes <- V(net.grph)[V(net.grph)$degree >= degree_cutoff]
  net.filtered <- induced_subgraph(net.grph, vids = keep_nodes)
  
  # -------------------------------
  # 5d. Export
  # -------------------------------
  write.csv(v_metrics, file.path(subdir,"node_metrics.csv"), row.names = FALSE)
  write.csv(keystones, file.path(subdir,"keystones.csv"), row.names = FALSE)
  write.csv(as_data_frame(net.filtered, what="edges"), file.path(subdir,"edges.csv"), row.names = FALSE)
  write_graph(net.filtered, file.path(subdir,"network_filtered.graphml"), format="graphml")
  saveRDS(net.filtered, file.path(subdir,"network_filtered.rds"))
  
  # Return basic network stats
  stats <- data.frame(
    Niche = niche, Treatment = treat,
    Nodes = vcount(net.filtered),
    Edges = ecount(net.filtered),
    Density = edge_density(net.filtered),
    AvgDegree = mean(V(net.filtered)$degree)
  )
  return(stats)
}

# -------------------------------
# 6. Run networks per Niche × Treatment
# -------------------------------
meta_df <- as.data.frame(sample_data(ps))
groups <- unique(meta_df[, c("Niche","Treatment")])
summary_all <- list()

for (i in seq_len(nrow(groups))) {
  niche <- groups$Niche[i]; treat <- groups$Treatment[i]
  ps_sub <- subset_samples(ps, Niche == niche & Treatment == treat)
  ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)
  if (nsamples(ps_sub) < 3) next
  subdir <- file.path(output_dir, paste0(gsub(" ", "_", niche), "_", gsub(" ", "_", treat)))
  stats <- build_network_from_phyloseq(ps_sub, subdir, niche, treat,
                                       pseudocount, r.threshold, p.threshold,
                                       min_total_abundance, top_keystones, top_degree_fraction)
  if (!is.null(stats)) summary_all[[length(summary_all)+1]] <- stats
}

if (length(summary_all)>0) {
  summary_df <- do.call(rbind, summary_all)
  write.csv(summary_df, file.path(output_dir,"all_network_summaries.csv"), row.names = FALSE)
}

# -------------------------------
# 7. Optional: Phylum color legend (ggplot)
# -------------------------------
df_colors <- data.frame(Phylum=names(phylum_colors), Color=unname(phylum_colors), x=seq_along(phylum_colors))
ggplot(df_colors, aes(x=x, y=0)) +
  geom_tile(aes(fill=Color), color="black", width=0.6, height=0.6) +
  geom_text(aes(label=Phylum), y=-0.5, angle=45, hjust=1, vjust=1, size=4.5, fontface="bold") +
  scale_fill_identity() + coord_fixed(ratio=1, clip="off") +
  xlim(0.5, length(phylum_colors)+0.5) + ylim(-3,1.2) +
  theme_void() + ggtitle("Phylum Color Legend") +
  theme(plot.title = element_text(face="bold", hjust=0.5, size=16),
        plot.margin = margin(20,30,60,30))
