# Microbiome Co-occurrence Network Analysis

This repository contains the scripts and outputs for **genus-level microbiome co-occurrence networks**, built per **Niche × Treatment group**, using CLR-normalized abundances. Networks are filtered to the **top 25% highest-degree nodes**, with nodes and edges annotated for visualization in **Gephi**.

---

## 📂 Repository Structure

microbiome_networks/
├─ out/phyloseq_object.rds # Original phyloseq object
├─ metadata.csv # Sample metadata (Niche, Treatment, etc.)
├─ network_analysis.R # Main R script
├─ Phylum_color_legend.png # Optional legend visualization
├─ <Niche>_<Treatment>/ # Output subfolders per group
│ ├─ node_metrics.csv
│ ├─ keystones.csv
│ ├─ edges.csv
│ ├─ network_filtered.graphml
│ ├─ network_filtered.rds
│ └─ network_statistics.csv
├─ all_network_summaries.csv # Combined network statistics
└─ README.md

markdown
Copy code

---

## ⚙️ Requirements

R (≥4.0) with the following packages:

- `phyloseq`
- `microbiome`
- `igraph`
- `Hmisc`
- `dplyr`
- `tidyr`
- `scales`
- `ggplot2`

Install missing packages with:

```r
install.packages(c("igraph","Hmisc","dplyr","tidyr","scales","ggplot2"))
BiocManager::install(c("phyloseq","microbiome"))
📝 Input Files
Phyloseq object (phyloseq_object.rds): Contains OTU/ASV table, taxonomy, and sample metadata.

Metadata CSV (metadata.csv): Must include at least the columns:

Niche — environmental/biological niche

Treatment — experimental group

⚡ How It Works
Load phyloseq object and integrate metadata.

Aggregate OTUs to Genus level and add pseudocount.

CLR-transform the data for compositional analysis.

Filter low-abundance taxa (min_total_abundance threshold).

Compute Spearman correlations for taxa pairs.

Filter correlations by r.threshold and p.threshold.

Build igraph network, keeping only top-degree nodes (top_degree_fraction).

Compute node-level metrics:

Degree, Strength, Betweenness, Closeness, Eigenvector, PageRank, Clustering

Keystone score = mean normalized Degree + Betweenness + Eigenvector + PageRank

Export outputs per Niche × Treatment:

Node and edge tables

Keystone genera

Network statistics

GraphML and RDS files for Gephi or further analysis

Optional Phylum color legend for visualization.

📊 Outputs
Node metrics: node_metrics.csv

Top keystones: keystones.csv

Edges table: edges.csv

Filtered network: network_filtered.graphml, network_filtered.rds

Network statistics: network_statistics.csv

Combined summary: all_network_summaries.csv

🎨 Visualization
Networks can be visualized in Gephi using the exported graphml files.

Node color = Phylum (see Phylum color legend)

Edge color = Sign of correlation (Positive/Negative)

Edge width = Absolute correlation strength

⚙️ Parameters (modifiable in network_analysis.R)
Parameter	Default	Description
pseudocount	1	Added to OTU counts before CLR
r.threshold	0.8	Minimum correlation for network edges
p.threshold	0.01	Maximum p-value for correlation significance
min_total_abundance	10	Minimum total count per genus
top_keystones	20	Number of top keystone genera exported
top_degree_fraction	0.25	Fraction of nodes to keep by degree

📌 Notes
Networks are subsetted by Niche × Treatment to allow comparisons.

Small networks (<3 nodes) are automatically skipped.

Keystone scoring is normalized across Degree, Betweenness, Eigenvector, and PageRank.