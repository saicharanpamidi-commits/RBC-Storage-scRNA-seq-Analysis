
=================# INSTALLING AND LOADING REQUIRED PACKAGES =================
options(repos = "https://cran.r-project.org")

# Install core packages
install.packages(c("seurat", "tidyverse", "patchwork", "Rtsne", "uwot", "Matrix"))

# Load libraries
library(Seurat)
library(tidyverse)
library(patchwork)
library(Rtsne)
library(uwot)
library(Matrix)


=================# LOADING AND CREATE SEURAT OBJECTS==============================

Day1.data  <- Read10X("/Users/saich/Downloads/GSE184916_RAW")
Day15.data <- Read10X("/Users/saich/Downloads/GSE184916_RAW 2")

day1  <- CreateSeuratObject(counts = Day1.data, project = "RBC_Day1")
day15 <- CreateSeuratObject(counts = Day15.data, project = "RBC_Day15")

day1$storage_day  <- "Day1"
day15$storage_day <- "Day15"

rbc.combined <- merge(day1, y = day15, add.cell.ids = c("Day1", "Day15"), project = "RBC_Storage")


=================# PREPROCESSING: NORMALIZATION, SCALING, PCA, UMAP, CLUSTERING =================

rbc.combined <- NormalizeData(rbc.combined)
rbc.combined <- FindVariableFeatures(rbc.combined)
rbc.combined <- ScaleData(rbc.combined)
rbc.combined <- RunPCA(rbc.combined)

# Visualize PCA elbow plot
ElbowPlot(rbc.combined)

# UMAP and clustering
rbc.combined <- RunUMAP(rbc.combined, dims = 1:12)
rbc.combined <- FindNeighbors(rbc.combined, dims = 1:12)
rbc.combined <- FindClusters(rbc.combined, resolution = 0.5)

=================# UMAP VISUALIZATION =================

DimPlot(rbc.combined, group.by = "storage_day", label = TRUE)
DimPlot(rbc.combined, reduction = "umap", label = TRUE, group.by = "seurat_clusters")


=================# CLUSTERING COMPOSITION ANALYSIS =================

rbc.combined$cluster <- Idents(rbc.combined)

cluster_table   <- table(rbc.combined$storage_day, rbc.combined$cluster)
cluster_prop    <- prop.table(cluster_table, margin = 1)
cluster_prop_df <- as.data.frame(as.table(cluster_prop))

# Plot cluster proportions
ggplot(cluster_prop_df, aes(x = Var2, y = Freq, fill = Var1)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(x = "Cluster", y = "Proportion", fill = "Storage Day") +
  ggtitle("Cluster Composition: Day 1 vs Day 15") +
  theme_minimal()

# Statistical test
chisq.test(cluster_table)


=================# MARKER GENE IDENTIFICATION =================

rbc.combined <- JoinLayers(rbc.combined)
markers <- FindAllMarkers(rbc.combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
head(markers)

=================# STORAGE STRESS MODULE SCORE =================

storage_genes <- list(c("BNIP3L", "HMOX1", "ACVR2B", "HEMGN", "HBA2", "HBB"))

rbc.combined <- AddModuleScore(
  object   = rbc.combined,
  features = storage_genes,
  name     = "StorageStress"
)

# Visualize Storage Stress on UMAP
FeaturePlot(rbc.combined, features = "StorageStress1", min.cutoff = "q10", max.cutoff = "q90")

# Violin plot: Compare scores
VlnPlot(rbc.combined, features = "StorageStress1", group.by = "storage_day", pt.size = 0.1) + 
  ggtitle("Storage Stress Score by Storage Day")

=================# PSEUDOTIME ANALYSIS WITH MONOCLE 3 =================

# Install Monocle3 and SeuratWrappers if needed
if (!requireNamespace("monocle3", quietly = TRUE)) {
  install.packages("devtools")
  devtools::install_github("cole-trapnell-lab/monocle3")
}
install.packages("devtools")
devtools::install_github("satijalab/seurat-wrappers")

# Load Monocle 3 and wrapper
library(monocle3)
library(SeuratWrappers)

# Convert to CellDataSet (CDS)
rbc.cds <- as.cell_data_set(rbc.combined)

# Transfer metadata
rbc.cds@clusters$UMAP$clusters <- rbc.combined$seurat_clusters
colData(rbc.cds)$storage_day   <- rbc.combined$storage_day

# Cluster and learn trajectory
rbc.cds <- cluster_cells(rbc.cds)
rbc.cds <- learn_graph(rbc.cds)

# Plot initial trajectory
plot_cells(rbc.cds, color_cells_by = "seurat_clusters", 
           label_groups_by_cluster = FALSE, label_leaves = TRUE, label_branch_points = TRUE)

# Helper: Get root node
get_earliest_principal_node <- function(cds) {
  closest_vertex <- as.matrix(cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex[colnames(cds), ])
  freq <- as.data.frame(table(closest_vertex))
  principal_node <- as.character(freq[which.max(freq$Freq), "closest_vertex"])
  return(principal_node)
}

# Order cells in pseudotime
rbc.cds <- order_cells(rbc.cds, root_pr_nodes = get_earliest_principal_node(rbc.cds))

# Optional: Order with manual root cells (e.g., cluster 1)
early_cells <- colnames(rbc.cds)[rbc.cds@clusters$UMAP$clusters == 1]
rbc.cds <- order_cells(rbc.cds, root_cells = early_cells)

# Plot pseudotime
plot_cells(rbc.cds, color_cells_by = "pseudotime", 
           label_groups_by_cluster = FALSE, label_leaves = TRUE, label_branch_points = TRUE) +
  ggtitle("Pseudotime Trajectory of RBCs")

=================# STORAGE STRESS SCORE ACROSS PSEUDOTIME =================

colData(rbc.cds)$StorageStress1 <- rbc.combined$StorageStress1

plot_cells(rbc.cds, color_cells_by = "StorageStress1", 
           label_groups_by_cluster = FALSE, label_leaves = TRUE, label_branch_points = TRUE) +
  ggtitle("Storage Stress Score across Pseudotime")

=================# DYNAMIC GENES ALONG PSEUDOTIME =================

gene_fits <- graph_test(rbc.cds, neighbor_graph = "principal_graph", cores = 4)

# Filter significant genes
deg_genes <- subset(gene_fits, q_value < 0.05)
head(deg_genes[order(deg_genes$morans_I, decreasing = TRUE), ])

# Plot top dynamic gene
top_gene <- rownames(deg_genes[which.max(deg_genes$morans_I), ])
rowData(rbc.cds)$gene_short_name <- rownames(rowData(rbc.cds))

plot_genes_in_pseudotime(rbc.cds[top_gene, ], color_cells_by = "pseudotime")

