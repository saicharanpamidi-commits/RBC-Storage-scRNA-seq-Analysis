# HPC_Project
# RBC Storage scRNA-seq Analysis

This project performs a comprehensive single-cell RNA-seq analysis of red blood cells (RBCs) stored over time using the Seurat and Monocle3 packages in R. It includes data preprocessing, dimensionality reduction, clustering, marker identification, storage stress scoring, and pseudotime trajectory inference.

---

## Dataset Description

The dataset includes scRNA-seq count matrices from two storage conditions:
- **Day 1** (fresh RBCs)
- **Day 15** (stored RBCs)

Data is processed using the 10x Genomics format and stored in two separate directories:
- `/Users/saich/Downloads/GSE184916_RAW`
- `/Users/saich/Downloads/GSE184916_RAW 2`

---

## Dependencies

Install the following R packages (if not already installed):

```r
install.packages(c("seurat", "tidyverse", "patchwork", "Rtsne", "uwot", "Matrix", "devtools"))
devtools::install_github("cole-trapnell-lab/monocle3")
devtools::install_github("satijalab/seurat-wrappers")
```

Load all necessary libraries:

```r
library(Seurat)
library(tidyverse)
library(patchwork)
library(Rtsne)
library(uwot)
library(Matrix)
library(monocle3)
library(SeuratWrappers)
```

---

## Workflow Summary

### Step 1: Create Seurat Objects

- Load 10X data from Day 1 and Day 15.
- Merge both into a single Seurat object.

### Step 2: Preprocessing and Clustering

- Normalize, scale, run PCA and UMAP.
- Perform clustering to identify cell subtypes.

### Step 3: Cluster Comparison

- Generate bar plots comparing cluster proportions between Day 1 and Day 15.
- Perform Chi-squared test for statistical difference.

### Step 4: Marker Identification

- Use `FindAllMarkers` to identify genes enriched in each cluster.

### Step 5: Storage Stress Scoring

- Define a list of genes related to storage stress.
- Use `AddModuleScore` to score each cell.
- Visualize scores using UMAP and violin plots.

### Step 6: Pseudotime Analysis (Monocle 3)

- Convert Seurat object to Monocle3 `CellDataSet`.
- Learn pseudotime trajectories.
- Identify root state and visualize pseudotime.

### Step 7: Storage Stress Across Pseudotime

- Transfer module score to Monocle object.
- Visualize how storage stress changes along pseudotime.

### Step 8: Dynamic Gene Discovery

- Use `graph_test` to find genes varying along pseudotime.
- Plot the top dynamic gene expression profile.

---

## Outputs

- UMAP plots colored by cluster and storage day.
- Barplots of cluster proportions.
- Storage stress violin and feature plots.
- Pseudotime trajectory colored by cluster, pseudotime, and stress score.
- List and plots of dynamic genes.
