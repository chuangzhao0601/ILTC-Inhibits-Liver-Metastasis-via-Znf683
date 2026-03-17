###############################################################################
# Harmony Integration and Clustering of Immune Cells
# Author: Chuang Zhao
# Description:
# This script performs preprocessing, Harmony batch correction,
# clustering, and UMAP visualization on the immune cell dataset.
###############################################################################

setwd("/home/zcshixi7/project/ILTC/upload/")

############################
# 1. Load packages and data
############################

library(Seurat)
library(harmony)
library(ggplot2)
library(future)

# Parallel computing
plan("multicore", workers = 10)
options(future.globals.maxSize = 1000 * 1024^3)

# Load Seurat object
all <- readRDS("./GSE164522.rds")

DefaultAssay(all) <- "RNA"

############################
# 2. Data preprocessing
############################

# Identify highly variable genes
all <- FindVariableFeatures(all, selection.method = "vst", nfeatures = 2000)

# Cell cycle scoring
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes
all <- CellCycleScoring(all, s.features = s.genes, g2m.features = g2m.genes)

# Scaling and PCA
all <- ScaleData(all, features = rownames(all), verbose = TRUE)
all <- RunPCA(all, features = VariableFeatures(all), npcs = 20, verbose = FALSE)

############################
# 3. Harmony integration and clustering
############################

# Batch correction
all <- RunHarmony(
  object = all,
  group.by.vars = "ID",
  assay.use = "RNA",
  plot_convergence = TRUE,
  max.iter.harmony = 10
)

# Neighbor graph and clustering
all <- FindNeighbors(all, reduction = "harmony", dims = 1:20)

resolutions <- seq(0.4, 1.6, by = 0.2)
all <- FindClusters(all, resolution = resolutions, algorithm = 1, verbose = FALSE)

# UMAP visualization
all <- RunUMAP(
  object = all,
  reduction = "harmony",
  dims = 1:20,
  reduction.name = "umap_harmony"
)

############################
# 4. Save results
############################

saveRDS(all, "human_immune.rds")







