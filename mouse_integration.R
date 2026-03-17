###############################################################################
# Harmony Integration and Clustering of ILTC Cells
# Author: Chuang Zhao
# Description:
# This script performs data integration of lvMet and HCC datasets,
# normalization, cell cycle regression, Harmony batch correction,
# clustering, and dimensionality reduction (tSNE & UMAP).
###############################################################################

setwd("/hwdata/home/zcshixi7/project/ILTC/upload/new/")

############################
# 1. Load packages and data
############################

library(Seurat)
library(harmony)
library(ggplot2)

# Load datasets
lvMet <- readRDS("./mouse_lvMet.rds")
lvMet$dataset <- "lvMet"

HCC <- readRDS("./mouse_HCC.rds")
HCC$dataset <- "HCC"

############################
# 2. Merge and preprocessing
############################

# Merge datasets
ILTC <- merge(x = lvMet, y = HCC)

# Split by dataset for normalization
obj.list <- SplitObject(ILTC, split.by = "dataset")

# Normalize and find variable features
obj.list <- lapply(obj.list, function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})

# Select shared highly variable genes
shared.hvg <- SelectIntegrationFeatures(object.list = obj.list)
VariableFeatures(ILTC) <- shared.hvg

############################
# 3. Cell cycle regression
############################

# Define cell cycle genes
m.s.genes <- c("Mcm4","Rrm2","Uhrf1","Msh2","Gmnn","Mcm2","Exo1","Cdc45",
               "Chaf1b","Ubr7","Dscc1","Fen1","Slbp","Rad51ap1","Hells",
               "Cdc6","Nasp","Clspn","Dtl","Prim1","Gins2","Tipin","Usp1",
               "Pola1","Mcm6","Wdr76","Ung","Blm","Mcm5","Tyms","Rpa2",
               "Cdca7","Pcna","Ccne2","Rfc2","Rrm1","E2f8","Rad51",
               "Casp8ap2","Brip1")

m.g2m.genes <- c("Hmgb2","Cdk1","Nusap1","Ube2c","Birc5","Tpx2","Top2a",
                 "Ndc80","Cks2","Nuf2","Cks1b","Mki67","Tmpo","Cenpf",
                 "Tacc3","Prc1","Smc4","Ccnb2","Ckap2l","Ckap2","Aurkb",
                 "Bub1","Kif11","Anp32e","Tubb4b","Gtse1","Kif20b",
                 "Hjurp","Cdca3","Jpt1","Cdc20","Ttk","Cdc25c","Kif2c",
                 "Rangap1","Ncapd2","Dlgap5","Cdca2","Cdca8","Ect2",
                 "Kif23","Hmmr","Aurka","Psrc1","Anln","Lbr","Ckap5",
                 "Cenpe","Ctcf","Nek2","G2e3","Gas2l3","Cbx5","Cenpa")

# Cell cycle scoring
ILTC <- CellCycleScoring(
  ILTC,
  s.features = m.s.genes,
  g2m.features = m.g2m.genes
)

# Regress out cell cycle effects
ILTC <- ScaleData(
  ILTC,
  vars.to.regress = c("S.Score", "G2M.Score"),
  features = rownames(ILTC)
)

############################
# 4. Dimensional reduction (PCA)
############################

ILTC <- RunPCA(ILTC, features = VariableFeatures(ILTC))

# Optional visualization
DimPlot(ILTC, reduction = "pca")
ElbowPlot(ILTC, ndims = 50)

# Select PCs explaining >90% variance
var.explained <- ILTC[["pca"]]@stdev^2
cumvar <- cumsum(var.explained) / sum(var.explained)
pc.use <- which(cumvar > 0.90)[1]

############################
# 5. Harmony integration
############################

ILTC <- RunHarmony(
  object = ILTC,
  group.by.vars = "sample",
  plot_convergence = TRUE
)

############################
# 6. Clustering
############################

ILTC <- FindNeighbors(
  ILTC,
  reduction = "harmony",
  dims = 1:40
)

resolutions <- seq(0.5, 1.5, by = 0.1)

ILTC <- FindClusters(
  ILTC,
  resolution = resolutions,
  algorithm = 1,
  verbose = FALSE
)

############################
# 7. Non-linear dimensional reduction
############################

# tSNE
ILTC <- RunTSNE(
  ILTC,
  reduction = "harmony",
  dims = 1:40,
  check_duplicates = FALSE
)

# UMAP
ILTC <- RunUMAP(
  ILTC,
  reduction = "harmony",
  dims = 1:40,
  reduction.name = "umap_harmony"
)

############################
# 8. Save results
############################

saveRDS(ILTC, "ILTC_harmony_integrated.rds")