###############################################################################
# scRNA-seq Processing Pipeline (QC + Merge + Cell Cycle Regression)
# Author: Chuang Zhao
###############################################################################

setwd("./")

############################
# 1. Load packages
############################

library(Seurat)
library(ggplot2)
library(dplyr)
library(biomaRt)

############################
# 2. Load and QC each sample
############################

seuratObj_list <- list()

for (i in seq_along(dirs)) {
  
  # Load data
  counts <- Read10X(data.dir = dirs[i])
  obj <- CreateSeuratObject(counts, project = names(dirs)[i], min.cells = 3, min.features = 200)
  
  # Mito percentage
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = mt_pattern)
  print(dim(obj))
  
  # QC before filtering
  vp <- VlnPlot(obj, pt.size = 0, features = c("nFeature_RNA","nCount_RNA","percent.mt"))
  ggsave(paste0(names_dirs[i], "_before_QC.png"), vp, width = 7, height = 5)
  
  # Filter cells
  q <- quantile(obj$nFeature_RNA, probs = c(0.025, 0.975))
  obj <- subset(obj, subset = nFeature_RNA > q[1] & nFeature_RNA < q[2] & percent.mt < 10)
  print(dim(obj))
  
  # QC after filtering
  vp <- VlnPlot(obj, pt.size = 0, features = c("nFeature_RNA","nCount_RNA","percent.mt"))
  ggsave(paste0(names_dirs[i], "_after_QC.png"), vp, width = 7, height = 5)
  
  # Preprocess
  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj, nfeatures = 2000)
  obj <- ScaleData(obj)
  obj <- RunPCA(obj, verbose = FALSE)
  
  seuratObj_list[[i]] <- obj
}

############################
# 3. Merge samples
############################

cat("==== Merging seurat objects ====\n")

merged <- seuratObj_list[[1]]
if (length(seuratObj_list) > 1) {
  for (i in 2:length(seuratObj_list)) {
    merged <- merge(merged, y = seuratObj_list[[i]])
  }
}

cat("==== Merge done ====\n")

############################
# 4. Cell cycle genes (human → mouse)
############################

s.genes <- Seurat::cc.genes.updated.2019$s.genes
g2m.genes <- Seurat::cc.genes.updated.2019$g2m.genes

human <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
mouse <- useMart("ensembl", dataset = "mmusculus_gene_ensembl")

s.genes_m <- getLDS(
  attributes = "hgnc_symbol", filters = "hgnc_symbol", values = s.genes,
  mart = human, attributesL = "mgi_symbol", martL = mouse, uniqueRows = TRUE
)$MGI.symbol

g2m.genes_m <- getLDS(
  attributes = "hgnc_symbol", filters = "hgnc_symbol", values = g2m.genes,
  mart = human, attributesL = "mgi_symbol", martL = mouse, uniqueRows = TRUE
)$MGI.symbol

############################
# 5. Cell cycle scoring
############################

merged <- CellCycleScoring(merged, s.features = s.genes_m, g2m.features = g2m.genes_m)

# Visualization
ggplot(merged@meta.data, aes(S.Score, G2M.Score)) +
  geom_point(aes(color = Phase)) +
  theme_minimal()

DimPlot(merged, reduction = "tsne") + coord_fixed()
ggsave("Phase_before_scale.pdf", width = 4, height = 4)

############################
# 6. Regress out cell cycle
############################

merged <- ScaleData(merged, vars.to.regress = c("S.Score", "G2M.Score"))

############################
# 7. Clustering and visualization
############################

merged <- RunPCA(merged, npcs = 50, verbose = FALSE)

merged <- FindNeighbors(merged, dims = 1:40)
merged <- FindClusters(merged, resolution = 0.4)

merged <- RunUMAP(merged, dims = 1:40)
merged <- RunTSNE(merged, dims = 1:40)

############################
# 8. Save
############################

saveRDS(merged, "seuratObj_NK1.1+_cc.rds")