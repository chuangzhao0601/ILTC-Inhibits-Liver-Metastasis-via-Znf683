###############################################################################
# Create Seurat Object and Standardize Cell Names for TCR Matching
# Author: Chuang Zhao
# Description:
# This script reads multiple gene expression matrices (CSV format), merges them
# into a single count matrix, creates a Seurat object with metadata, and
# generates standardized cell names for downstream TCR matching.
###############################################################################

setwd("/home/zcshixi7/project/ILTC/upload/")

library(Seurat)
library(dplyr)
library(Matrix)

############################
# 1. Read and merge expression matrices
############################

# Directory containing CSV expression matrices
data_dir <- "/home/zcshixi7/project/ILTC/TCR/GSE164522/raw/"

# Get all CSV files
file_list <- list.files(data_dir, pattern = "\\.csv$", full.names = TRUE)

# Read expression matrices
expr_list <- lapply(file_list, function(f) {
  data <- read.csv(f, row.names = 1)
  as.matrix(data)
})

# Keep common genes across all datasets
common_genes <- Reduce(intersect, lapply(expr_list, rownames))
expr_list <- lapply(expr_list, function(mat) mat[common_genes, ])

# Merge matrices into one count matrix
counts <- do.call(cbind, expr_list)

# Check matrix dimension
dim(counts)

############################
# 2. Load metadata
############################

metadata_file <- "/home/zcshixi7/project/ILTC/TCR/GSE164522/raw/GSE164522_CRLM_metadata.csv"
metadata <- read.csv(metadata_file, row.names = 1)

# Standardize cell barcodes
colnames(counts) <- gsub("_", "-", colnames(counts))

############################
# 3. Create Seurat object
############################

seurat_obj <- CreateSeuratObject(
  counts = counts,
  meta.data = metadata
)

############################
# 4. Generate standardized cell names
############################

# Standardize patient IDs
seurat_obj$Patient <- NA
seurat_obj$Patient[seurat_obj$patient == "patient08"] <- "P08"
seurat_obj$Patient[seurat_obj$patient == "patient09"] <- "P09"
seurat_obj$Patient[seurat_obj$patient == "patient10"] <- "P10"
seurat_obj$Patient[seurat_obj$patient == "patient11"] <- "P11"
seurat_obj$Patient[seurat_obj$patient == "patient12"] <- "P12"
seurat_obj$Patient[seurat_obj$patient == "patient13"] <- "P13"
seurat_obj$Patient[seurat_obj$patient == "patient14"] <- "P14"
seurat_obj$Patient[seurat_obj$patient == "patient15"] <- "P15"
seurat_obj$Patient[seurat_obj$patient == "patient16"] <- "P16"
seurat_obj$Patient[seurat_obj$patient == "patient17"] <- "P17"

# Standardize tissue annotations
seurat_obj$Tissue <- NA
seurat_obj$Tissue[seurat_obj$sample == "metastasis tumor"] <- "MT"
seurat_obj$Tissue[seurat_obj$sample == "primary tumor"] <- "PT"
seurat_obj$Tissue[seurat_obj$sample == "metastasis normal"] <- "MN"
seurat_obj$Tissue[seurat_obj$sample == "primary normal"] <- "PN"
seurat_obj$Tissue[seurat_obj$sample == "PBMC"] <- "PBMC"
seurat_obj$Tissue[seurat_obj$sample == "lymph node"] <- "LN"
seurat_obj$Tissue[seurat_obj$sample == "metastasis normal2"] <- "MN2"
seurat_obj$Tissue[seurat_obj$sample == "metastasis normal1"] <- "MN1"
seurat_obj$Tissue[seurat_obj$sample == "metastasis tumor1"] <- "MT1"
seurat_obj$Tissue[seurat_obj$sample == "metastasis tumor2"] <- "MT2"

# Create standardized cell names
seurat_obj$newcellname <- paste(
  seurat_obj$Patient,
  seurat_obj$Tissue,
  rownames(seurat_obj@meta.data),
  sep = "_"
)

# Standardize barcode suffix
seurat_obj$newcellname <- gsub("-\\d+$", "-1", seurat_obj$newcellname)

############################
# 5. Save Seurat object
############################

saveRDS(seurat_obj, "GSE164522.rds")