###CytoTRACE
# Load packages
library(Seurat)
library(CytoTRACE)
library(ggplot2)

# Load Seurat object
ILTC <- readRDS("/hwdata/home/zcshixi7/project/ILTC/mouse/cycle/test3/ILTC.rds")

# Check missing values
table(is.na(ILTC$subcelltype1))

# Prepare phenotype annotation
phenotype <- as.character(ILTC$subcelltype1)
names(phenotype) <- rownames(ILTC@meta.data)

# Extract count matrix
mat <- as.matrix(GetAssayData(ILTC, assay = "RNA", slot = "counts"))

# Run CytoTRACE
results <- CytoTRACE(mat = mat, ncores = 20)

# Extract UMAP coordinates
emb <- Embeddings(ILTC, reduction = "umap")

# Plot CytoTRACE results
p <- plotCytoTRACE(results, phenotype = phenotype, emb = emb)
p

# Save figure
ggsave("plotCytoTRACE.svg", p, device = "svg", width = 15, height = 6)
