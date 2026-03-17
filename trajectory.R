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

###monocle3
# Load packages
library(Seurat)
library(monocle3)
library(ggplot2)
library(Matrix)
library(igraph)

# Load Seurat object
ILTC <- readRDS("/hwdata/home/zcshixi7/project/ILTC/mouse/cycle/test3/ILTC.rds")

# Set cluster identity
Idents(ILTC) <- "RNA_snn_res.0.5"

# Annotate cell subtype
ILTC$subcelltype1 <- "Zfp683+NKT"
ILTC$subcelltype1[ILTC$RNA_snn_res.0.5 %in% c("3")] <- "naiveNKT"
ILTC$subcelltype1 <- Idents(ILTC)

# Annotate tissue group
ILTC$newtissue <- NA
ILTC$newtissue[ILTC$tissue %in% c("liver")] <- "liver"
ILTC$newtissue[ILTC$tissue %in% c("lvMet","HCC")] <- "tumor"

# Extract expression matrix
expr_matrix <- as(
  as.matrix(GetAssayData(ILTC, assay = "RNA", slot = "counts")),
  "sparseMatrix"
)

# Prepare metadata
cell_metadata <- ILTC@meta.data

gene_annotation <- data.frame(
  gene_short_name = rownames(ILTC),
  row.names = rownames(ILTC)
)

# Create monocle3 object
cds <- new_cell_data_set(
  expr_matrix,
  cell_metadata = cell_metadata,
  gene_metadata = gene_annotation
)

# Preprocess data
cds <- preprocess_cds(cds, num_dim = 20)

# Check PC variance
plot_pc_variance_explained(cds)

# Dimensional reduction
cds <- reduce_dimension(cds, preprocess_method = "PCA")

# Use Seurat UMAP embedding
cds.embed <- cds@int_colData$reducedDims$UMAP
int.embed <- Embeddings(ILTC, reduction = "umap")
int.embed <- int.embed[rownames(cds.embed), ]
cds@int_colData$reducedDims$UMAP <- int.embed

# Cluster cells and learn trajectory
cds <- cluster_cells(cds, reduction_method = "UMAP")
cds <- learn_graph(cds)

# Define root node based on naiveNKT
get_earliest_principal_node <- function(cds, subcelltype1 = "naiveNKT") {
  
  cell_ids <- which(colData(cds)[,"subcelltype1"] == subcelltype1)
  
  closest_vertex <-
    cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  
  root_pr_nodes <-
    igraph::V(principal_graph(cds)[["UMAP"]])$name[
      as.numeric(names(which.max(table(closest_vertex[cell_ids, ]))))
    ]
  
  root_pr_nodes
}

# Order cells
cds <- order_cells(
  cds,
  root_pr_nodes = get_earliest_principal_node(cds)
)

# Plot pseudotime
p <- plot_cells(
  cds,
  color_cells_by = "pseudotime",
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  graph_label_size = 1.5,
  cell_size = 0.2
)

p

# Save figure
ggsave("monocle3.svg", p, device = "svg", width = 7, height = 6)

