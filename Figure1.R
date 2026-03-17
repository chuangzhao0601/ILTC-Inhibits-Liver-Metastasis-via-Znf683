###########################################################
# Related to Figure 1A
###########################################################
# Load packages
library(Seurat)
library(ggplot2)
library(patchwork)

# Load Seurat object
all <- readRDS("/home/zcshixi7/project/ILTC/TCR/GSE164522/immune/harmony/second.rds")

# Load TCR data
alltcr <- read.csv("/home/zcshixi7/project/ILTC/TCR/GSE164522/raw/GSE164522_vdj_final.csv.gz")

# Generate cell names for matching
alltcr$newcellname <- paste(alltcr$Patient_a, alltcr$TISSUE_a, alltcr$barcode, sep = "_")

# Annotate TCR information
all$has_tcr <- "No TCR"
all$has_tcr[all$newcellname %in% alltcr$newcellname] <- "Has TCR"
all$has_tcr <- factor(all$has_tcr, levels = c("No TCR", "Has TCR"))

# Set cell type order
all@meta.data$celltype <-
  ordered(all@meta.data$celltype, levels = c("T cell","NK cell","ILC3","B cell","Plasma cell","Myeloid", "Mast", "Non-immune cell"))

# Define colors
use_colors <- c("T cell"="#F46D43","NK cell"="#FC9272","ILC3"="#FEE08B",
                "B cell"="#41AE76","Plasma cell"="#ABD9E9",
                "Myeloid"="#6BAED6","Mast"="#08519C","Non-immune cell"="#7F7F7F")

# Subsample cells for visualization
set.seed(42)
cells_to_plot <- sample(colnames(all), size = min(20000, ncol(all)))

# UMAP visualization
p1 <- DimPlot(all,reduction = "umap_harmony",group.by = "celltype",
              cols = use_colors,pt.size = 0.01,cells = cells_to_plot,raster = FALSE)
p1
ggsave("Tcell_UMAP.svg",plot = p1,device = "svg",height = 7,width = 8)


# Create subset object
seurat_sampled <- subset(all, cells = cells_to_plot)

# Marker genes
gene <- c("PTPRC", "CD3D", "CD3G", "NCR1")

# Feature plot
p_marker <- FeaturePlot(
  seurat_sampled,
  features = gene,
  reduction = "umap_harmony",
  pt.size = 0.01,
  cols = colorRampPalette(c("#cacaca", "#fee090", "#d73027"))(10),
  order = TRUE
)

# Style adjustment
p_marker <- p_marker &
  NoAxes() &
  theme(panel.border = element_rect(fill = NA, color = "black", size = 1.5))
p_marker

# Save figure
ggsave("p_marker.svg",plot = p_marker,device = "svg",height = 7,width = 8)

# UMAP visualization
p <- DimPlot(
  seurat_sampled,
  reduction = "umap_harmony",
  group.by = "has_tcr",
  cols = c("Has TCR" = "#E41A1C", "No TCR" = "#D3D3D3"),
  pt.size = 0.5,
  order = c("Has TCR", "No TCR")
) +
  ggtitle("TCR Distribution (20k Subsample)") +
  theme(plot.title = element_text(hjust = 0.5))
p

# Save figure
ggsave("TCR.svg",plot = p,device = "svg",height = 7,width = 8)


###########################################################
# Related to Figure 1B
###########################################################
# Load packages
library(dplyr)
library(ggplot2)

# Subset MAIT cells
mait <- subset(all, TCR_Subtype == "MAIT")

# Count TCR gene usage
mait_data <- list(
  v_gene_a = table(mait$v_gene_a),
  j_gene_a = table(mait$j_gene_a),
  v_gene_b = table(mait$v_gene_b),
  j_gene_b = table(mait$j_gene_b)
)

# Define category order
category_order <- c("v_gene_a","j_gene_a","v_gene_b","j_gene_b")

# Convert to data frame
df_mait <- bind_rows(
  lapply(names(mait_data), function(cat){
    data.frame(
      Gene = names(mait_data[[cat]]),
      Count = as.numeric(mait_data[[cat]]),
      Category = cat
    )
  })
)

df_mait$Category <- factor(df_mait$Category, levels = category_order)

# Calculate proportions
df_mait <- df_mait %>%
  group_by(Category) %>%
  mutate(value = Count / sum(Count)) %>%
  ungroup() %>%
  arrange(Category, desc(value))

# Create ID for polar plot
df_mait$id <- seq_len(nrow(df_mait))

# Label angle adjustment
angle <- 90 - 360 * (df_mait$id - 0.5) / nrow(df_mait)
df_mait$hjust <- ifelse(angle < -90, 1, 0)
df_mait$angle <- ifelse(angle < -90, angle + 180, angle)

# Polar bar plot
p <- ggplot(df_mait, aes(x = factor(id), y = -value, fill = Category)) +
  geom_bar(stat = "identity", alpha = 0.3) +
  scale_fill_manual(values = c("#E41A1C","#377EB8","#4DAF4A","#984EA3")) +
  coord_polar() +
  theme_minimal() +
  geom_text(
    aes(x = id, y = 0.07, label = Gene, hjust = hjust),
    angle = df_mait$angle,
    size = 3.5,
    fontface = "bold"
  )
p

# Save figure
ggsave("MAIT_TCR_usage.svg",plot = p,device = "svg",width = 8,height = 8)


###########################################################
# Related to Figure 1C
###########################################################
# Load packages
library(Seurat)
library(dplyr)
library(ggplot2)

# Identify iNKT cells
cells_to_iNKT <- alltcr %>%filter(v_gene_a == "TRAV10", j_gene_a == "TRAJ18") %>%pull(newcellname)

# Identify MAIT cells
cells_to_MAIT <- alltcr %>%filter(v_gene_a == "TRAV1-2", j_gene_a %in% c("TRAJ33", "TRAJ20", "TRAJ12")) %>%pull(newcellname)

# Annotate TCR subtypes
all$TCR_Subtype <- "Others"
all$TCR_Subtype[all$celltype_major %in% c("NKT", "CD8 T") &all$newcellname %in% alltcr$newcellname] <- "conventional CD8T"
all$TCR_Subtype[all$newcellname %in% cells_to_iNKT] <- "iNKT"
all$TCR_Subtype[all$newcellname %in% cells_to_MAIT] <- "MAIT"

# Set factor order
all$TCR_Subtype <- factor(all$TCR_Subtype,levels = c("Others", "conventional CD8T", "MAIT", "iNKT"))

# Subsample cells for visualization
set.seed(42)
cells_to_plot <- sample(colnames(all), size = min(20000, ncol(all)))
all_sub <- subset(all, cells = cells_to_plot)

# Define colors
my_colors <- c("conventional CD8T" = "#e6ab02","MAIT" = "#984ea3","iNKT" = "#7FBC41","Others" = "#D3D3D3")

# UMAP visualization
p <- DimPlot(
  all_sub,
  reduction = "umap_harmony",
  group.by = "TCR_Subtype",
  cols = my_colors,
  pt.size = 0.4,
  order = TRUE,
  raster = FALSE
) +
  ggtitle("TCR Subtype Distribution (Sampled Cells)") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank()
  )
p

# Save figure
ggsave("TCR_UMAP.svg",plot = p,device = "svg",height = 7,width = 8)


# Set tissue order
all$tissue <- factor(
  all$tissue,
  levels = c("lymph node", "PBMC", "primary normal", "primary tumor", "metastasis normal", "metastasis tumor")
)

# Define colors
use_colors <- c("metastasis tumor" = "#d26763","metastasis normal" = "#2264a1","lymph node" = "lightgrey",
                "PBMC" = "lightgrey","primary normal" = "lightgrey","primary tumor" = "lightgrey")

# Subsample cells for visualization
set.seed(123)
cells_to_plot <- sample(colnames(all), size = min(30000, ncol(all)))
immune_subset <- subset(all, cells = cells_to_plot)

# UMAP visualization
p <- DimPlot(
  immune_subset,
  reduction = "umap_harmony",
  group.by = "tissue",
  cols = use_colors,
  order = TRUE,
  raster = FALSE
)
p

# Save figure
ggsave("tissue_UMAP.svg",plot = p,device = "svg",height = 7,width = 8)



###########################################################
# Related to Figure 1D
###########################################################
# Load packages
library(Seurat)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(patchwork)

# Keep cells with TCR
cells_TCR <- subset(all, has_tcr == "Has TCR")
saveRDS(cells_TCR, "cells_TCR.rds")

# Define TCR types
cells_TCR$TCRtype <- NA
cells_TCR$TCRtype[cells_TCR$TCR_Subtype %in% c("iNKT","MAIT")] <- "ILTC"
cells_TCR$TCRtype[cells_TCR$TCR_Subtype == "conventional CD8T"] <- "conventional CD8T"

# Subset target cells
test <- subset(cells_TCR, TCRtype %in% c("ILTC","conventional CD8T"))
test <- subset(test, tissue %in% c("metastasis normal","metastasis tumor"))

# Create grouping variable
test$celltype_tissue <- paste(test$tissue, test$TCRtype)

test$celltype_tissue <- factor(
  test$celltype_tissue,
  levels = c(
    "metastasis normal ILTC",
    "metastasis tumor ILTC",
    "metastasis normal conventional CD8T",
    "metastasis tumor conventional CD8T"
  )
)

# Define comparisons
my_comparisons <- list(
  c("metastasis normal ILTC","metastasis tumor ILTC"),
  c("metastasis normal conventional CD8T","metastasis tumor conventional CD8T")
)

# Genes to plot
features_to_plot <- c("TIGIT","CTLA4","PDCD1","TOX","LAG3")

# Generate violin plots
plot_list <- VlnPlot(
  test,
  features = features_to_plot,
  group.by = "celltype_tissue",
  pt.size = 0,
  combine = FALSE
)

# Add statistics and format
for(i in seq_along(plot_list)){
  
  plot_list[[i]] <- plot_list[[i]] +
    stat_compare_means(
      comparisons = my_comparisons,
      method = "wilcox.test",
      label = "p.signif",
      step.increase = 0.12
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.05,0.4))) +
    NoLegend() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.title.x = element_blank()
    )
}

# Combine plots
p_final <- wrap_plots(plot_list, ncol = 3)
p_final

# Save figure
ggsave("Exhaustion_markers.svg",plot = p_final,device = "svg",width = 10,height = 10)



###########################################################
# Related to Figure 1E
###########################################################
# Load packages
library(Seurat)
library(dplyr)
library(ggplot2)
library(ggridges)
library(readxl)
all <- readRDS("./")

# Load gene set
wlhgeneset <- read_excel("/wlhgeneset.xlsx")

# Calculate module scores
for(i in colnames(wlhgeneset)){
  all <- AddModuleScore(
    all,
    features = list(wlhgeneset[[i]]),
    ctrl = 100,
    name = i
  )
}

# Keep metastasis tissues
all <- subset(all, tissue %in% c("metastasis normal","metastasis tumor"))

# Subset cell types
MAIT <- subset(all, TCR_Subtype == "MAIT")
iNKT <- subset(all, TCR_Subtype == "iNKT")
CD8  <- subset(all, TCR_Subtype == "conventional CD8T")

# Function: ridge + box plot
plot_overlapped_ridge_and_box <- function(seurat_obj, score_column, group_column = "tissue"){
  
  df <- seurat_obj@meta.data
  df$score <- df[[score_column]]
  df$group <- factor(df[[group_column]])
  
  df$y_pos <- 0.6
  df$box_x <- df$score
  df$box_y <- ifelse(df$group == levels(df$group)[1], 0.4, 0.2)
  
  # Wilcoxon test
  wilcox_test <- wilcox.test(score ~ group, data = df)
  p_value <- signif(wilcox_test$p.value, 3)
  
  p <- ggplot(df) +
    geom_density_ridges(
      aes(x = score, y = y_pos, fill = group),
      alpha = 0.8,
      scale = 0.4,
      rel_min_height = 0.01,
      color = NA
    ) +
    geom_boxplot(
      aes(x = box_x, y = box_y, color = group),
      fill = NA,
      width = 0.1,
      outlier.shape = NA,
      size = 0.6
    ) +
    annotate(
      "text",
      x = median(df$score, na.rm = TRUE),
      y = 1.1,
      label = paste0("p = ", p_value),
      size = 5
    ) +
    scale_fill_manual(values = c("#00AFBB","#D9534F")) +
    scale_color_manual(values = c("#00AFBB","#D9534F")) +
    scale_y_continuous(breaks = NULL, limits = c(0,2)) +
    coord_cartesian(ylim = c(0,2)) +
    labs(
      x = score_column,
      y = NULL,
      title = paste(score_column,"Overlap Ridge + Box")
    ) +
    theme_classic() +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      legend.position = "right"
    )
  
  return(p)
}

# Plot example
p <- plot_overlapped_ridge_and_box(iNKT, "Naive1", group_column = "tissue")
p

# Save figure
ggsave("iNKT_Naive1_score.svg",plot = p,device = "svg",width = 7,height = 5)



###########################################################
# Related to Figure 1F
###########################################################
# Load packages
library(Seurat)
library(dplyr)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(cowplot)

# Keep metastasis tissues
all <- subset(all, tissue %in% c("metastasis normal","metastasis tumor"))

# Subset cell types
ILTC <- subset(all, TCR_Subtype %in% c("MAIT","iNKT"))
CD8  <- subset(all, TCR_Subtype == "conventional CD8T")

# Define comparison cells
cells_tumor  <- rownames(subset(CD8@meta.data, tissue == "metastasis tumor"))
cells_normal <- rownames(subset(CD8@meta.data, tissue == "metastasis normal"))

# Differential expression analysis
all_markers <- FindMarkers(
  CD8,
  cells.1 = cells_tumor,
  cells.2 = cells_normal,
  test.use = "wilcox",
  min.pct = 0.1,
  logfc.threshold = 0.25
)

all_markers$gene <- rownames(all_markers)

# -------------------------------
# GO enrichment function
# -------------------------------

GO_enrichment <- function(interest_gene, universe_gene){
  
  gene_entrez <- bitr(
    interest_gene,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )$ENTREZID
  
  universe_entrez <- bitr(
    universe_gene,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )$ENTREZID
  
  go_res <- enrichGO(
    gene = gene_entrez,
    universe = universe_entrez,
    OrgDb = org.Hs.eg.db,
    ont = "BP"
  )
  
  go_res_simplify <- simplify(go_res)
  
  return(list(
    go = go_res,
    go_simple = go_res_simplify
  ))
}

# Up / Down genes
gene_up   <- all_markers %>% filter(p_val_adj < 0.05, avg_log2FC > 0.25)
gene_down <- all_markers %>% filter(p_val_adj < 0.05, avg_log2FC < -0.25)

# GO analysis
GO_up   <- GO_enrichment(rownames(gene_up), rownames(CD8))
GO_down <- GO_enrichment(rownames(gene_down), rownames(CD8))

# -------------------------------
# Process GO results
# -------------------------------

process_GO <- function(go_object, label){
  
  go_object$go_simple@result %>%
    head(10) %>%
    mutate(
      annotation = label,
      log10q = -log10(qvalue)
    )
}

GO_result <- bind_rows(
  process_GO(GO_up, "GO_UP"),
  process_GO(GO_down, "GO_DOWN")
)

GO_result$log10q <- ifelse(
  GO_result$annotation == "GO_DOWN",
  -GO_result$log10q,
  GO_result$log10q
)

GO_result$label_hjust <- ifelse(GO_result$log10q > 0, 1, 0)

# -------------------------------
# Plot GO barplot
# -------------------------------

p <- ggplot(GO_result) +
  geom_bar(
    aes(x = reorder(Description, log10q),
        y = log10q,
        fill = annotation),
    stat = "identity",
    color = "white"
  ) +
  geom_text(
    aes(
      x = reorder(Description, log10q),
      y = 0,
      label = Description,
      hjust = label_hjust
    ),
    size = 2.5
  ) +
  scale_fill_manual(
    values = c(
      "GO_UP" = "#d26763",
      "GO_DOWN" = "#2264a1"
    )
  ) +
  coord_flip() +
  cowplot::theme_cowplot() +
  theme(
    axis.text.x = element_text(size = 7),
    text = element_text(size = 7),
    axis.line = element_line(size = 0.3),
    axis.ticks = element_line(size = 0.3),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    panel.border = element_blank(),
    legend.position = "none"
  ) +
  labs(x = "", y = "") +
  ylim(-10, 10)

p

# Save figure
ggsave("CD8_GO_metastasis.svg",plot = p,device = "svg",width = 7,height = 6)











