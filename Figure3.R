###########################################################
# Related to Figure 3A
###########################################################
# Load packages
library(Seurat)
library(ggplot2)

# Load Seurat object
ILTC <- readRDS("/hwdata/home/zcshixi7/project/ILTC/mouse/cycle/test3/ILTC.rds")

# Annotate tissue type
ILTC$tissue <- NA
ILTC$tissue[ILTC$sample %in% c("A0301","A0302","normal")] <- "Normal"
ILTC$tissue[ILTC$sample == "HCC"] <- "HCC"
ILTC$tissue[ILTC$sample %in% c("A0303","A0304")] <- "lvMet"

# Set factor order
ILTC$tissue <- factor(ILTC$tissue,levels = c("Normal","HCC","lvMet"))

# Define colors
use_colors <- c(Normal = "#2264a1",HCC    = "#FFC0CB",lvMet  = "#d26763")

# UMAP plot
p <- DimPlot(
  ILTC,
  reduction = "umap",
  group.by = "tissue",
  cols = use_colors,
  order = TRUE
)
p

# Save figure
ggsave("mouse_ILTC.svg",plot = p,device = "svg",width = 8,height = 7)

###########################################################
# Related to Figure 3B
###########################################################
# Load packages
library(Seurat)
library(scCustomize)
library(patchwork)
library(ggplot2)

# Define color palette
feature_colors <- colorRampPalette(c("#cacaca", "#fee090", "#d73027"))(10)

# Function: FeaturePlot
plot_feature_markers <- function(seurat_obj, genes, pt_size = 0.5, ncol = 2){
  
  plots <- lapply(genes, function(gene){
    
    FeaturePlot_scCustom(
      seurat_object = seurat_obj,
      features = gene,
      reduction = "umap",
      pt.size = pt_size,
      colors_use = feature_colors
    ) +
      NoAxes() +
      theme(
        panel.border = element_rect(
          fill = NA,
          color = "black",
          size = 1.5,
          linetype = "solid"
        )
      )
    
  })
  
  wrap_plots(plots, ncol = ncol)
}

# ----------------------------------------------------------------------
# Lineage Markers
# ----------------------------------------------------------------------
genes_1 <- c("Klrb1c","Cd3e")

p1 <- plot_feature_markers(
  ILTC,
  genes = genes_1,
  pt_size = 0.5,
  ncol = 2
)
p1

ggsave("Lineage_marker.svg",plot = p1,device = "svg",width = 12,height = 6)

# ----------------------------------------------------------------------
# Naive/Differentiate Markers
# ----------------------------------------------------------------------
genes_2 <- c("Sell","Emb","Tcf7","Zfp683","Cxcr6","Id2")

p2 <- plot_feature_markers(
  ILTC,
  genes = genes_2,
  pt_size = 0.1,
  ncol = 3
)
p2

ggsave("Naive_Differentiate_markers.svg",plot = p2,device = "svg",width = 11,height = 7)


###########################################################
# Related to Figure 3D
###########################################################
# Load packages
library(Seurat)
library(ggplot2)
library(readxl)

# Load Seurat object
ILTC <- readRDS("/hwdata/home/zcshixi7/project/ILTC/mouse/cycle/test3/ILTC.rds")

# Load gene sets
genes_map <- readRDS("/hwdata/home/zcshixi7/reference/geneset/wlh_human_mouse_genes_map.rds")
wlhgeneset <- read_excel("/hwdata/home/zcshixi7/project/ILTC/pancancer/scanpy/harmony/test2/wlhgeneset.xlsx")

# Convert human gene → mouse gene
convertHumanGeneList_local <- function(x){
  converted <- genes_map[genes_map$HGNC.symbol %in% x, "MGI.symbol"]
  converted <- unique(converted[!is.na(converted)])
  return(converted)
}

# Calculate module scores
for(i in colnames(wlhgeneset)){
  
  gene_set_mouse <- convertHumanGeneList_local(wlhgeneset[[i]])
  
  ILTC <- AddModuleScore(
    ILTC,
    features = list(gene_set_mouse),
    ctrl = 100,
    name = i
  )
}

# Custom FeaturePlot
FeaturePlot_custom <- function(seurat_obj, features, pt.size = 0.01, reduction = "umap"){
  
  p <- FeaturePlot(
    seurat_obj,
    features = features,
    pt.size = pt.size,
    order = TRUE,
    reduction = reduction,
    min.cutoff = NA,
    max.cutoff = NA
  )
  
  p & 
    scale_color_gradientn(
      colours = colorRampPalette(
        c("#6BAED6","white","#D73027","#D73027")
      )(50),
      limits = range(seurat_obj[[features]][,1], na.rm = TRUE),
      name = features
    )
}

# Plot module score
gene <- "Naive1"

p <- FeaturePlot_custom(
  ILTC,
  features = gene,
  pt.size = 0.01
)

p <- p &
  NoAxes() &
  theme(panel.border = element_rect(fill = NA, color = "black", size = 1.5))

p

# Save figure
ggsave("Naive1.svg",plot = p,device = "svg",width = 8,height = 7)

# Load packages
library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)

# Annotate tissue type
ILTC$tissue <- NA
ILTC$tissue[ILTC$sample == "normal"] <- "HCC_Normal"
ILTC$tissue[ILTC$sample %in% c("A0301","A0302")] <- "lvMet_Normal"
ILTC$tissue[ILTC$sample == "HCC"] <- "HCC"
ILTC$tissue[ILTC$sample %in% c("A0303","A0304")] <- "lvMet"

# Prepare plotting dataframe
plot_df <- ILTC@meta.data %>%
  filter(!is.na(tissue)) %>%
  mutate(
    tissue = factor(
      tissue,
      levels = c("lvMet_Normal","lvMet","HCC_Normal","HCC")
    )
  )

# Define comparisons
comparisons <- list(
  c("HCC_Normal","HCC"),
  c("lvMet_Normal","lvMet")
)
# Plot violin + boxplot
p <- ggplot(plot_df, aes(x = tissue, y = Naive1, color = tissue)) +
  geom_violin(fill = NA, trim = TRUE, width = 0.8, size = 1) +
  geom_boxplot(width = 0.15, fill = NA, outlier.shape = NA, size = 0.7) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 2.5, color = "black") +
  stat_compare_means(comparisons = comparisons, method = "wilcox.test", label = "p.format", size = 4) +
  scale_color_manual(values = c("#78A2CC","#D9534F","#A1D99B","#F0AD4E")) +
  coord_cartesian(ylim = c(-0.8, 2)) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "none") +
  labs(title = "Comparison of Naive1 Scores", x = NULL, y = "Naive1 Score")

p

# Save figure
ggsave("boxplot.svg", plot = p, device = "svg", width = 6, height = 7)



