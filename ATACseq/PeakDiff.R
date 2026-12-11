library(DESeq2)
library(SummarizedExperiment)
library(GenomicRanges)
library(rtracklayer)
library(ChIPseeker)
library(ChIPpeakAnno)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)
library(org.Mm.eg.db)

# 1. Paths and input
out_dir <- "/hwdata/home/zcshixi7/project/ILTC/ILATAC/reanalyze"
de_dir <- file.path(out_dir, "enrichment")
overlap_dir <- file.path(out_dir, "overlap")

dir.create(de_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(overlap_dir, recursive = TRUE, showWarnings = FALSE)

myCounts <- readRDS(file.path(out_dir, "PeakCounts.rds"))

# 2. Differential analysis function
run_deseq <- function(se, sample_ids, labels, reference, variable, filename) {
  se <- se[, sample_ids]
  colData(se)[[variable]] <- factor(labels, levels = reference)
  
  dds <- DESeqDataSet(se, design = reformulate(variable))
  dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- DESeq(dds)
  
  saveRDS(dds, file.path(de_dir, filename))
  dds
}

# IL vs CTRL: positive log2FC means higher accessibility in IL
dds1 <- run_deseq(
  myCounts,
  sample_ids = c("ATAC_CTRL2", "ATAC_CTRL3", "ATAC_IL1", "ATAC_IL2", "ATAC_IL3"),
  labels = c(rep("CTRL", 2), rep("IL", 3)),
  reference = c("CTRL", "IL"), variable = "condition", filename = "IL2CTRL.rds"
)

# Het vs KO within IL: positive log2FC means higher accessibility in Het
dds2 <- run_deseq(
  myCounts,
  sample_ids = c("IL_Het1", "IL_Het2", "IL_Het3", "IL_KO1", "IL_KO2", "IL_KO3"),
  labels = c(rep("Het", 3), rep("KO", 3)),
  reference = c("KO", "Het"), variable = "genotype", filename = "IL_Het2KO.rds"
)

# Het vs KO within CTRL: positive log2FC means higher accessibility in Het
dds3 <- run_deseq(
  myCounts,
  sample_ids = c("CTRL_Het4", "CTRL_Het5", "CTRL_Het6", "CTRL_KO4", "CTRL_KO5", "CTRL_KO6"),
  labels = c(rep("Het", 3), rep("KO", 3)),
  reference = c("KO", "Het"), variable = "genotype", filename = "CTRL_Het2KO.rds"
)

# IL vs CTRL within Het: positive log2FC means higher accessibility in IL
dds4 <- run_deseq(
  myCounts,
  sample_ids = c("CTRL_Het4", "CTRL_Het5", "CTRL_Het6", "IL_Het1", "IL_Het2", "IL_Het3"),
  labels = c(rep("CTRL", 3), rep("IL", 3)),
  reference = c("CTRL", "IL"), variable = "condition", filename = "IL2CTRL_no.rds"
)

# 3. Extract results with explicit comparison directions
res_IL_CTRL <- results(dds1, contrast = c("condition", "IL", "CTRL"), format = "GRanges")
res_IL_Het_KO <- results(dds2, contrast = c("genotype", "Het", "KO"), format = "GRanges")
res_CTRL_Het_KO <- results(dds3, contrast = c("genotype", "Het", "KO"), format = "GRanges")
res_Het_IL_CTRL <- results(dds4, contrast = c("condition", "IL", "CTRL"), format = "GRanges")

# 4. Classify differential peaks
lfc_cutoff <- 0.5
padj_cutoff <- 0.05

split_peaks <- function(res) {
  tested <- !is.na(res$padj) & !is.na(res$log2FoldChange)
  significant <- tested & res$padj < padj_cutoff & abs(res$log2FoldChange) > lfc_cutoff
  
  list(
    up = res[significant & res$log2FoldChange > 0],
    down = res[significant & res$log2FoldChange < 0],
    NS = res[tested & !significant]
  )
}

peaks_IL_CTRL <- split_peaks(res_IL_CTRL)
peaks_IL_Het_KO <- split_peaks(res_IL_Het_KO)
peaks_CTRL_Het_KO <- split_peaks(res_CTRL_Het_KO)
peaks_Het_IL_CTRL <- split_peaks(res_Het_IL_CTRL)

up_IL <- peaks_IL_CTRL$up
up_CTRL <- peaks_IL_CTRL$down

up_IL_Het <- peaks_IL_Het_KO$up
up_IL_KO <- peaks_IL_Het_KO$down

up_CTRL_Het <- peaks_CTRL_Het_KO$up
up_CTRL_KO <- peaks_CTRL_Het_KO$down

# 5. Intersections of differential peak regions
IL_induce <- GenomicRanges::intersect(up_IL, up_IL_Het)
IL_suppress <- GenomicRanges::intersect(up_CTRL, up_IL_KO)
up_Het <- GenomicRanges::intersect(up_CTRL_Het, up_IL_Het)
up_KO <- GenomicRanges::intersect(up_CTRL_KO, up_IL_KO)

overlap_counts <- data.frame(
  Peak_set = c("IL_induce", "IL_suppress", "up_Het", "up_KO"),
  Number_of_regions = c(length(IL_induce), length(IL_suppress), length(up_Het), length(up_KO))
)

print(overlap_counts)

export(IL_induce, file.path(overlap_dir, "IL_induce.bed"), format = "BED")
export(IL_suppress, file.path(overlap_dir, "IL_suppress.bed"), format = "BED")
export(up_Het, file.path(overlap_dir, "up_Het.bed"), format = "BED")
export(up_KO, file.path(overlap_dir, "up_KO.bed"), format = "BED")

write.csv(overlap_counts, file.path(overlap_dir, "overlap_counts.csv"), row.names = FALSE)

# 6. Save differential results
saveRDS(
  list(IL_CTRL = res_IL_CTRL, IL_Het_KO = res_IL_Het_KO,
       CTRL_Het_KO = res_CTRL_Het_KO, Het_IL_CTRL = res_Het_IL_CTRL),
  file.path(de_dir, "DifferentialPeakResults.rds")
)

# 7. Peak annotation
# Change peaks_to_annotate and result_name to analyze another peak set
peaks_to_annotate <- up_CTRL_KO
result_name <- "up_CTRL_KO"

peakAnno <- annotatePeak(
  peaks_to_annotate, tssRegion = c(-3000, 3000),
  TxDb = TxDb.Mmusculus.UCSC.mm10.knownGene, annoDb = "org.Mm.eg.db"
)

peak_df <- as.data.frame(peakAnno)
genes <- unique(na.omit(peak_df$ENSEMBL))

saveRDS(peakAnno, file.path(overlap_dir, paste0(result_name, "_annotation.rds")))
write.csv(peak_df, file.path(overlap_dir, paste0(result_name, "_annotation.csv")), row.names = FALSE)
writeLines(genes, file.path(overlap_dir, paste0(result_name, "_ensembl_genes.txt")))

# 8. GO enrichment
resGO <- ChIPpeakAnno::getEnrichedGO(
  genes, orgAnn = "org.Mm.eg.db",
  maxP = 0.01, minGOterm = 10, multiAdjMethod = NULL
)

saveRDS(resGO, file.path(overlap_dir, paste0(result_name, "_GO.rds")))




