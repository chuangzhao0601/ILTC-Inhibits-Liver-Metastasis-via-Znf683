library(ChIPpeakAnno)
library(GenomicRanges)
library(GenomicAlignments)
library(Rsamtools)
library(SummarizedExperiment)
library(rtracklayer)

# 1. Paths
project_dir <- "/hwdata/home/zcshixi7/project/ILTC"
out_dir <- file.path(project_dir, "ILATAC/reanalyze")
blacklist_file <- "/hwdata/home/zcshixi7/reference/ATAC/mm10/mm10-blacklist.v2.bed"

main_peak_dir <- file.path(project_dir, "ATAC/data/ATAC/result/09_macs2")
il_peak_dir <- file.path(project_dir, "ILATAC/data/result/09_macs2")
ctrl_peak_dir <- file.path(project_dir, "ILATAC/data_sup/result/09_macs2")

main_bam_dir <- file.path(project_dir, "ATAC/data/ATAC/result/07_shift")
il_bam_dir <- file.path(project_dir, "ILATAC/data/result/07_shift")
ctrl_bam_dir <- file.path(project_dir, "ILATAC/data_sup/result/07_shift")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Sample names and replicate groups
rename_map <- c(
  "Het4" = "CTRL_Het4", "Het5" = "CTRL_Het5", "Het6" = "CTRL_Het6",
  "KO4" = "CTRL_KO4", "KO5" = "CTRL_KO5", "KO6" = "CTRL_KO6"
)

rename_samples <- function(x) {
  idx <- match(x, names(rename_map))
  x[!is.na(idx)] <- unname(rename_map[idx[!is.na(idx)]])
  x
}

sample_groups <- list(
  ATAC_IL = c("ATAC_IL1", "ATAC_IL2", "ATAC_IL3"),
  ATAC_CTRL = c("ATAC_CTRL1", "ATAC_CTRL2", "ATAC_CTRL3"),
  IL_Het = c("IL_Het1", "IL_Het2", "IL_Het3"),
  IL_KO = c("IL_KO1", "IL_KO2", "IL_KO3"),
  CTRL_Het = c("CTRL_Het4", "CTRL_Het5", "CTRL_Het6"),
  CTRL_KO = c("CTRL_KO4", "CTRL_KO5", "CTRL_KO6")
)

# 3. Collect peak files
get_peak_files <- function(path, il_only = FALSE) {
  files <- list.files(path, pattern = "\\.narrowPeak$", recursive = TRUE, full.names = TRUE)
  files <- files[!grepl("\\.final\\.narrowPeak$", files)]
  if (il_only) files <- files[grepl("/IL_", files)]
  files
}

peak_files <- c(
  get_peak_files(main_peak_dir),
  get_peak_files(il_peak_dir, il_only = TRUE),
  get_peak_files(ctrl_peak_dir)
)

peak_samples <- data.frame(
  SampleID = rename_samples(basename(dirname(peak_files))),
  peak = peak_files,
  stringsAsFactors = FALSE
)

stopifnot(nrow(peak_samples) > 0, !anyDuplicated(peak_samples$SampleID))
stopifnot(all(unlist(sample_groups) %in% peak_samples$SampleID))

# 4. Merge peaks and construct presence/absence matrix
sample_peaks <- lapply(peak_samples$peak, ChIPpeakAnno::GetGRanges, simple = TRUE)
names(sample_peaks) <- peak_samples$SampleID

consensus_peaks <- reduce(unlist(GRangesList(sample_peaks), use.names = FALSE))

presence <- do.call(cbind, lapply(sample_peaks, function(x) overlapsAny(consensus_peaks, x)))
colnames(presence) <- peak_samples$SampleID

# 5. Remove blacklist and mitochondrial regions
blacklist <- import(blacklist_file, format = "BED")
keep_regions <- !overlapsAny(consensus_peaks, blacklist) &
  !as.character(seqnames(consensus_peaks)) %in% c("chrM", "MT")

consensus_peaks <- consensus_peaks[keep_regions]
presence <- presence[keep_regions, , drop = FALSE]

# Retain regions detected in at least two replicates in any group
group_support <- do.call(cbind, lapply(sample_groups, function(x) rowSums(presence[, x, drop = FALSE])))
colnames(group_support) <- names(sample_groups)
keep_peaks <- rowSums(group_support >= 2) > 0

nrToCount <- consensus_peaks[keep_peaks]
mcols(nrToCount) <- S4Vectors::DataFrame(presence[keep_peaks, , drop = FALSE])

cat("Retained consensus peaks:", length(nrToCount), "\n")
print(colSums(as.matrix(mcols(nrToCount))))

saveRDS(nrToCount, file.path(out_dir, "UsedPeaks.rds"))
export(nrToCount, file.path(out_dir, "allPeaks.bed"), format = "BED")
write.csv(peak_samples, file.path(out_dir, "peak_samples.csv"), row.names = FALSE)

# 6. Collect BAM files
get_bam_files <- function(path, il_only = FALSE) {
  files <- list.files(path, pattern = "_shift\\.sorted\\.bam$", recursive = TRUE, full.names = TRUE)
  if (il_only) files <- files[grepl("/IL_", files)]
  files
}

bam_files <- c(
  get_bam_files(main_bam_dir),
  get_bam_files(il_bam_dir, il_only = TRUE),
  get_bam_files(ctrl_bam_dir)
)

bam_samples <- data.frame(
  SampleID = rename_samples(sub("_shift\\.sorted\\.bam$", "", basename(bam_files))),
  bam = bam_files,
  stringsAsFactors = FALSE
)

stopifnot(!anyDuplicated(bam_samples$SampleID))
stopifnot(setequal(peak_samples$SampleID, bam_samples$SampleID))

# Match BAM order to peak sample order
bam_samples <- bam_samples[match(peak_samples$SampleID, bam_samples$SampleID), , drop = FALSE]
rownames(bam_samples) <- bam_samples$SampleID

# 7. Count paired-end reads over consensus peaks
bam_list <- BamFileList(bam_samples$bam)
names(bam_list) <- bam_samples$SampleID

myCounts <- summarizeOverlaps(
  features = nrToCount, reads = bam_list,
  mode = "Union", singleEnd = FALSE, ignore.strand = TRUE
)

count_mat <- assay(myCounts, "counts")
colnames(count_mat) <- bam_samples$SampleID

# Add sample information
group_map <- setNames(
  rep(names(sample_groups), lengths(sample_groups)),
  unlist(sample_groups, use.names = FALSE)
)

colData(myCounts)$SampleID <- bam_samples$SampleID
colData(myCounts)$Group <- unname(group_map[bam_samples$SampleID])
colData(myCounts)$bam <- bam_samples$bam

sample_counts <- data.frame(
  SampleID = bam_samples$SampleID,
  Group = colData(myCounts)$Group,
  Counts_in_consensus_peaks = colSums(count_mat)
)

print(sample_counts)

# 8. Save results
saveRDS(myCounts, file.path(out_dir, "PeakCounts.rds"))
saveRDS(count_mat, file.path(out_dir, "PeakCountMatrix.rds"))
write.csv(bam_samples, file.path(out_dir, "bam_samples.csv"), row.names = FALSE)
write.csv(sample_counts, file.path(out_dir, "sample_peak_counts.csv"), row.names = FALSE)
