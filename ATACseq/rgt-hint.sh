#!/usr/bin/env bash
# RGT-HINT footprinting analysis: CTRL_Het vs CTRL_KO.
set -euo pipefail

# Input
bam_dir=$1
peak_dir=$2
outdir=$3
threads=32

# Output directories
merge_dir=$outdir/01_merge
region_dir=$outdir/02_peaks
footprint_dir=$outdir/03_footprint
motif_dir=$outdir/04_motifanalysis
diff_dir=$outdir/05_differential
log_dir=$outdir/logs

mkdir -p "$merge_dir" "$region_dir" "$footprint_dir" \
    "$motif_dir" "$diff_dir" "$log_dir"

# 1. Merge CTRL_Het replicates
het_bam=$merge_dir/CTRL_Het.final.bam

samtools merge -@ "$threads" -u - \
    "$bam_dir/Het4.dedup.bam" "$bam_dir/Het5.dedup.bam" "$bam_dir/Het6.dedup.bam" \
    | samtools sort -@ "$threads" -o "$het_bam" -

samtools index -@ "$threads" "$het_bam"

# 2. Merge CTRL_KO replicates
ko_bam=$merge_dir/CTRL_KO.final.bam

samtools merge -@ "$threads" -u - \
    "$bam_dir/KO4.dedup.bam" "$bam_dir/KO5.dedup.bam" "$bam_dir/KO6.dedup.bam" \
    | samtools sort -@ "$threads" -o "$ko_bam" -

samtools index -@ "$threads" "$ko_bam"

# 3. Merge CTRL_Het peaks
cat "$peak_dir/Het4/Het4_peaks.final.narrowPeak" \
    "$peak_dir/Het5/Het5_peaks.final.narrowPeak" \
    "$peak_dir/Het6/Het6_peaks.final.narrowPeak" \
    > "$region_dir/CTRL_Het_combined_peaks.narrowPeak"

bedtools sort -i "$region_dir/CTRL_Het_combined_peaks.narrowPeak" \
    | bedtools merge -i - > "$region_dir/CTRL_Het_merged_peaks.bed"

# 4. Merge CTRL_KO peaks
cat "$peak_dir/KO4/KO4_peaks.final.narrowPeak" \
    "$peak_dir/KO5/KO5_peaks.final.narrowPeak" \
    "$peak_dir/KO6/KO6_peaks.final.narrowPeak" \
    > "$region_dir/CTRL_KO_combined_peaks.narrowPeak"

bedtools sort -i "$region_dir/CTRL_KO_combined_peaks.narrowPeak" \
    | bedtools merge -i - > "$region_dir/CTRL_KO_merged_peaks.bed"

# 5. Footprint identification: CTRL_Het
rgt-hint footprinting --atac-seq --paired-end --organism=mm10 \
    --output-location="$footprint_dir" --output-prefix=CTRL_Het \
    "$het_bam" "$region_dir/CTRL_Het_merged_peaks.bed" \
    > "$log_dir/CTRL_Het_footprinting.log" 2>&1

# 6. Footprint identification: CTRL_KO
rgt-hint footprinting --atac-seq --paired-end --organism=mm10 \
    --output-location="$footprint_dir" --output-prefix=CTRL_KO \
    "$ko_bam" "$region_dir/CTRL_KO_merged_peaks.bed" \
    > "$log_dir/CTRL_KO_footprinting.log" 2>&1

# 7. Match motifs within footprints
rgt-motifanalysis matching --organism=mm10 \
    --input-files "$footprint_dir/CTRL_Het.bed" "$footprint_dir/CTRL_KO.bed" \
    --output-location "$motif_dir" \
    > "$log_dir/motif_matching.log" 2>&1

# 8. Differential transcription-factor footprint analysis
rgt-hint differential --organism=mm10 --bc --nc "$threads" \
    --mpbs-files="$motif_dir/CTRL_Het_mpbs.bed,$motif_dir/CTRL_KO_mpbs.bed" \
    --reads-files="$het_bam,$ko_bam" --conditions=CTRL_Het,CTRL_KO \
    --output-location="$diff_dir" \
    > "$log_dir/differential.log" 2>&1




