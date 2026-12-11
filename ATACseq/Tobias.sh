#!/usr/bin/env bash
# TOBIAS footprinting analysis: IL_Het vs IL_KO.
set -euo pipefail

# Input
bam_dir=$1
genome=$2
peaks=$3
motifs=$4
outdir=$5

# Threads
merge_threads=32
correct_threads=32
score_threads=16
bindetect_threads=64

# Output directories
merge_dir=$outdir/01_merge
correct_dir=$outdir/02_ATACorrect
score_dir=$outdir/03_ScoreBigwig
bindetect_dir=$outdir/04_BINDetect
region_dir=$outdir/regions
log_dir=$outdir/logs

mkdir -p "$merge_dir" "$correct_dir" "$score_dir" \
    "$bindetect_dir" "$region_dir" "$log_dir"

# 1. Prepare consensus regions
samtools faidx "$genome"

bedtools sort -i "$peaks" -g "${genome}.fai" \
    > "$region_dir/allPeaks.sorted.bed"

bedtools merge -i "$region_dir/allPeaks.sorted.bed" \
    > "$region_dir/allPeaks.merged.bed"

analysis_peaks=$region_dir/allPeaks.merged.bed

# 2. Merge IL_Het replicates
het_bam=$merge_dir/IL_Het.final.bam

samtools merge -@ "$merge_threads" -u - \
    "$bam_dir/IL_Het1.dedup.bam" \
    "$bam_dir/IL_Het2.dedup.bam" \
    "$bam_dir/IL_Het3.dedup.bam" \
    | samtools sort -@ "$merge_threads" -o "$het_bam" -

samtools index -@ "$merge_threads" "$het_bam"

# 3. Merge IL_KO replicates
ko_bam=$merge_dir/IL_KO.final.bam

samtools merge -@ "$merge_threads" -u - \
    "$bam_dir/IL_KO1.dedup.bam" \
    "$bam_dir/IL_KO2.dedup.bam" \
    "$bam_dir/IL_KO3.dedup.bam" \
    | samtools sort -@ "$merge_threads" -o "$ko_bam" -

samtools index -@ "$merge_threads" "$ko_bam"

# 4. Tn5 sequence-bias correction: IL_Het
TOBIAS ATACorrect --bam "$het_bam" --genome "$genome" \
    --peaks "$analysis_peaks" --outdir "$correct_dir" \
    --prefix IL_Het --cores "$correct_threads" \
    > "$log_dir/IL_Het_ATACorrect.log" 2>&1

# 5. Tn5 sequence-bias correction: IL_KO
TOBIAS ATACorrect --bam "$ko_bam" --genome "$genome" \
    --peaks "$analysis_peaks" --outdir "$correct_dir" \
    --prefix IL_KO --cores "$correct_threads" \
    > "$log_dir/IL_KO_ATACorrect.log" 2>&1

# 6. Footprint scoring: IL_Het
TOBIAS ScoreBigwig --signal "$correct_dir/IL_Het_corrected.bw" \
    --regions "$analysis_peaks" --output "$score_dir/IL_Het_footprints.bw" \
    --cores "$score_threads" > "$log_dir/IL_Het_ScoreBigwig.log" 2>&1

bigWigToBedGraph "$score_dir/IL_Het_footprints.bw" \
    "$score_dir/IL_Het_footprints.bedGraph"

# 7. Footprint scoring: IL_KO
TOBIAS ScoreBigwig --signal "$correct_dir/IL_KO_corrected.bw" \
    --regions "$analysis_peaks" --output "$score_dir/IL_KO_footprints.bw" \
    --cores "$score_threads" > "$log_dir/IL_KO_ScoreBigwig.log" 2>&1

bigWigToBedGraph "$score_dir/IL_KO_footprints.bw" \
    "$score_dir/IL_KO_footprints.bedGraph"

# 8. Differential transcription-factor binding analysis
TOBIAS BINDetect \
    --signals "$score_dir/IL_Het_footprints.bw" "$score_dir/IL_KO_footprints.bw" \
    --peaks "$analysis_peaks" --motifs "$motifs" --genome "$genome" \
    --cond_names IL_Het IL_KO --prefix IL_Het_KO \
    --outdir "$bindetect_dir" --cores "$bindetect_threads" \
    > "$log_dir/IL_Het_KO_BINDetect.log" 2>&1



