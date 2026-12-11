#!/usr/bin/env bash
# Plot ATAC-seq signals around the centers of differential peak regions.
set -euo pipefail

# Input
bed_dir=$1
bw_dir=$2
outdir=$3
threads=20

mkdir -p "$outdir"

# 1. Compute signal matrix within ±3 kb of region centers
computeMatrix reference-point \
    -R "$bed_dir/IL_induce.bed" "$bed_dir/IL_suppress.bed" \
    -S "$bw_dir/IL.bw" "$bw_dir/CTRL.bw" "$bw_dir/IL_Het.bw" "$bw_dir/IL_KO.bw" \
    --referencePoint center -b 3000 -a 3000 --binSize 10 \
    --samplesLabel IL CTRL IL_Het IL_KO -p "$threads" \
    -o "$outdir/matrix_diff.gz"

# 2. Signal heatmap
plotHeatmap -m "$outdir/matrix_diff.gz" \
    --regionsLabel IL_induce IL_suppress --samplesLabel IL CTRL IL_Het IL_KO \
    --colorList "white,#9ECAE1,#3182BD,#08519C" \
    --heatmapHeight 18 --heatmapWidth 6 --dpi 600 \
    -o "$outdir/diffPeaks.pdf"

# 3. Mean signal profiles for each region group
plotProfile -m "$outdir/matrix_diff.gz" \
    --regionsLabel IL_induce IL_suppress --samplesLabel IL CTRL IL_Het IL_KO \
    --colors "#FDAE61" "#B3DE69" "#d9543d" "#2171B5" \
    --plotWidth 9 --plotHeight 10 --perGroup --legendLocation upper-right \
    -o "$outdir/profile.svg"








