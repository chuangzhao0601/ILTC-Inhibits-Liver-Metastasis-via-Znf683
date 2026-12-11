#!/usr/bin/env bash
# Process one CUT&Tag sample, then merge group replicates and generate bigWig.
set -euo pipefail

# Input
R1=$1
R2=$2
sample=$3
bt2index=$4
blacklist=$5
adapter=$6
TRIM_JAR=$7
PICARD_JAR=$8
mark=$9
outdir=${10}
group=${11}
group_outdir=${12}
shift 12

# Threads
trim_threads=8
align_threads=16
threads=8
merge_threads=32
bw_threads=60

# Output directories
trim_dir=$outdir/01_trimmomatic
align_dir=$outdir/02_bowtie2
dedup_dir=$outdir/03_rmDup
mito_dir=$outdir/04_rmChrM
clean_dir=$outdir/05_clean
peak_dir=$outdir/06_macs2
merge_dir=$group_outdir/07_merge
bw_dir=$group_outdir/08_bw

mkdir -p "$trim_dir" "$align_dir" "$dedup_dir" "$mito_dir" \
    "$clean_dir" "$peak_dir" "$merge_dir" "$bw_dir"

# 1. Adapter trimming and quality filtering
clean_R1=$trim_dir/${sample}_clean_1.fastq.gz
clean_R2=$trim_dir/${sample}_clean_2.fastq.gz
unpaired_R1=$trim_dir/${sample}_unpaired_1.fastq.gz
unpaired_R2=$trim_dir/${sample}_unpaired_2.fastq.gz

java -Xmx20G -jar "$TRIM_JAR" PE -threads "$trim_threads" -phred33 \
    "$R1" "$R2" "$clean_R1" "$unpaired_R1" "$clean_R2" "$unpaired_R2" \
    "ILLUMINACLIP:${adapter}:2:30:10" SLIDINGWINDOW:5:20 MINLEN:36

# 2. Bowtie2 alignment
sam=$align_dir/${sample}.sam
bam=$align_dir/${sample}_q30_sort.bam

bowtie2 -p "$align_threads" --local --very-sensitive --no-mixed --no-discordant \
    --phred33 -I 10 -X 700 -x "$bt2index" -1 "$clean_R1" -2 "$clean_R2" \
    -S "$sam" > "$align_dir/${sample}.bowtie2.log" 2>&1

# 3. MAPQ filtering
samtools view -@ "$threads" -b -q 30 "$sam" \
    | samtools sort -@ "$threads" -o "$bam" -

samtools index "$bam"

# 4. Duplicate removal
dedup_bam=$dedup_dir/${sample}_rmDup.bam

java -jar "$PICARD_JAR" MarkDuplicates INPUT="$bam" OUTPUT="$dedup_bam" \
    REMOVE_DUPLICATES=true METRICS_FILE="$dedup_dir/${sample}_rmDup.metrics.txt"

samtools index "$dedup_bam"

# 5. Mitochondrial read removal
mito_bam=$mito_dir/${sample}_rmDup_rmChrM.bam

samtools view -h "$dedup_bam" \
    | awk 'BEGIN {FS="\t"} /^@/ {print; next} $3!="chrM" && $3!="MT" {print}' \
    | samtools view -@ "$threads" -b -o "$mito_bam" -

samtools index "$mito_bam"

# 6. Blacklist read filtering
clean_bam=$clean_dir/${sample}_clean.bam

bedtools intersect -v -abam "$mito_bam" -b "$blacklist" > "$clean_bam"
samtools index "$clean_bam"

# 7. Peak calling
case "$mark" in
    K4me3|H3K4me3|K27ac|H3K27ac)
        macs2 callpeak -t "$clean_bam" -f BAMPE -g mm --keep-dup all \
            -q 0.01 -n "$sample" --outdir "$peak_dir" -B --SPMR \
            2> "$peak_dir/${sample}.macs2.log"
        ;;
    K27me3|H3K27me3)
        macs2 callpeak -t "$clean_bam" -f BAMPE -g mm --keep-dup all \
            --broad --broad-cutoff 0.1 --nolambda \
            -n "$sample" --outdir "$peak_dir" -B --SPMR \
            2> "$peak_dir/${sample}.macs2.log"
        ;;
esac

# 8. Merge clean BAM files from the same group
merged_bam=$merge_dir/${group}.final.bam

samtools merge -@ "$merge_threads" -o "$merged_bam" "$@"
samtools index -@ "$merge_threads" "$merged_bam"

# 9. CPM-normalized bigWig
bamCoverage -p "$bw_threads" --normalizeUsing CPM --binSize 1 \
    --blackListFileName "$blacklist" -b "$merged_bam" \
    -o "$bw_dir/${group}.bw"
