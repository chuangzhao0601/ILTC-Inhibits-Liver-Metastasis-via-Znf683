#!/usr/bin/env bash
# Process one paired-end mouse ATAC-seq sample.
set -euo pipefail

# Input
R1=$1
R2=$2
sample=$3
bt2index=$4
blacklist=$5
outdir=$6
threads=32

# Output directories
clean_dir=$outdir/01_clean
fastqc_dir=$outdir/02_fastqc
align_dir=$outdir/03_align
filter_dir=$outdir/04_filter
dedup_dir=$outdir/05_dedup
shift_dir=$outdir/06_shift
bw_dir=$outdir/07_bigwig
peak_dir=$outdir/08_peaks

mkdir -p "$clean_dir" "$fastqc_dir" "$align_dir" "$filter_dir" \
    "$dedup_dir" "$shift_dir" "$bw_dir" "$peak_dir"

export TMPDIR="$outdir/tmp"
mkdir -p "$TMPDIR"
ulimit -n 10000

# 1. Raw read quality control
fastqc "$R1" "$R2" -t "$threads" -o "$fastqc_dir"

# 2. Adapter trimming and quality filtering
clean_R1=$clean_dir/${sample}_R1.clean.fastq.gz
clean_R2=$clean_dir/${sample}_R2.clean.fastq.gz

fastp -i "$R1" -I "$R2" -o "$clean_R1" -O "$clean_R2" \
    --detect_adapter_for_pe --thread "$threads" \
    --html "$clean_dir/${sample}.fastp.html" --json "$clean_dir/${sample}.fastp.json"

fastqc "$clean_R1" "$clean_R2" -t "$threads" -o "$fastqc_dir"

# 3. Bowtie2 alignment
bam=$align_dir/${sample}.sorted.bam

bowtie2 -p "$threads" --very-sensitive -X 2000 --no-mixed --no-discordant \
    -x "$bt2index" -1 "$clean_R1" -2 "$clean_R2" \
    2> "$align_dir/${sample}.bowtie2.log" \
    | samtools sort -@ "$threads" -o "$bam" -

samtools index "$bam"

# 4. MAPQ filtering and mitochondrial read removal
filtered_bam=$filter_dir/${sample}.filtered.bam

samtools view -h -f 2 -F 1804 -q 30 "$bam" \
    | awk 'BEGIN {FS="\t"} /^@/ {print; next} $3!="chrM" && $3!="MT" {print}' \
    | samtools sort -@ "$threads" -o "$filtered_bam" -

samtools index "$filtered_bam"

# 5. Duplicate removal
dedup_bam=$dedup_dir/${sample}.dedup.bam

picard MarkDuplicates I="$filtered_bam" O="$dedup_bam" \
    M="$dedup_dir/${sample}.metrics.txt" REMOVE_DUPLICATES=true \
    ASSUME_SORTED=true VALIDATION_STRINGENCY=LENIENT

samtools index "$dedup_bam"

# 6. MAPQ filtering and alignment statistics before shifting
q30_bam=$shift_dir/${sample}_q30.bam

samtools view -@ "$threads" -f 2 -q 30 -h "$dedup_bam" \
    | samtools sort -m 300M -@ "$threads" -o "$q30_bam" -

samtools flagstat "$q30_bam" > "$shift_dir/${sample}_q30.stat"
samtools index "$q30_bam"

# 7. Tn5 insertion-site offset correction
shift_bam=$shift_dir/${sample}_shift.bam
shift_sorted_bam=$shift_dir/${sample}_shift.sorted.bam

alignmentSieve --numberOfProcessors 10 --ATACshift -b "$q30_bam" -o "$shift_bam" \
    2> "$shift_dir/${sample}_shift.log"

samtools sort -m 300M -@ "$threads" -o "$shift_sorted_bam" "$shift_bam"
samtools index "$shift_sorted_bam"

# 8. CPM-normalized bigWig
bamCoverage -p "$threads" --skipNonCoveredRegions --normalizeUsing CPM --binSize 1 \
    --blackListFileName "$blacklist" -b "$shift_sorted_bam" \
    -o "$bw_dir/${sample}_CPM.bw"

# 9. Peak calling using shifted BAM
macs2 callpeak -f BAMPE -g mm --min-length 100 --keep-dup all --nolambda --bdg \
    -q 0.01 -n "$sample" -t "$shift_sorted_bam" --outdir "$peak_dir" \
    2> "$peak_dir/${sample}_macs2.log"

# 10. Blacklist peak filtering
bedtools intersect -a "$peak_dir/${sample}_peaks.narrowPeak" \
    -b "$blacklist" -f 0.25 -v > "$peak_dir/${sample}_peaks.final.narrowPeak"


# 11. Motif enrichment analysis of differential peaks using HOMER
mkdir -p /path/to/homer_output

findMotifsGenome.pl /path/to/up_CTRL_Het.bed mm10 /path/to/homer_output \
    -size 200 -mask -mknown /path/to/H14CORE_homer.motif \
    -len 4,5,6,7,8,9,10,11,12,13,14 -p 36
    
    

