#!/usr/bin/env bash
# =============================================================================
# Step 1. H3K27ac ChIP-seq: raw paired-end FASTQ -> adapter-trimmed -> bowtie2 -> MAPQ >= 30 ->
# ENCODE blacklist removed -> lanes merged -> duplicates removed -> coverage tracks (bigWig).
#
# Reads settings from ../config.sh. Every step skips outputs that already exist, so the script can be re-run
# after an interruption.
#
# Outputs (in $OUT):
#   deduplicated/<sample>_dedup.bam(.bai)   final BAMs used for peak calling and DiffBind
#   bigwig_CPM/<sample>_CPM.bw              CPM-normalised coverage (10 bp bins, fragments extended + centred)
#   fastqc/, fastqc-trimmed/, aligned_log/, post_alignment_QC/   quality-control reports
# =============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config.sh"

mkdir -p "$OUT"/{fastqc,fastqc-trimmed,trimmed,aligned,aligned_log,MAPQ_filter,DAC_exclude,SAM_name_sort,merged_name_sort,fixMate,coordinate_sort,deduplicated,post_alignment_QC,bigwig_CPM}

# Only this mark's IP samples and the Inputs
FASTQ_R1=( "$RAW_FASTQ_DIR"/"${MARK}"-*_R1_001.fastq.gz "$RAW_FASTQ_DIR"/Input-*_R1_001.fastq.gz )

## 1. FastQC + MultiQC on the raw reads
echo "### FastQC (raw)"
fastqc -t "$THREADS" -o "$OUT/fastqc" "${FASTQ_R1[@]}" "${FASTQ_R1[@]/_R1_/_R2_}"
multiqc --force --filename "$OUT/fastqc/multiqc.html" "$OUT/fastqc"

## 2. Adapter trimming (Illumina TruSeq adapters, poly-A tails)
echo "### cutadapt"
for fwd in "${FASTQ_R1[@]}"; do
    lane=$(basename "$fwd" _R1_001.fastq.gz)            # e.g. H3K27ac-dCas9-CD81-1_S7_L001
    [[ -s "$OUT/trimmed/${lane}_R2.fastq.gz" ]] && continue
    echo "  trimming $lane"
    cutadapt \
        --cores="$THREADS" -m 1 --poly-a \
        -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
        -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
        -o "$OUT/trimmed/${lane}_R1.fastq.gz" \
        -p "$OUT/trimmed/${lane}_R2.fastq.gz" \
        "$RAW_FASTQ_DIR/${lane}_R1_001.fastq.gz" \
        "$RAW_FASTQ_DIR/${lane}_R2_001.fastq.gz"
done
fastqc -t "$THREADS" -o "$OUT/fastqc-trimmed" "$OUT"/trimmed/*.fastq.gz
multiqc --force --filename "$OUT/fastqc-trimmed/multiqc.html" "$OUT/fastqc-trimmed"

## 3. Alignment (per lane) -> MAPQ >= 30 -> ENCODE blacklist removal
echo "### bowtie2 / MAPQ / blacklist"
for r1 in "$OUT"/trimmed/*_R1.fastq.gz; do
    lane=$(basename "$r1" _R1.fastq.gz)
    [[ -s "$OUT/SAM_name_sort/${lane}_sorted_names.bam" ]] && continue
    echo "  aligning $lane"
    bowtie2 \
        --threads "$THREADS" \
        --end-to-end --very-sensitive \
        --no-discordant --phred33 \
        -I 10 -X 700 --no-mixed \
        -x "$BOWTIE_INDEX" \
        -1 "$OUT/trimmed/${lane}_R1.fastq.gz" \
        -2 "$OUT/trimmed/${lane}_R2.fastq.gz" \
        -S "$OUT/aligned/${lane}_bowtie2.sam" &> "$OUT/aligned_log/${lane}_bowtie2.txt"

    samtools quickcheck -v "$OUT/aligned/${lane}_bowtie2.sam" || echo "  WARNING: quickcheck failed for $lane"

    samtools view -h -q 30 -b -@ "$THREADS" \
        -o "$OUT/MAPQ_filter/${lane}_MAPQ_filter.bam" \
        "$OUT/aligned/${lane}_bowtie2.sam"

    bedtools intersect -abam "$OUT/MAPQ_filter/${lane}_MAPQ_filter.bam" \
        -b "$ENCODE_BLACKLIST" -v \
        > "$OUT/DAC_exclude/${lane}_DAC_exclude.bam"

    # name-sort now so the lanes can be merged in the next step
    samtools sort -n -@ "$THREADS" -O BAM \
        -o "$OUT/SAM_name_sort/${lane}_sorted_names.bam" \
        "$OUT/DAC_exclude/${lane}_DAC_exclude.bam"

    rm -f "$OUT/aligned/${lane}_bowtie2.sam"   # SAMs are huge; the alignment logs are kept
done

## 4. Merge lanes per biological sample, then fixmate -> coordinate sort -> remove duplicates -> index
echo "### merge lanes + deduplicate"
mapfile -t SAMPLES < <(for f in "$OUT"/SAM_name_sort/*_sorted_names.bam; do
                           basename "$f" _sorted_names.bam | sed -E 's/_S[0-9]+_L[0-9]+$//'
                       done | sort -u)

for s in "${SAMPLES[@]}"; do
    [[ -s "$OUT/deduplicated/${s}_dedup.bam.bai" ]] && continue
    echo "  $s"
    lanes=( "$OUT"/SAM_name_sort/"${s}"_S[0-9]*_L[0-9]*_sorted_names.bam )

    if (( ${#lanes[@]} > 1 )); then
        samtools merge -n -f -@ "$THREADS" "$OUT/merged_name_sort/${s}_merged_sorted_names.bam" "${lanes[@]}"
    else
        cp "${lanes[0]}" "$OUT/merged_name_sort/${s}_merged_sorted_names.bam"
    fi

    samtools fixmate -m -@ "$THREADS" \
        "$OUT/merged_name_sort/${s}_merged_sorted_names.bam" \
        "$OUT/fixMate/${s}_merged_fixmate.bam"

    samtools sort -@ "$THREADS" \
        -o "$OUT/coordinate_sort/${s}_merged_coordinate_sort.bam" \
        "$OUT/fixMate/${s}_merged_fixmate.bam"

    samtools markdup -@ "$THREADS" -r -S \
        "$OUT/coordinate_sort/${s}_merged_coordinate_sort.bam" \
        "$OUT/deduplicated/${s}_dedup.bam"

    samtools index -b -@ "$THREADS" "$OUT/deduplicated/${s}_dedup.bam"
    samtools flagstat -@ "$THREADS" "$OUT/deduplicated/${s}_dedup.bam" \
        > "$OUT/post_alignment_QC/${s}_post_alignment_QC.txt"
done

## 5. Coverage tracks (bigWig): CPM, 10 bp bins, fragments extended and centred, effective genome size 2,913,022,398
echo "### bamCoverage"
for bam in "$OUT"/deduplicated/*_dedup.bam; do
    s=$(basename "$bam" _dedup.bam)
    [[ -s "$OUT/bigwig_CPM/${s}_CPM.bw" ]] && continue
    echo "  $s"
    bamCoverage \
        --bam "$bam" \
        --binSize "$BIN_SIZE" \
        --extendReads --centerReads \
        --normalizeUsing CPM \
        --effectiveGenomeSize "$EFFECTIVE_GENOME_SIZE" \
        -p "$THREADS" \
        --outFileFormat bigwig \
        -o "$OUT/bigwig_CPM/${s}_CPM.bw"
done

echo "DONE. Next: bash scripts/02_depthmatch_pooled_peaks.sh"
