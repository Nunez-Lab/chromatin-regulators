#!/usr/bin/env bash
# =============================================================================
# Shared settings for the H3K27ac ChIP-seq analysis. Edit this file once, then run
# the scripts in scripts/ in order (see README.md). Every script reads this file.
# =============================================================================

# ---- paths (edit) -----------------------------------------------------------
export RAW_FASTQ_DIR="/path/to/Raw_Reads"      # H3K27ac-<editor>-<guide>-<rep>_S*_L00*_R1_001.fastq.gz and Input-<editor>-<guide>-<rep>_S*_L00*_R1_001.fastq.gz (+ R2)
export OUT="/path/to/output"                    # everything is written below this folder
export BOWTIE_INDEX="/path/to/GRCh38_noalt_as/GRCh38_noalt_as"   # bowtie2 index prefix (GRCh38, no ALT contigs)
export ENCODE_BLACKLIST="/path/to/ENCFF356LFX.bed"               # ENCODE exclusion list (GRCh38)

# ---- experiment -------------------------------------------------------------
export MARK="H3K27ac"                           # prefix of the IP samples (must not contain "-")
export EDITORS="dCas9 CRISPRi SAP25"            # one DiffBind comparison per editor
export GUIDES="CD81 NT"                         # targeting guide, non-targeting guide
export REPS="1 2"                               # biological replicates

# ---- alignment and coverage tracks -----------------------------------------
export THREADS=24
export EFFECTIVE_GENOME_SIZE=2913022398         # GRCh38, used for bamCoverage
export BIN_SIZE=10                              # bp, bamCoverage

# ---- depth matching and pooled peak calling --------------------------------
export SEEDS="1"                                # random seed(s) for subsampling; one full analysis per seed
export MIN_FREE_GB=60                           # a seed is skipped if the output drive has less free space than this
export KEEP_SUBSAMPLED_BAMS="no"                # "yes" keeps the subsampled BAMs (large)

# ---- CD81 target peak (must match CHROM / TSS / WINDOW in scripts/04_plot_supp_figure.ipynb) ----
export CD81_CHROM="chr11"
export CD81_TSS=2377300                         # GRCh38 position read from the UCSC Genome Browser
export CD81_WINDOW=1000                         # a peak fully inside TSS +/- this many bp is "the CD81 promoter peak"
