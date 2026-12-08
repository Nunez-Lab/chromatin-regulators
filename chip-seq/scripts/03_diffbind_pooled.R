# =============================================================================
# Step 3. H3K27ac differential analysis (DiffBind / edgeR) on a FIXED, pooled peak list.
# Called by 02_depthmatch_pooled_peaks.sh; it can also be run by hand:
#   Rscript scripts/03_diffbind_pooled.R <bam_dir> <pooled_peak_dir> <out_dir> <seed>
#
# For each editor, all four samples (CD81 x2, NT x2) get the SAME peak file (MACS3 run once on the four pooled IPs), so
# the consensus peak set is that pooled list. Settings:
#   dba.count(minOverlap = 1, summits = 250)   reads counted in a 501-bp window (summit +/- 250 bp) around each peak
#   dba.normalize(method = DBA_EDGER)          DiffBind default: library-size normalisation
#   dba.contrast(minMembers = 2)               CD81-targeting (group 1) vs non-targeting (group 2), 2 replicates per group
#   dba.analyze(method = DBA_EDGER)            edgeR; all peaks reported (th = 1), Benjamini-Hochberg FDR
# Writes edgeR_H3K27ac_<editor>_NT_CD81_dm_pooled.csv (Fold = log2 CD81 / NT) plus MA / PCA plots and a summary csv.
#
# The CD81 promoter peak is the peak lying fully inside CD81_TSS +/- CD81_WINDOW on CD81_CHROM. These come from the
# environment (config.sh); the defaults below are the values used for the manuscript.
# =============================================================================

suppressPackageStartupMessages({
  library(DiffBind)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("usage: Rscript 03_diffbind_pooled.R <bam_dir> <pooled_peak_dir> <out_dir> <seed>")
BAM_DIR <- args[1]; PEAK_DIR <- args[2]; OUT_DIR <- args[3]; SEED <- args[4]

# ------------------------------ SETTINGS -------------------------------------
MARK    <- Sys.getenv("MARK", "H3K27ac")
EDITORS <- strsplit(Sys.getenv("EDITORS", "dCas9 CRISPRi SAP25"), " ")[[1]]
TARGET  <- "CD81"
CONTROL <- "NT"
REPS    <- as.integer(strsplit(Sys.getenv("REPS", "1 2"), " ")[[1]])
TAG     <- "dm_pooled"
CD81_CHROM  <- Sys.getenv("CD81_CHROM", "chr11")
CD81_TSS    <- as.numeric(Sys.getenv("CD81_TSS", "2377300"))
CD81_WINDOW <- as.numeric(Sys.getenv("CD81_WINDOW", "1000"))
FDR_CUTOFF <- 0.05
LFC_CUTOFF <- 1
# -----------------------------------------------------------------------------

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

make_sheet <- function(editor) {
  g <- expand.grid(guide = c(TARGET, CONTROL), rep = REPS, stringsAsFactors = FALSE)
  ip <- sprintf("%s-%s-%s-%d", MARK, editor, g$guide, g$rep)
  data.frame(
    SampleID   = ip, Tissue = "cells", Factor = MARK,
    Condition  = paste0(editor, "_", g$guide), Replicate = g$rep,
    bamReads   = file.path(BAM_DIR, paste0(ip, "_dedup.bam")),
    Peaks      = file.path(PEAK_DIR, sprintf("%s-%s-pooled_peaks.broadPeak", MARK, editor)),   # same file for all 4 samples
    PeakCaller = "narrow", stringsAsFactors = FALSE)      # broadPeak shares narrowPeak's first 9 columns
}

summ <- list()
for (editor in EDITORS) {
  sheet <- make_sheet(editor)
  write.csv(sheet, file.path(OUT_DIR, sprintf("samplesheet_%s_%s_pooled.csv", MARK, editor)), row.names = FALSE)
  miss <- unlist(sheet[, c("bamReads", "Peaks")]); miss <- unique(miss[!file.exists(miss)])
  if (length(miss)) { message("Missing files for ", editor, ":\n", paste(miss, collapse = "\n")); next }

  cond_t <- paste0(editor, "_", TARGET)
  cond_c <- paste0(editor, "_", CONTROL)
  n_pooled <- length(readLines(sheet$Peaks[1]))

  message("==== ", editor, " / pooled peaks (", n_pooled, " MACS3 regions), seed ", SEED, " ====")
  res <- tryCatch({
    counts <- dba.count(dba(sampleSheet = sheet), minOverlap = 1, summits = 250)
    norm   <- dba.normalize(counts, method = DBA_EDGER)
    contr  <- dba.contrast(norm, group1 = norm$masks[[cond_t]], name1 = cond_t,
                                 group2 = norm$masks[[cond_c]], name2 = cond_c, minMembers = 2)
    obj    <- dba.analyze(contr, method = DBA_EDGER)

    png(file.path(OUT_DIR, sprintf("%s_%s_%s_MA.png", MARK, editor, TAG)), width = 1600, height = 1600, res = 250)
    try(dba.plotMA(obj, method = DBA_EDGER), silent = TRUE)
    dev.off()
    png(file.path(OUT_DIR, sprintf("%s_%s_%s_PCA.png", MARK, editor, TAG)), width = 1600, height = 1600, res = 250)
    try(dba.plotPCA(obj, attributes = DBA_CONDITION, label = DBA_REPLICATE), silent = TRUE)
    dev.off()

    df <- as.data.frame(dba.report(obj, method = DBA_EDGER, contrast = 1, th = 1, bUsePval = FALSE))
    write.csv(df, file.path(OUT_DIR, sprintf("edgeR_%s_%s_%s_%s_%s.csv", MARK, editor, CONTROL, TARGET, TAG)))

    in_win <- df$seqnames == CD81_CHROM & df$start > CD81_TSS - CD81_WINDOW & df$end < CD81_TSS + CD81_WINDOW
    off <- df[!in_win, ]
    data.frame(seed = SEED, editor = editor, variant = TAG, pooled_regions = n_pooled, n_peaks = nrow(df),
               median_log2FC_all_other_peaks = round(median(off$Fold), 3),
               n_sig_up   = sum(off$FDR < FDR_CUTOFF & off$Fold >  LFC_CUTOFF, na.rm = TRUE),
               n_sig_down = sum(off$FDR < FDR_CUTOFF & off$Fold < -LFC_CUTOFF, na.rm = TRUE),
               CD81_peaks = sum(in_win),
               CD81_log2FC = if (any(in_win)) df$Fold[in_win][which.min(df$FDR[in_win])] else NA,
               CD81_FDR    = if (any(in_win)) min(df$FDR[in_win]) else NA)
  }, error = function(e) {
    message("   FAILED: ", conditionMessage(e)); NULL
  })
  if (!is.null(res)) summ[[editor]] <- res
}

if (!length(summ)) stop("No analysis finished; see messages above.")
summary_tbl <- bind_rows(summ)
print(as.data.frame(summary_tbl), row.names = FALSE)
if (nrow(summary_tbl) < length(EDITORS)) {
  write.csv(summary_tbl, file.path(OUT_DIR, sprintf("pooled_summary_seed%s_INCOMPLETE.csv", SEED)), row.names = FALSE)
  stop(sprintf("Only %d of %d editors finished; see messages above.", nrow(summary_tbl), length(EDITORS)))
}
# written last: the shell script treats this file as the "seed finished" marker
write.csv(summary_tbl, file.path(OUT_DIR, sprintf("pooled_summary_seed%s.csv", SEED)), row.names = FALSE)
message("Done (seed ", SEED, ").")
