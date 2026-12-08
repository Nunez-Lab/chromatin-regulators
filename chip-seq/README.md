# H3K27ac ChIP-seq analysis (CD81 targeting with dCas9, CRISPRi and dCas9-SAP25)

K-562 cells expressing dCas9, dCas9-KRAB (CRISPRi) or dCas9-SAP25 received a *CD81*-targeting or a non-targeting (NT) sgRNA; H3K27ac was immunoprecipitated in two biological replicates per condition.
Raw reads: NCBI SRA, BioProject PRJNA1493210.

| Step | Script | What it does |
|---|---|---|
| 1 | `scripts/01_align_dedup_bigwig.sh` | FastQC, cutadapt, bowtie2, MAPQ >= 30, ENCODE blacklist removal, merge lanes, samtools fixmate / markdup, bamCoverage (CPM) |
| 2 | `scripts/02_depthmatch_pooled_peaks.sh` | subsample the 4 IP libraries of each editor to the size of the smallest; MACS3 broad peaks once per editor on the 4 pooled IPs vs the 4 Inputs; runs step 3 |
| 3 | `scripts/03_diffbind_pooled.R` | DiffBind / edgeR on the fixed pooled peak list (called by step 2) |
| 4 | `scripts/04_plot_supp_figure.ipynb` | volcano and rank plots, summary table, checks against the reported numbers |

## Running it

```bash
conda env create -f environment.yml && conda activate crs-h3k27ac
# edit config.sh: FASTQ folder, bowtie2 index, ENCODE blacklist, output folder
bash scripts/01_align_dedup_bigwig.sh
nohup setsid bash scripts/02_depthmatch_pooled_peaks.sh > pooled.log 2>&1 &
```

FASTQ files are expected as `H3K27ac-<editor>-<guide>-<rep>_S<n>_L00<n>_R{1,2}_001.fastq.gz` and `Input-<editor>-<guide>-<rep>_S<n>_L00<n>_R{1,2}_001.fastq.gz`
(editor: dCas9, CRISPRi, SAP25; guide: CD81, NT; rep: 1, 2). Every step skips outputs that already exist and can be restarted.
The plotting notebook (step 4) reads the three `edgeR_H3K27ac_<editor>_NT_CD81_dm_pooled.csv` tables written by step 3 (set `DATA_DIR` to their folder).

The *CD81* promoter peak is the peak lying fully inside `CD81_TSS` +/- 1 kb on chr11 (`config.sh`: chr11:2,377,300, GRCh38); keep these values identical in `config.sh` and in the notebook.
