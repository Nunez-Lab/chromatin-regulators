#!/usr/bin/env bash
# =============================================================================
# Step 2. Depth-matched libraries, pooled peak calling and differential analysis.
#
# For every seed in $SEEDS:
#   1. The four IP libraries of each editor (CD81 x2 + NT x2) are randomly subsampled to the same number of deduplicated
#      fragments, namely the size of the smallest of the four (samtools view -s; read pairs stay together).
#      Input libraries are not subsampled.
#   2. MACS3 broad peaks are called ONCE per editor on the four pooled IP libraries against the four matched Inputs,
#      so the tested peak list does not depend on condition.
#   3. scripts/03_diffbind_pooled.R counts reads in that fixed peak list and compares CD81-targeting with non-targeting
#      samples with DiffBind / edgeR.
#
# Requires step 1 (deduplicated BAMs in $OUT/deduplicated). Reads ../config.sh. Resumable: finished steps are skipped,
# and a failing seed does not stop the next seed. The deduplicated BAMs are never modified.
#
# Start it so that it survives closing the terminal:
#   nohup setsid bash scripts/02_depthmatch_pooled_peaks.sh > pooled.log 2>&1 &
#
# Outputs (in $OUT/depthmatched_pooled):
#   fragment_counts_original.tsv, target_depths.tsv
#   seed<N>/MACS3_pooled/       pooled broad peaks per editor
#   seed<N>/DiffBind_pooled/    edgeR_H3K27ac_<editor>_NT_CD81_dm_pooled.csv  (all peaks; input for the plotting notebook)
#                               pooled_summary_seed<N>.csv, MA / PCA plots
# =============================================================================
set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config.sh"

read -ra EDITORS_A <<< "$EDITORS"; read -ra GUIDES_A <<< "$GUIDES"; read -ra REPS_A <<< "$REPS"; read -ra SEEDS_A <<< "$SEEDS"
DEDUP="$OUT/deduplicated"
PL="$OUT/depthmatched_pooled"
MACS_PARALLEL=${#EDITORS_A[@]}          # one pooled MACS3 call per editor, run at the same time
mkdir -p "$PL"

stamp() { date '+%Y-%m-%d %H:%M:%S'; }
say()   { echo "[$(stamp)] $*"; }
bam_ok() { [[ -s "$1" ]] && samtools quickcheck -q "$1" 2>/dev/null; }
tbl() { if command -v column >/dev/null 2>&1; then column "$@"; else cat; fi; }
# a fragment = a properly paired read 1 that is not a secondary / supplementary alignment
frag_count() { samtools view -@ "$THREADS" -c -f 66 -F 2304 "$1"; }

# ---------- preflight: fail early if something is missing ----------
say "Preflight checks"
for t in samtools Rscript macs3 awk; do
    command -v "$t" >/dev/null || { say "!! '$t' not found on PATH. Activate the conda environment (environment.yml)."; exit 1; }
done
Rscript -e 'suppressPackageStartupMessages({library(DiffBind); library(dplyr)})' >/dev/null 2>&1 \
    || { say "!! R cannot load DiffBind / dplyr."; exit 1; }
[[ -s "$SCRIPT_DIR/03_diffbind_pooled.R" ]] || { say "!! 03_diffbind_pooled.R must be in $SCRIPT_DIR"; exit 1; }
macs3 --version >/dev/null 2>&1 || { say "!! macs3 does not run"; exit 1; }

SAMPLES=()
for ed in "${EDITORS_A[@]}"; do for g in "${GUIDES_A[@]}"; do for r in "${REPS_A[@]}"; do
    s="${MARK}-${ed}-${g}-${r}"
    bam_ok "$DEDUP/${s}_dedup.bam" || { say "!! missing/bad BAM: $DEDUP/${s}_dedup.bam (run step 1 first)"; exit 1; }
    [[ -s "$DEDUP/${s}_dedup.bam.bai" ]] || samtools index -@ "$THREADS" "$DEDUP/${s}_dedup.bam"
    SAMPLES+=("$s")
done; done; done
say "Free space: $(df -h "$OUT" | tail -1 | awk '{print $4" free of "$2}')"

# ---------- fragment counts of the original IP libraries (cached) ----------
COUNTS="$PL/fragment_counts_original.tsv"
if [[ ! -s "$COUNTS" ]] || [[ $(wc -l < "$COUNTS") -lt $(( ${#SAMPLES[@]} + 1 )) ]]; then
    say "Counting fragments in the IP BAMs (a few minutes)"
    echo -e "sample\tfragments" > "$COUNTS.tmp"
    for s in "${SAMPLES[@]}"; do
        echo -e "${s}\t$(frag_count "$DEDUP/${s}_dedup.bam")" >> "$COUNTS.tmp"
    done
    mv "$COUNTS.tmp" "$COUNTS"
fi
say "IP library sizes (fragments):"; tbl -t "$COUNTS"

# ---------- target depth = smallest IP library of each editor ----------
declare -A TARGET
for ed in "${EDITORS_A[@]}"; do
    TARGET[$ed]=$(awk -v p="${MARK}-${ed}-" 'NR>1 && index($1,p)==1 { if (min==""||$2<min) min=$2 } END{print min}' "$COUNTS")
done
{ echo -e "editor\ttarget_fragments"; for ed in "${EDITORS_A[@]}"; do echo -e "${ed}\t${TARGET[$ed]}"; done; } > "$PL/target_depths.tsv"
say "Target depths:"; tbl -t "$PL/target_depths.tsv"

subsample_one() {   # $1=sample $2=seed $3=output folder
    local s="$1" seed="$2" in="$DEDUP/${1}_dedup.bam" out="$3/${1}_dedup.bam"
    local ed; ed=$(cut -d- -f2 <<< "$s")
    local have target frac arg
    have=$(awk -v s="$s" '$1==s{print $2}' "$COUNTS"); target=${TARGET[$ed]}
    if bam_ok "$out" && [[ -s "$out.bai" ]]; then return 0; fi
    rm -f "$out" "$out.bai" "$out.tmp.bam"
    if (( have <= target )); then
        ln -sf "$in" "$out"; ln -sf "$in.bai" "$out.bai"           # already at the target: used as is
        say "    $s: $have fragments (= target, kept as is)"; return 0
    fi
    frac=$(awk -v h="$have" -v t="$target" 'BEGIN{printf "%.6f", t/h}')
    # samtools -s SEED.FRACTION hashes the read NAME, so both mates of a pair are kept or dropped together
    arg=$(awk -v sd="$seed" -v f="$frac" 'BEGIN{printf "%d.%06d", sd, int(f*1000000)}')
    say "    $s: $have -> ~$target fragments (fraction $frac, -s $arg)"
    samtools view -@ "$THREADS" -b -s "$arg" -o "$out.tmp.bam" "$in" \
        && samtools quickcheck -q "$out.tmp.bam" \
        && mv "$out.tmp.bam" "$out" \
        && samtools index -@ "$THREADS" "$out"
}

run_seed() {
    set -e
    local seed="$1" D="$PL/seed${1}"
    mkdir -p "$D"/{bam,MACS3_pooled,DiffBind_pooled,logs}
    if [[ -s "$D/DiffBind_pooled/pooled_summary_seed${seed}.csv" ]]; then say "  [seed $seed] already complete, skipping"; return 0; fi

    say "  [seed $seed] subsampling IP libraries"
    for s in "${SAMPLES[@]}"; do subsample_one "$s" "$seed" "$D/bam"; done

    say "  [seed $seed] pooled MACS3 broad peaks (one call per editor)"
    for ed in "${EDITORS_A[@]}"; do
        name="${MARK}-${ed}-pooled"
        [[ -f "$D/MACS3_pooled/${name}_peaks.gappedPeak" ]] && continue      # gappedPeak is written last
        while (( $(jobs -rp | wc -l) >= MACS_PARALLEL )); do wait -n || true; done
        ips=( "$D/bam/${MARK}-${ed}-"*"_dedup.bam" )
        inputs=( "$DEDUP"/Input-"${ed}"-*-[0-9]_dedup.bam )
        [[ -s "${inputs[0]}" ]] || { say "    !! no Input BAMs for $ed"; continue; }
        say "    MACS3 $name: ${#ips[@]} pooled IPs vs ${#inputs[@]} Inputs"
        ( macs3 callpeak -t "${ips[@]}" -c "${inputs[@]}" \
            -f BAMPE -g hs -n "$name" --keep-dup all --broad --broad-cutoff 0.1 \
            --outdir "$D/MACS3_pooled" > "$D/logs/macs3_${name}.log" 2>&1 ) &
    done
    wait
    for ed in "${EDITORS_A[@]}"; do
        [[ -f "$D/MACS3_pooled/${MARK}-${ed}-pooled_peaks.gappedPeak" ]] \
            || { say "  [seed $seed] !! pooled MACS3 failed for $ed (see $D/logs/macs3_${MARK}-${ed}-pooled.log)"; return 1; }
    done

    say "  [seed $seed] DiffBind (edgeR) on the pooled peak lists"
    Rscript "$SCRIPT_DIR/03_diffbind_pooled.R" \
        "$D/bam" "$D/MACS3_pooled" "$D/DiffBind_pooled" "$seed" \
        > "$D/logs/diffbind.log" 2>&1 || true
    [[ -s "$D/DiffBind_pooled/pooled_summary_seed${seed}.csv" ]] || { say "  [seed $seed] !! DiffBind failed (see $D/logs/diffbind.log)"; return 1; }

    if [[ "$KEEP_SUBSAMPLED_BAMS" != "yes" ]]; then
        find "$D/bam" -maxdepth 1 \( -name '*.bam' -o -name '*.bai' \) -delete    # symlinks and subsampled copies only
        say "  [seed $seed] subsampled BAMs removed (peaks and tables kept)"
    fi
    say "  [seed $seed] done"
}

FAILED=()
for seed in "${SEEDS_A[@]}"; do
    say "=================== SEED $seed ==================="
    free_gb=$(df -BG --output=avail "$OUT" | tail -1 | tr -dc '0-9')
    if (( free_gb < MIN_FREE_GB )); then
        say "!! only ${free_gb} GB free (< $MIN_FREE_GB); skipping seed $seed. Free space and run the script again."
        FAILED+=("$seed"); continue
    fi
    ( run_seed "$seed" )        # subshell: a failure here does not stop the other seeds
    rc=$?
    if (( rc != 0 )); then say "!! seed $seed did not finish (exit $rc); continuing with the next seed"; FAILED+=("$seed"); fi
done

ALL="$PL/pooled_summary_all_seeds.csv"
rm -f "$ALL"
for f in "$PL"/seed*/DiffBind_pooled/pooled_summary_seed*.csv; do
    [[ -s "$f" ]] || continue
    if [[ ! -s "$ALL" ]]; then cat "$f" > "$ALL"; else tail -n +2 "$f" >> "$ALL"; fi
done
say "=================== FINISHED ==================="
if [[ -s "$ALL" ]]; then say "Summary across seeds ($ALL):"; tbl -s, -t "$ALL"; else say "No summaries were produced."; fi
(( ${#FAILED[@]} )) && say "Seeds that did not finish: ${FAILED[*]}  (run this script again to retry them)"
say "Tables for the figure: $PL/seed<N>/DiffBind_pooled/edgeR_${MARK}_<editor>_NT_CD81_dm_pooled.csv"
