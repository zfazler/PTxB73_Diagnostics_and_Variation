#!/bin/bash
#SBATCH -J ptk_01_refs
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 16
#SBATCH --mem=96G
#SBATCH -t 12:00:00
#SBATCH -o pt_kmer_check/logs/%x_%j.out
#SBATCH -e pt_kmer_check/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 01_references.slurm -- reference side of the PT parent vs HiLo k-mer check
#   1. uncompressed, indexed copies of the B73 v5 and PT HiLo genomes in $WORK/ref
#   2. prepare_references.py: B73 and PT transcript FASTAs, per-gene 3' windows (B73 + projected PT), divergence
#   3. build_gene_index.py: k-mer -> gene index for assigning reads
#   4. KMC 31-mer databases of each parent: genome + spliced transcripts ($WORK/kmc/B73, $WORK/kmc/PT)
# Run from the repository root:  sbatch pt_kmer_check/batch/01_references.slurm   (or bash pt_kmer_check/run_all.sh)
# Date: 2026-12-17
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source pt_kmer_check/config.sh
set -euo pipefail
activate_env
T=${SLURM_CPUS_PER_TASK:-4}
MEMG=$(( ${SLURM_MEM_PER_NODE:-16000} / 1024 - 8 )); [ "$MEMG" -ge 4 ] || MEMG=4
echo "job ${SLURM_JOB_ID:-local} on $(hostname), $(date); WORK=$WORK"
mkdir -p "$WORK"/{ref,kmc,tmp}
for f in "$B73_FA" "$B73_GFF" "$PT_FA" "$PT_GFF" "$AUDIT" "$EXPORT/genes.tsv"; do
  [ -s "$f" ] || { echo "missing input: $f  (edit pt_kmer_check/config.sh)"; exit 1; }
done

# ---- 1. genomes: uncompressed + .fai ----
unz() { case "$1" in *.gz) [ -s "$2" ] || { zcat "$1" > "$2.tmp" && mv "$2.tmp" "$2"; } ;; *) ln -sf "$1" "$2" ;; esac; }
unz "$B73_FA" "$WORK/ref/B73.fa"
unz "$PT_FA" "$WORK/ref/PT.fa"

# ---- 2-3. windows, transcripts, gene index ----
if [ ! -s "$WORK/ref/gene_windows.tsv" ]; then
  python $SCRIPTS/prepare_references.py --b73-fa "$WORK/ref/B73.fa" --b73-gff "$B73_GFF" \
    --pt-fa "$WORK/ref/PT.fa" --pt-gff "$PT_GFF" --audit "$AUDIT" --genes "$EXPORT/genes.tsv" \
    --out "$WORK/ref" --k "$K"
fi
[ -s "$WORK/ref/gene_index.npz" ] || python $SCRIPTS/build_gene_index.py "$WORK/ref/gene_windows.fa" \
  "$WORK/ref/gene_index.npz" --k "$K" --hp "$HP"

# ---- 4. parent k-mer databases (every k-mer; 1-byte counters) ----
for P in B73 PT; do
  if [ ! -s "$WORK/kmc/$P.kmc_suf" ]; then
    printf '%s\n' "$WORK/ref/$P.fa" "$WORK/ref/${P}_transcripts.fa" > "$WORK/kmc/$P.inputs"
    kmc -k"$K" -ci1 -cs255 -fm -t"$T" -m"$MEMG" @"$WORK/kmc/$P.inputs" "$WORK/kmc/$P" "$WORK/tmp"
  fi
  kmc_tools info "$WORK/kmc/$P" 2>/dev/null || true
done
du -sh "$WORK/kmc" "$WORK/ref"
echo "done $(date)"
