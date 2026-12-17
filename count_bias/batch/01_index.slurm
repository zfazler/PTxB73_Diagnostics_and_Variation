#!/bin/bash
#SBATCH -J cb_01_index
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 2
#SBATCH --mem=96G
#SBATCH -t 06:00:00
#SBATCH -o count_bias/logs/%x_%j.out
#SBATCH -e count_bias/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 01_index.slurm -- shared k-mer index for allele-agnostic counting
#   1. gene_windows.fa/.tsv: reused from pt_kmer_check ($PTK_WORK/ref) when present; otherwise built in $WORK/ref
#      with pt_kmer_check's prepare_references.py (same windows, same divergence)
#   2. build_shared_index.py: k-mer -> gene index with B73 / PT / shared flags ($WORK/index)
# Run from the repository root:  sbatch count_bias/batch/01_index.slurm   (or bash count_bias/run_all.sh)
# Date: 2026-12-17
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source count_bias/config.sh
set -euo pipefail
activate_env
echo "job ${SLURM_JOB_ID:-local} on $(hostname), $(date); WORK=$WORK"
WD=$(windows_dir)
if [ "$WD" = "$WORK/ref" ] && [ ! -s "$WD/gene_windows.tsv" ]; then
  echo "building gene windows in $WD"
  for f in "$B73_FA" "$B73_GFF" "$PT_FA" "$PT_GFF" "$AUDIT" "$EXPORT/genes.tsv"; do
    [ -s "$f" ] || { echo "missing input: $f  (edit count_bias/config.sh)"; exit 1; }
  done
  mkdir -p "$WD"
  unz() { case "$1" in *.gz) [ -s "$2" ] || { zcat "$1" > "$2.tmp" && mv "$2.tmp" "$2"; } ;; *) ln -sf "$1" "$2" ;; esac; }
  unz "$B73_FA" "$WD/B73.fa"
  unz "$PT_FA" "$WD/PT.fa"
  python $PTK_SCRIPTS/prepare_references.py --b73-fa "$WD/B73.fa" --b73-gff "$B73_GFF" --pt-fa "$WD/PT.fa" \
    --pt-gff "$PT_GFF" --audit "$AUDIT" --genes "$EXPORT/genes.tsv" --out "$WD" --k "$K"
else
  echo "gene windows: $WD"
fi
mkdir -p "$WORK/index"
[ -s "$WORK/index/shared_index.npz" ] || python $SCRIPTS/build_shared_index.py "$WD/gene_windows.fa" "$WORK/index" \
  --k "$K" --hp "$HP"
echo "done $(date)"
