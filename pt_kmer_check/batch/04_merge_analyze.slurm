#!/bin/bash
#SBATCH -J ptk_04_merge
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 1
#SBATCH --mem=24G
#SBATCH -t 02:00:00
#SBATCH -o pt_kmer_check/logs/%x_%j.out
#SBATCH -e pt_kmer_check/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 04_merge_analyze.slurm -- sum per-library counts by genotype at each gene, then run the analysis.
# Output to share back: $WORK/share_back/ (and share_back.tar.gz, a few MB):
#   gene_summary.tsv.gz, unit_summary.tsv, library_summary.tsv, set_sizes.tsv,
#   pt_kmer_check_{bins,tests}.tsv, pt_kmer_check.png/.pdf, pt_kmer_check_report.txt
# Run from the repository root after 03:  sbatch pt_kmer_check/batch/04_merge_analyze.slurm
# Date: 2026-12-17
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source pt_kmer_check/config.sh
set -euo pipefail
activate_env
O=$WORK/share_back; mkdir -p "$O"
python $SCRIPTS/merge_by_genotype.py --libraries "$WORK/libraries.tsv" --classified "$WORK/classified" \
  --export "$EXPORT" --windows "$WORK/ref/gene_windows.tsv" --out "$O"
cp "$WORK/sets/set_sizes.tsv" "$O/" 2>/dev/null || true
python $SCRIPTS/analyze_pt_kmer_check.py "$O/gene_summary.tsv.gz" --units "$O/unit_summary.tsv" --out "$O"
tar -czf "$WORK/share_back.tar.gz" -C "$WORK" share_back
ls -la "$O"; echo "share this file: $WORK/share_back.tar.gz"
