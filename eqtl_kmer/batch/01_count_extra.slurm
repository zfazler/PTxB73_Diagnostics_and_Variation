#!/bin/bash
#SBATCH -J eqk_01_count
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 2
#SBATCH --mem=48G
#SBATCH -t 12:00:00
#SBATCH -o eqtl_kmer/logs/%x_%A_%a.out
#SBATCH -e eqtl_kmer/logs/%x_%A_%a.err
# ---------------------------------------------------------------------------------------------------------------------
# 01_count_extra.slurm -- counts the NIL / NIL-DH libraries (extra_libraries.tsv from make_extra_libraries.py) with
# count_bias's count_reads.py, its shared k-mer index and its settings, so they are counted exactly like the RILs.
# Finished libraries are skipped, so failed tasks can be resubmitted.
#   N=$(tail -n +2 $EQ_WORK/extra_libraries.tsv | cut -f1 | sort -n | tail -1); sbatch --array=1-$N eqtl_kmer/batch/01_count_extra.slurm
# Date: 2026-12-21
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source eqtl_kmer/config.sh
set -euo pipefail
activate_env
task=${SLURM_ARRAY_TASK_ID:?run as an array job (or set SLURM_ARRAY_TASK_ID)}
python $CB_SCRIPTS/count_reads.py --libraries "$EQ_WORK/extra_libraries.tsv" --task "$task" \
  --index "$CB_WORK/index/shared_index.npz" --out "$EQ_WORK/counts_extra" \
  --k "$K" --hp "$HP" --polya "$POLYA" --min-hits "$MIN_HITS" --min-frac "$MIN_FRAC" --max-reads 0
