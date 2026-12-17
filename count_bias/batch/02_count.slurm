#!/bin/bash
#SBATCH -J cb_02_count
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 2
#SBATCH --mem=48G
#SBATCH -t 12:00:00
#SBATCH -o count_bias/logs/%x_%A_%a.out
#SBATCH -e count_bias/logs/%x_%A_%a.err
# ---------------------------------------------------------------------------------------------------------------------
# 02_count.slurm -- count reads per gene in four modes (shared / b73 / pt / union), PER_TASK libraries per task.
# The array size is the number of tasks in $WORK/libraries.tsv; run_all.sh sets it. By hand:
#   N=$(tail -n +2 $WORK/libraries.tsv | cut -f1 | sort -n | tail -1); sbatch --array=1-$N count_bias/batch/02_count.slurm
# Finished libraries are skipped, so failed tasks can simply be resubmitted.
# Date: 2026-12-17
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source count_bias/config.sh
set -euo pipefail
activate_env
task=${SLURM_ARRAY_TASK_ID:?run as an array job (or set SLURM_ARRAY_TASK_ID)}
python $SCRIPTS/count_reads.py --libraries "$WORK/libraries.tsv" --task "$task" \
  --index "$WORK/index/shared_index.npz" --out "$WORK/counts" \
  --k "$K" --hp "$HP" --polya "$POLYA" --min-hits "$MIN_HITS" --min-frac "$MIN_FRAC" --max-reads "$MAX_READS"
