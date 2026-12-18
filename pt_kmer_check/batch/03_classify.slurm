#!/bin/bash
#SBATCH -J ptk_03_classify
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 2
#SBATCH --mem=48G
#SBATCH -t 12:00:00
#SBATCH -o pt_kmer_check/logs/%x_%A_%a.out
#SBATCH -e pt_kmer_check/logs/%x_%A_%a.err
# ---------------------------------------------------------------------------------------------------------------------
# 03_classify.slurm -- assign reads to genes and classify them (classify_reads.py), PER_TASK libraries per task.
# The array size is the number of tasks in $WORK/libraries.tsv; run_all.sh sets it. By hand:
#   N=$(tail -n +2 $WORK/libraries.tsv | cut -f1 | sort -n | tail -1); sbatch --array=1-$N pt_kmer_check/batch/03_classify.slurm
# Finished libraries are skipped, so failed tasks can simply be resubmitted.
# Date: 2026-12-17
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source pt_kmer_check/config.sh
set -euo pipefail
activate_env
task=${SLURM_ARRAY_TASK_ID:?run as an array job (or set SLURM_ARRAY_TASK_ID)}
python $SCRIPTS/classify_reads.py --libraries "$WORK/libraries.tsv" --task "$task" \
  --index "$WORK/ref/gene_index.npz" --kmers "$WORK/sets" --out "$WORK/classified" \
  --k "$K" --hp "$HP" --nmin "$NMIN" --min-mol "$MIN_MOL" --polya "$POLYA" --max-reads "$MAX_READS"
