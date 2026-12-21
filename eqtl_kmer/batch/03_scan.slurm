#!/bin/bash
#SBATCH -J eqk_03_scan
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 4
#SBATCH --mem=48G
#SBATCH -t 12:00:00
#SBATCH -o eqtl_kmer/logs/%x_%A_%a.out
#SBATCH -e eqtl_kmer/logs/%x_%A_%a.err
# ---------------------------------------------------------------------------------------------------------------------
# 03_scan.slurm -- the original cis/trans scan (PTxB73xBRBseq scripts/08b_eqtl_scan.py, unchanged) on one matrix.
# Array task 1 = kmer_shared, 2 = star_b73.   sbatch --array=1-2 eqtl_kmer/batch/03_scan.slurm
# Output: $EQ_WORK/scans/<name>/ (cis_eqtl.tsv, trans_eqtl.tsv, hotspots.tsv, summary.txt, scan_*.npy)
# Date: 2026-12-21
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source eqtl_kmer/config.sh
set -euo pipefail
activate_env
RUNS=(kmer_shared star_b73)
name=${RUNS[$(( ${SLURM_ARRAY_TASK_ID:?run as an array job} - 1 ))]}
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
echo "scan $name on $(hostname), $(date)"
python "$SCAN_SCRIPT" "$EQ_WORK/inputs/$name" "$EXPORT/genes.tsv" "$EQ_WORK/scans/$name" --fdr "$FDR"
echo "done $(date)"
