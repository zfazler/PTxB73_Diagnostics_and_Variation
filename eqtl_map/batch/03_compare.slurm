#!/bin/bash
#SBATCH -J eqm_03_compare
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 00:30:00
#SBATCH -o eqtl_map/logs/%x_%j.out
#SBATCH -e eqtl_map/logs/%x_%j.err
# Genetic-map scan vs the 1-Mb physical scan of eqtl_kmer.
cd "${SLURM_SUBMIT_DIR:-.}"
source eqtl_map/config.sh
set -euo pipefail
activate_env
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
python $EM_SCRIPTS/compare_physical.py --map-scan "$EM_WORK/results/$RUN" --mb-scan "$EQ_WORK/scans/$RUN" --map "$MAP" \
  --out "$EM_WORK/results"
# the full scan matrices (scan_*.npy, about 90 MB each) stay in $EM_WORK; step 02 rebuilds them
tar -czf "$EM_WORK/eqtl_map_results.tar.gz" -C "$EM_WORK" --exclude='*.npy' results
echo "packed $EM_WORK/eqtl_map_results.tar.gz"
echo "done $(date)"
