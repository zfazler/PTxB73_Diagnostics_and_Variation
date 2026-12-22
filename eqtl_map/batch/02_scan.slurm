#!/bin/bash
#SBATCH -J eqm_02_scan
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 06:00:00
#SBATCH -o eqtl_map/logs/%x_%j.out
#SBATCH -e eqtl_map/logs/%x_%j.err
# Mixed-model cis/trans scan on the cM positions ($RUN counts), intervals and hotspots.
cd "${SLURM_SUBMIT_DIR:-.}"
source eqtl_map/config.sh
set -euo pipefail
activate_env
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
python $EM_SCRIPTS/scan_map.py --inputs "$EQ_WORK/inputs/$RUN/eqtl_inputs.npz" --geno "$EM_WORK/geno" --genes "$EXPORT/genes.tsv" \
  --map "$MAP" --out "$EM_WORK/results/$RUN" --fdr "$FDR" --cis-cm "$CIS_CM" --distal-cm "$DISTAL_CM" --hot-cm "$HOT_CM" --n-perm "$N_PERM"
echo "done $(date)"
