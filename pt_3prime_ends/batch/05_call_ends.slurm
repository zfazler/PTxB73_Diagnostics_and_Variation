#!/bin/bash
#SBATCH -J te_05_call
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 1
#SBATCH --mem=32G
#SBATCH -t 04:00:00
#SBATCH -o pt_3prime_ends/logs/%x_%j.out
#SBATCH -e pt_3prime_ends/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 05_call_ends.slurm -- poly-A sites, 3' end classes and matched counting regions
# Output: $TE_WORK/calls/
# Date: 2026-12-22
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source pt_3prime_ends/config.sh
set -euo pipefail
echo "job ${SLURM_JOB_ID:-local} on $(hostname), $(date)"
activate_env
python $TE_SCRIPTS/call_ends.py --collected "$TE_WORK/collected" --loci "$TE_WORK/ref/loci.tsv" --ref "$TE_WORK/ref" \
  --out "$TE_WORK/calls" --merge "$MERGE" --link "$LINK" --min-tail "$MIN_TAIL"
echo "done $(date)"
