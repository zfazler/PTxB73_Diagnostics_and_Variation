#!/bin/bash
#SBATCH -J te_04_collect
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH -t 12:00:00
#SBATCH -o pt_3prime_ends/logs/%x_%A_%a.out
#SBATCH -e pt_3prime_ends/logs/%x_%A_%a.err
# ---------------------------------------------------------------------------------------------------------------------
# 04_collect.slurm -- array 1-8 (B73 pools 1-4, PT pools 1-4): where do molecules end in the wide loci?
# Output: $TE_WORK/collected/<genome>_pool<N>.tsv.gz
# Date: 2026-12-22
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source pt_3prime_ends/config.sh
set -euo pipefail
echo "job ${SLURM_JOB_ID:-local} on $(hostname), $(date)"
activate_env
task_input "${SLURM_ARRAY_TASK_ID:?run as an array job}"
[ -s "$TE_WORK/collected/${G}_pool$P.tsv.gz" ] && { echo "exists, skipped"; exit 0; }
python $TE_SCRIPTS/collect_ends.py --genome $G --pool $P --bam "$BAM" --index-dir "$IDX" --loci "$TE_WORK/ref/loci.tsv" \
  --plants "$TE_WORK/ref/plants.tsv" --calls "$EXPORT/individual_call.tsv.gz" --out "$TE_WORK/collected" \
  --tail-min "$TAIL_MIN" --procs "${SLURM_CPUS_PER_TASK:-4}"
