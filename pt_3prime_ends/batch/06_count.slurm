#!/bin/bash
#SBATCH -J te_06_count
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 4
#SBATCH --mem=48G
#SBATCH -t 16:00:00
#SBATCH -o pt_3prime_ends/logs/%x_%A_%a.out
#SBATCH -e pt_3prime_ends/logs/%x_%A_%a.err
# ---------------------------------------------------------------------------------------------------------------------
# 06_count.slurm -- array 1-8: molecules per gene and plant on the genome of the plant's own allele, and the share of them
# that the earlier counting methods see
# Output: $TE_WORK/counts/<genome>_pool<N>.{counts,capture}.tsv.gz
# Date: 2026-12-22
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source pt_3prime_ends/config.sh
set -euo pipefail
echo "job ${SLURM_JOB_ID:-local} on $(hostname), $(date)"
activate_env
task_input "${SLURM_ARRAY_TASK_ID:?run as an array job}"
[ -s "$TE_WORK/counts/${G}_pool$P.capture.tsv.gz" ] && [ "$TE_WORK/counts/${G}_pool$P.capture.tsv.gz" -nt "$TE_WORK/calls/regions.tsv" ] && { echo "exists, skipped"; exit 0; }
python $TE_SCRIPTS/count_regions.py --genome $G --pool $P --bam "$BAM" --index-dir "$IDX" --regions "$TE_WORK/calls/regions.tsv" \
  --plants "$TE_WORK/ref/plants.tsv" --calls "$EXPORT/individual_call.tsv.gz" --index "$CB_WORK/index/shared_index.npz" \
  --out "$TE_WORK/counts" --procs "${SLURM_CPUS_PER_TASK:-4}" --k "$K" --hp "$HP" --polya "$POLYA" --min-hits "$MIN_HITS" --min-frac "$MIN_FRAC"
