#!/bin/bash
#SBATCH -J te_02_index
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 12
#SBATCH --mem=100G
#SBATCH -t 06:00:00
#SBATCH -o pt_3prime_ends/logs/%x_%j.out
#SBATCH -e pt_3prime_ends/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 02_star_index.slurm -- STAR index of PT HiLo alone, with its own gene models (skipped when it exists)
# Output: $TE_WORK/ref/STAR_PT
# Date: 2026-12-22
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source pt_3prime_ends/config.sh
set -euo pipefail
echo "job ${SLURM_JOB_ID:-local} on $(hostname), $(date)"
I=$TE_WORK/ref/STAR_PT
[ -e "$I/done" ] && { echo "index exists"; exit 0; }
mkdir -p "$I"
"$STAR_ENV/bin/STAR" --runMode genomeGenerate --runThreadN "${SLURM_CPUS_PER_TASK:-4}" --genomeDir "$I" --genomeFastaFiles "$GC_WORK/ref/PT.fa" \
  --sjdbGTFfile "$TE_WORK/ref/PT.gtf" --sjdbOverhang 149 --genomeSAindexNbases "${SA_NBASES:-14}" --limitGenomeGenerateRAM 95000000000 --outFileNamePrefix "$I/"
touch "$I/done"; du -sh "$I"; echo "done $(date)"
