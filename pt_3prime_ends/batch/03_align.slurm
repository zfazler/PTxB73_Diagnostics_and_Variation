#!/bin/bash
#SBATCH -J te_03_align
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 12
#SBATCH --mem=90G
#SBATCH -t 16:00:00
#SBATCH -o pt_3prime_ends/logs/%x_%A_%a.out
#SBATCH -e pt_3prime_ends/logs/%x_%A_%a.err
# ---------------------------------------------------------------------------------------------------------------------
# 03_align.slurm -- array 1-8. Tasks 1-4 index the existing B73-only BAMs (the index goes to scratch, the BAM folder is
# not touched). Tasks 5-8 align pools 1-4 to PT HiLo with the settings of the B73-only run (PTxB73xBRBseq
# scripts/03_STARsolo_per_pool.sh), so that the two genomes are treated alike. Unmapped reads are not written (disk).
# Output: $TE_WORK/bam_index/{B73,PT}/pool_N.bai, $TE_WORK/star_pt/pool_N/
# Date: 2026-12-22
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source pt_3prime_ends/config.sh
set -euo pipefail
echo "job ${SLURM_JOB_ID:-local} on $(hostname), $(date)"
task_input "${SLURM_ARRAY_TASK_ID:?run as an array job}"
T=${SLURM_CPUS_PER_TASK:-4}
if [ "$G" = PT ] && [ ! -e "$TE_WORK/star_pt/pool_$P/done" ]; then
  O=$TE_WORK/star_pt/pool_$P; mkdir -p "$O"
  "$STAR_ENV/bin/STAR" --runMode alignReads --runThreadN "$T" --genomeDir "$TE_WORK/ref/STAR_PT" \
    --readFilesIn "$BRB/trimmed/pool_${P}_R2.fastq.gz" "$BRB/trimmed/pool_${P}_R1.fastq.gz" --readFilesCommand zcat \
    --soloType CB_UMI_Simple --soloCBwhitelist "$BRB/data/starsolo/barcode_whitelist.txt" \
    --soloCBstart 1 --soloCBlen 14 --soloUMIstart 15 --soloUMIlen 14 --soloBarcodeReadLength 0 --soloCBmatchWLtype 1MM \
    --soloUMIdedup 1MM_Directional NoDedup --soloStrand Forward --soloCellFilter None --clipAdapterType CellRanger4 \
    --outFilterMultimapNmax 1 --outFilterIntronMotifs None --outSAMmapqUnique 60 --outSAMmultNmax 1 \
    --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 2 --outBAMsortingBinsN 50 \
    --outSAMattributes NH HI nM AS CR UR CB UB GX GN sS sQ sM --limitBAMsortRAM 50000000000 --outFileNamePrefix "$O/"
  touch "$O/done"
  grep -E "Number of input reads|Uniquely mapped reads %|too many loci|too short" "$O/Log.final.out"
fi
activate_env
mkdir -p "$IDX"
if [ ! -s "$IDX/pool_$P.bai" ]; then
  python - "$BAM" "$IDX/pool_$P.bai" "$T" <<'PY'
import sys, os, pysam
bam, out, t = sys.argv[1:]
pysam.index('-@', t, '-o', out + '.tmp', bam)
os.replace(out + '.tmp', out)
PY
fi
echo "$G pool $P ready; done $(date)"
