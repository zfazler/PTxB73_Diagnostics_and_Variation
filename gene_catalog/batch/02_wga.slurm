#!/bin/bash
#SBATCH -J gc_02_wga
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 16
#SBATCH --mem=48G
#SBATCH -t 24:00:00
#SBATCH -o gene_catalog/logs/%x_%j.out
#SBATCH -e gene_catalog/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 02_wga.slurm -- whole-genome alignment, one array task per chromosome (task i = row i of chrom_pairs.tsv):
# PT HiLo chromosome (query) against the same B73 v5 chromosome (target), minimap2 -x asm10 with base-level
# alignment (-c --eqx, so the PAF can also go to SyRI later). Primary alignments only.
# The PT chromosome is cut into $WGA_CHUNK-bp pieces first: minimap2 aligns each query sequence in one thread, and a
# whole 200-300 Mb maize chromosome as one query ran out of memory at 64 GB. Piece coordinates are converted back to
# chromosome coordinates in the PAF, so the output is the same as for the whole chromosome, with blocks broken at
# piece boundaries (anchors only need >= MIN_BLOCK bp).
# Output: $GC_WORK/wga/<chrom>.paf.gz
# Run from the repository root:  sbatch --array=1-10 gene_catalog/batch/02_wga.slurm   (or bash gene_catalog/run_all.sh)
# Date: 2026-12-21
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source gene_catalog/config.sh
set -euo pipefail
activate_env
T=${SLURM_CPUS_PER_TASK:-4}
i=${SLURM_ARRAY_TASK_ID:-1}
read -r _ chrom b73 pt < <(awk -v i="$i" -F'\t' '$1 == i' "$GC_WORK/ref/chrom_pairs.tsv")
[ -n "${chrom:-}" ] || { echo "no chromosome pair for task $i"; exit 1; }
mkdir -p "$GC_WORK/wga"
out="$GC_WORK/wga/$chrom.paf.gz"
echo "task $i: PT $pt vs B73 $b73 on $(hostname), $(date)"
if [ ! -s "$out" ]; then
  python $SCRIPTS/chunk_fasta.py "$GC_WORK/ref/chroms/PT_$chrom.fa" "$GC_WORK/wga/PT_$chrom.chunks.fa" --size "$WGA_CHUNK"
  minimap2 -x asm10 -c --eqx --secondary=no -t "$T" "$GC_WORK/ref/chroms/B73_$chrom.fa" \
    "$GC_WORK/wga/PT_$chrom.chunks.fa" \
    | awk 'BEGIN {OFS = "\t"} {n = split($1, a, "@"); off = a[2]; $1 = a[1]; $2 = a[3]; $3 += off; $4 += off; print}' \
    | gzip > "$out.tmp" && mv "$out.tmp" "$out"
  rm -f "$GC_WORK/wga/PT_$chrom.chunks.fa"
fi
zcat "$out" | awk '{n++; a += $11} END {printf "%d alignments, %.1f Mb aligned\n", n, a / 1e6}'
echo "done $(date)"
