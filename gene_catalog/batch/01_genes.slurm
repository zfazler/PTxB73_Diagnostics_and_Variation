#!/bin/bash
#SBATCH -J gc_01_genes
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 2
#SBATCH --mem=32G
#SBATCH -t 04:00:00
#SBATCH -o gene_catalog/logs/%x_%j.out
#SBATCH -e gene_catalog/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 01_genes.slurm -- per-gene coding sequences, gene tables, assembly gaps and per-chromosome FASTAs for both genomes
# (scripts/prepare_genes.py). Reuses the uncompressed genomes from pt_kmer_check ($PTK_WORK/ref) when present.
# Output: $GC_WORK/ref/{B73,PT}_genes.{tsv,fa}, {B73,PT}_gaps.bed, chroms/, chrom_pairs.tsv
# Run from the repository root:  sbatch gene_catalog/batch/01_genes.slurm   (or bash gene_catalog/run_all.sh)
# Date: 2026-12-21
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source gene_catalog/config.sh
set -euo pipefail
activate_env
echo "job ${SLURM_JOB_ID:-local} on $(hostname), $(date); GC_WORK=$GC_WORK"
mkdir -p "$GC_WORK/ref"
for f in "$B73_GFF" "$PT_GFF"; do [ -s "$f" ] || { echo "missing input: $f (edit gene_catalog/config.sh)"; exit 1; }; done

# uncompressed genomes: reuse pt_kmer_check's copies, else make them here
for P in B73 PT; do
  src=$([ $P = B73 ] && echo "$B73_FA" || echo "$PT_FA")
  if [ -s "$PTK_WORK/ref/$P.fa" ]; then ln -sf "$PTK_WORK/ref/$P.fa" "$GC_WORK/ref/$P.fa"
    [ -s "$PTK_WORK/ref/$P.fa.fai" ] && ln -sf "$PTK_WORK/ref/$P.fa.fai" "$GC_WORK/ref/$P.fa.fai"
  elif [ ! -s "$GC_WORK/ref/$P.fa" ]; then
    case "$src" in *.gz) zcat "$src" > "$GC_WORK/ref/$P.fa.tmp" && mv "$GC_WORK/ref/$P.fa.tmp" "$GC_WORK/ref/$P.fa" ;;
                     *) ln -sf "$src" "$GC_WORK/ref/$P.fa" ;; esac
  fi
done
[ -s "$GC_WORK/ref/chrom_pairs.tsv" ] || python $SCRIPTS/prepare_genes.py --b73-fa "$GC_WORK/ref/B73.fa" \
  --b73-gff "$B73_GFF" --pt-fa "$GC_WORK/ref/PT.fa" --pt-gff "$PT_GFF" --out "$GC_WORK/ref" --gap-n "$GAP_N"
cat "$GC_WORK/ref/chrom_pairs.tsv"
echo "done $(date)"
