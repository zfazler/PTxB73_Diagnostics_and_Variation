#!/bin/bash
#SBATCH -J cb_03_merge
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 1
#SBATCH --mem=32G
#SBATCH -t 03:00:00
#SBATCH -o count_bias/logs/%x_%j.out
#SBATCH -e count_bias/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 03_merge_compare.slurm -- step 2 results
#   merge_counts.py    gene x unit UMI matrices per mode ($WORK/matrices/counts_{shared,b73,pt,union}.tsv.gz)
#   genotype_split.py  on each k-mer matrix ($WORK/split/kmer_<mode>.genes.tsv.gz)
#   compare_bias.py    results/kmer_modes/  the four k-mer modes (same reads; reference: b73)
#                      results/all_tables/  existing STARsolo matrices + k-mer b73 + shared (reference: first of EXISTING)
# Run from the repository root after 02 (and 00):  sbatch count_bias/batch/03_merge_compare.slurm
# Date: 2026-12-17
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source count_bias/config.sh
set -euo pipefail
activate_env
WD=$(windows_dir)
M=$WORK/matrices; mkdir -p "$M" "$WORK/split" "$WORK/results"
python $SCRIPTS/merge_counts.py --libraries "$WORK/libraries.tsv" --counts "$WORK/counts" \
  --gene-kmers "$WORK/index/gene_kmers.tsv" --windows "$WD/gene_windows.tsv" --out "$M"
for m in b73 pt union shared; do
  python $SCRIPTS/genotype_split.py --counts "$M/counts_$m.tsv.gz" --layout genes_x_units --export "$EXPORT" \
    --windows "$WD/gene_windows.tsv" --norm "$NORM" --name "kmer_$m" --out "$WORK/split/kmer_$m.genes.tsv.gz"
done
S=$WORK/split
python $SCRIPTS/compare_bias.py kmer_b73=$S/kmer_b73.genes.tsv.gz kmer_pt=$S/kmer_pt.genes.tsv.gz \
  kmer_union=$S/kmer_union.genes.tsv.gz kmer_shared=$S/kmer_shared.genes.tsv.gz \
  --min-umis "$MIN_UMIS" --out "$WORK/results/kmer_modes"
tabs=()
for nv in $EXISTING; do name=${nv%%=*}; [ -s "$S/$name.genes.tsv.gz" ] && tabs+=("$name=$S/$name.genes.tsv.gz"); done
tabs+=("kmer_b73=$S/kmer_b73.genes.tsv.gz" "kmer_shared=$S/kmer_shared.genes.tsv.gz")
python $SCRIPTS/compare_bias.py "${tabs[@]}" --min-umis "$MIN_UMIS" --out "$WORK/results/all_tables"
cp "$M/library_summary.tsv" "$M/gene_info.tsv" "$WORK/results/"
echo "allele-agnostic matrix: $M/counts_shared.tsv.gz"; echo "results: $WORK/results/"; echo "done $(date)"
