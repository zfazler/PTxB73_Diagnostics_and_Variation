#!/bin/bash
#SBATCH -J cb_00_split
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 1
#SBATCH --mem=32G
#SBATCH -t 02:00:00
#SBATCH -o count_bias/logs/%x_%j.out
#SBATCH -e count_bias/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 00_split_existing.slurm -- step 1: genotype split of the existing count matrices (EXISTING in config.sh).
#   genotype_split.py  per gene: PT/PT vs B73/B73 plants (dkHMM call at that gene), B73/B73 vs B73 checks
#   compare_bias.py    the split against 3' divergence, for every existing matrix side by side
# Output: $WORK/split/<name>.genes.tsv.gz and $WORK/results/existing/ (count_bias.png/.pdf, bias_bins.tsv,
#         bias_tests.tsv, bias_genes.tsv.gz, count_bias_report.txt)
# Run from the repository root:  sbatch count_bias/batch/00_split_existing.slurm   (or bash count_bias/run_all.sh)
# Date: 2026-12-17
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source count_bias/config.sh
set -euo pipefail
activate_env
WD=$(windows_dir)
[ -s "$WD/gene_windows.tsv" ] || { echo "missing $WD/gene_windows.tsv: run pt_kmer_check 01 or count_bias 01"; exit 1; }
mkdir -p "$WORK/split" "$WORK/results/existing"
tabs=()
for nv in $EXISTING; do
  name=${nv%%=*}; f=${nv#*=}; md=()
  case "$f" in *::*) md=(--metadata "${f#*::}"); f=${f%%::*} ;; esac
  [ -s "$f" ] || { echo "skipping $name: $f not found"; continue; }
  python $SCRIPTS/genotype_split.py --counts "$f" --export "$EXPORT" "${md[@]}" \
    --windows "$WD/gene_windows.tsv" --norm "$NORM" --name "$name" --out "$WORK/split/$name.genes.tsv.gz"
  tabs+=("$name=$WORK/split/$name.genes.tsv.gz")
done
[ ${#tabs[@]} -gt 0 ] || { echo "no existing matrices found; check EXISTING in count_bias/config.sh"; exit 1; }
python $SCRIPTS/compare_bias.py "${tabs[@]}" --min-umis "$MIN_UMIS" --out "$WORK/results/existing"
echo "done $(date)"
