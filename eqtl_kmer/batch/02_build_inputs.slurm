#!/bin/bash
#SBATCH -J eqk_02_inputs
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 2
#SBATCH --mem=32G
#SBATCH -t 03:00:00
#SBATCH -o eqtl_kmer/logs/%x_%j.out
#SBATCH -e eqtl_kmer/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 02_build_inputs.slurm
#   merge_extra.py   shared k-mer matrix + the extra libraries -> $EQ_WORK/matrices/counts_shared_plus.tsv.gz
#   build_inputs.py  filterByExpr, TMM, log-CPM, M5 nuisance removal, rank-INT, 1-Mb markers, kinship, covariates
#                    for kmer_shared and star_b73 on the same plants -> $EQ_WORK/inputs/<name>/eqtl_inputs.npz
# Run from the repository root:  sbatch eqtl_kmer/batch/02_build_inputs.slurm
# Date: 2026-12-21
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source eqtl_kmer/config.sh
set -euo pipefail
activate_env
mkdir -p "$EQ_WORK/matrices" "$EQ_WORK/inputs"
python $EQ_SCRIPTS/merge_extra.py --matrix "$KMER_COUNTS" --libraries "$EQ_WORK/extra_libraries.tsv" \
  --counts "$EQ_WORK/counts_extra" --out "$EQ_WORK/matrices/counts_shared_plus.tsv.gz"
python $EQ_SCRIPTS/build_inputs.py --meta "$PLANT_META" --vcf-dir "$VCF_DIR" --out "$EQ_WORK/inputs" \
  --min-count "$MIN_COUNT" --orig-ml "$ORIG_ML" --check star_b73 \
  kmer_shared="$EQ_WORK/matrices/counts_shared_plus.tsv.gz" star_b73="$STAR_COUNTS"
echo "done $(date)"
