#!/bin/bash
#SBATCH -J eqm_01_genoprob
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -o eqtl_map/logs/%x_%j.out
#SBATCH -e eqtl_map/logs/%x_%j.err
# Genotype calls of the scan plants at the map markers, then P(genotype) every $STEP cM with R/qtl.
cd "${SLURM_SUBMIT_DIR:-.}"
source eqtl_map/config.sh
set -euo pipefail
activate_env
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
mkdir -p "$EM_WORK/geno"
python $EM_SCRIPTS/make_calls.py --inputs "$EQ_WORK/inputs/$RUN/eqtl_inputs.npz" --vcf "$VCF_DIR/b73_x_pt_rils_nils_dh.vcf.gz" \
  --map "$MAP" --out "$EM_WORK/geno"
"$RSCRIPT" $EM_SCRIPTS/genoprob.R "$EM_WORK/geno" "$STEP"
echo "done $(date)"
