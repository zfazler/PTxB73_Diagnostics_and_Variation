#!/bin/bash
#SBATCH -J ptk_02_parents
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 08:00:00
#SBATCH -o pt_kmer_check/logs/%x_%j.out
#SBATCH -e pt_kmer_check/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 02_parent_kmers.slurm -- parent k-mer sets as sorted arrays for step 03
#   $WORK/sets/B73.npy   every canonical 31-mer of B73 v5 (genome + spliced transcripts), ~0.8 billion, ~6.6 GB
#   $WORK/sets/PT.npy    the same for PT HiLo
# Each KMC database from step 01 is dumped sorted (temporary text file, ~30 GB) and streamed into a .npy.
# Run from the repository root after 01:  sbatch pt_kmer_check/batch/02_parent_kmers.slurm
# Date: 2026-12-18
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source pt_kmer_check/config.sh
set -euo pipefail
activate_env
T=${SLURM_CPUS_PER_TASK:-4}
echo "job ${SLURM_JOB_ID:-local} on $(hostname), $(date)"
K_DB=${WORK:?}/kmc; S=${WORK:?}/sets; mkdir -p "$S"
for P in B73 PT; do
  [ -s "$K_DB/$P.kmc_suf" ] || { echo "missing $K_DB/$P: run 01 first"; exit 1; }
  if [ ! -s "$S/$P.npy" ]; then
    n=$(kmc_tools info "$K_DB/$P" | awk -F: '/total k-mers/{gsub(/ /,"",$2); print $2}')
    echo "$P: $n k-mers"
    kmc_tools -t"$T" transform "$K_DB/$P" dump -s "$S/$P.txt"
    python $SCRIPTS/kmc_dump_to_npy.py "$S/$P.txt" "$S/$P.npy" --n "$n" --k "$K"
    rm -f "${S:?}/${P:?}.txt"
  fi
done
ls -la "$S"
echo "done $(date)"
