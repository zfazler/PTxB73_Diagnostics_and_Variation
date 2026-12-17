#!/bin/bash
#SBATCH -J ptk_02_reads
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 16
#SBATCH --mem=96G
#SBATCH -t 12:00:00
#SBATCH -o pt_kmer_check/logs/%x_%j.out
#SBATCH -e pt_kmer_check/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 02_read_kmers.slurm -- k-mers of all RNA reads, split by parent
#   reads    31-mers seen >= MIN_COUNT times across all libraries in libraries.tsv ("solid"; one-off sequencing
#            errors drop out here)
#   b73only  solid read k-mers in B73 (genome or transcripts) and not in PT HiLo
#   ptonly   solid read k-mers in PT HiLo and not in B73
#   neither  solid read k-mers in neither parent
# Each set is dumped and converted to a sorted .npy of canonical codes for step 3 ($WORK/sets/).
# Run from the repository root after 01:  sbatch pt_kmer_check/batch/02_read_kmers.slurm
# Date: 2026-12-17
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source pt_kmer_check/config.sh
set -euo pipefail
activate_env
T=${SLURM_CPUS_PER_TASK:-4}
MEMG=$(( ${SLURM_MEM_PER_NODE:-16000} / 1024 - 8 )); [ "$MEMG" -ge 4 ] || MEMG=4
echo "job ${SLURM_JOB_ID:-local} on $(hostname), $(date)"
K_DB=${WORK:?}/kmc; S=${WORK:?}/sets; mkdir -p "$S" "$WORK/tmp"
[ -s "$WORK/fastq_list.txt" ] || { echo "no $WORK/fastq_list.txt: run make_libraries.py (run_all.sh does)"; exit 1; }
for P in B73 PT; do [ -s "$K_DB/$P.kmc_suf" ] || { echo "missing $K_DB/$P: run 01 first"; exit 1; }; done

[ -s "$K_DB/reads.kmc_suf" ] || kmc -k"$K" -ci"$MIN_COUNT" -cs65535 -fq -t"$T" -m"$MEMG" \
  @"$WORK/fastq_list.txt" "$K_DB/reads" "$WORK/tmp"
kt() { kmc_tools -t"$T" "$@"; }
kt simple "$K_DB/reads" -ci1 "$K_DB/B73" -ci1 intersect "$K_DB/solid_B73" -ocleft
kt simple "$K_DB/reads" -ci1 "$K_DB/PT"  -ci1 intersect "$K_DB/solid_PT"  -ocleft
kt simple "$K_DB/solid_B73" -ci1 "$K_DB/PT"  -ci1 kmers_subtract "$K_DB/b73only"
kt simple "$K_DB/solid_PT"  -ci1 "$K_DB/B73" -ci1 kmers_subtract "$K_DB/ptonly"
kt simple "$K_DB/reads" -ci1 "$K_DB/B73" -ci1 kmers_subtract "$K_DB/not_B73"
kt simple "$K_DB/not_B73" -ci1 "$K_DB/PT" -ci1 kmers_subtract "$K_DB/neither"

for n in b73only ptonly neither; do
  kt transform "$K_DB/$n" -ci1 dump "$S/$n.txt"
  python $SCRIPTS/kmc_dump_to_npy.py "$S/$n.txt" "$S/$n.npy" --k "$K"
  rm -f "${S:?}/${n:?}.txt"
done
{ echo -e "set\tkmers"
  for n in reads solid_B73 solid_PT b73only ptonly neither; do
    echo -e "$n\t$(kmc_tools info "$K_DB/$n" | awk -F: '/total k-mers/{gsub(/ /,"",$2); print $2}')"
  done; } | tee "$S/set_sizes.tsv"
rm -f "${K_DB:?}/not_B73.kmc_pre" "${K_DB:?}/not_B73.kmc_suf"
echo "done $(date)"
