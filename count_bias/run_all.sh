#!/bin/bash
# ---------------------------------------------------------------------------------------------------------------------
# run_all.sh -- submits the count-bias check as SLURM jobs. Run from the repository root on a Hazel login node:
#   bash count_bias/run_all.sh
#   00  genotype split of the existing matrices (minutes; starts at once when gene windows exist)
#   01  shared k-mer index -> 02 count reads (array) -> 03 merge, genotype split and comparison of all tables
# Quick first pass on 500k reads per library:   MAX_READS=500000 bash count_bias/run_all.sh
# Only the genotype split of the existing matrices:   ONLY_EXISTING=1 bash count_bias/run_all.sh
# Date: 2026-12-17
# ---------------------------------------------------------------------------------------------------------------------
set -euo pipefail
[ -f count_bias/config.sh ] || { echo "run from the repository root"; exit 1; }
source count_bias/config.sh
activate_env
mkdir -p "$WORK" count_bias/logs
E="--export=ALL,ENV=$ENV,WORK=$WORK,EXPORT=$EXPORT,SAMPLES=$SAMPLES,AUDIT=$AUDIT,PTK_WORK=$PTK_WORK,MAX_READS=$MAX_READS"
WD=$(windows_dir)
if [ "$WD" = "$PTK_WORK/ref" ]; then
  echo "gene windows: reusing $WD"
  j0=$(sbatch --parsable "$E" count_bias/batch/00_split_existing.slurm)
  [ "${ONLY_EXISTING:-0}" = 1 ] && { echo "submitted: 00 $j0"; exit 0; }
  j1=$(sbatch --parsable "$E" count_bias/batch/01_index.slurm)
else
  echo "gene windows: not found in $PTK_WORK/ref; step 01 builds them in $WORK/ref"
  j1=$(sbatch --parsable "$E" count_bias/batch/01_index.slurm)
  j0=$(sbatch --parsable "$E" --dependency=afterok:$j1 count_bias/batch/00_split_existing.slurm)
  [ "${ONLY_EXISTING:-0}" = 1 ] && { echo "submitted: 01 $j1 -> 00 $j0"; exit 0; }
fi
python $PTK_SCRIPTS/make_libraries.py "$EXPORT" "$SAMPLES" "$WORK" --per-task "$PER_TASK"
N=$(tail -n +2 "$WORK/libraries.tsv" | cut -f1 | sort -n | tail -1)
j2=$(sbatch --parsable "$E" --dependency=afterok:$j1 --array=1-"$N" count_bias/batch/02_count.slurm)
j3=$(sbatch --parsable "$E" --dependency=afterok:$j2,afterany:$j0 count_bias/batch/03_merge_compare.slurm)
echo "submitted: 00 $j0; 01 $j1 -> 02 $j2 (array 1-$N) -> 03 $j3"
echo "logs: count_bias/logs/   results: $WORK/results/"
