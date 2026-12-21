#!/bin/bash
# ---------------------------------------------------------------------------------------------------------------------
# run_all.sh -- submits the whole PT parent vs HiLo k-mer check as a chain of SLURM jobs (01 -> 02 -> 03 array -> 04).
# Run from the repository root on a Hazel login node, after editing pt_kmer_check/config.sh and running
# 00_setup_env.sh once:     bash pt_kmer_check/run_all.sh
# Quick first pass on 500k reads per library:   MAX_READS=500000 bash pt_kmer_check/run_all.sh
# Date: 2026-12-17
# ---------------------------------------------------------------------------------------------------------------------
set -euo pipefail
[ -f pt_kmer_check/config.sh ] || { echo "run from the repository root"; exit 1; }
source pt_kmer_check/config.sh
activate_env
mkdir -p "$WORK" pt_kmer_check/logs
python $SCRIPTS/make_libraries.py "$EXPORT" "$SAMPLES" "$WORK" --per-task "$PER_TASK"
N=$(tail -n +2 "$WORK/libraries.tsv" | cut -f1 | sort -n | tail -1)
E="--export=ALL,ENV=$ENV,WORK=$WORK,EXPORT=$EXPORT,SAMPLES=$SAMPLES,AUDIT=$AUDIT,MAX_READS=$MAX_READS"
j1=$(sbatch --parsable $E pt_kmer_check/batch/01_references.slurm)
j2=$(sbatch --parsable $E --dependency=afterok:$j1 pt_kmer_check/batch/02_parent_kmers.slurm)
j3=$(sbatch --parsable $E --dependency=afterok:$j2 --array=1-"$N" pt_kmer_check/batch/03_classify.slurm)
j4=$(sbatch --parsable $E --dependency=afterok:$j3 pt_kmer_check/batch/04_merge_analyze.slurm)
echo "submitted: 01 $j1 -> 02 $j2 -> 03 $j3 (array 1-$N) -> 04 $j4"
echo "logs: pt_kmer_check/logs/   final output: $WORK/results/ (and results.tar.gz)"
