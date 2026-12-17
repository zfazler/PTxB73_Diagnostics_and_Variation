#!/bin/bash
# Runs the whole chain on synthetic data without SLURM (needs kmc and the Python packages on PATH).
#   bash pt_kmer_check/tests/run_toy.sh [OUT_DIR] [FRAC]      from the repository root
# FRAC = how much the true PT parent differs from HiLo, as a fraction of B73-HiLo divergence (0 = HiLo is the parent).
set -euo pipefail
O=${1:-/tmp/ptk_toy}; FRAC=${2:-0.5}
python pt_kmer_check/tests/make_toy_data.py "$O/data" --frac "$FRAC"
D=$O/data
export ENV=none WORK=$O/work EXPORT=$D/export SAMPLES=$D/samples.tsv AUDIT=$D/projection_audit.tsv
export B73_FA=$D/B73.fa B73_GFF=$D/B73.gff3 PT_FA=$D/PT.fa PT_GFF=$D/PT.gff3 PER_TASK=4
source pt_kmer_check/config.sh
python $SCRIPTS/make_libraries.py "$EXPORT" "$SAMPLES" "$WORK" --per-task "$PER_TASK"
bash pt_kmer_check/01_references.slurm
bash pt_kmer_check/02_read_kmers.slurm
N=$(tail -n +2 "$WORK/libraries.tsv" | cut -f1 | sort -n | tail -1)
for t in $(seq 1 "$N"); do SLURM_ARRAY_TASK_ID=$t bash pt_kmer_check/03_classify.slurm; done
bash pt_kmer_check/04_merge_analyze.slurm
