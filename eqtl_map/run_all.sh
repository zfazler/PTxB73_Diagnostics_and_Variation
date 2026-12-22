#!/bin/bash
# ---------------------------------------------------------------------------------------------------------------------
# run_all.sh -- submits the genetic-map eQTL scan. Run from the repository root on a login node:
#   bash eqtl_map/run_all.sh
#   01  genotype probabilities every 1 cM on the genetic map (R/qtl calc.genoprob)
#   02  cis/trans scan on those positions, support intervals, hotspots per cM
#   03  comparison with the 1-Mb scan of eqtl_kmer, figure, results.tar.gz
# ---------------------------------------------------------------------------------------------------------------------
set -euo pipefail
[ -f eqtl_map/config.sh ] || { echo "run from the repository root"; exit 1; }
source eqtl_map/config.sh
mkdir -p "$EM_WORK" eqtl_map/logs
j1=$(sbatch --parsable --export=ALL eqtl_map/batch/01_genoprob.slurm)
j2=$(sbatch --parsable --export=ALL --dependency=afterok:"$j1" eqtl_map/batch/02_scan.slurm)
j3=$(sbatch --parsable --export=ALL --dependency=afterok:"$j2" eqtl_map/batch/03_compare.slurm)
echo "01 genoprob: $j1 -> 02 scan: $j2 -> 03 compare: $j3"
echo "logs: eqtl_map/logs/   results: $EM_WORK/results/"
