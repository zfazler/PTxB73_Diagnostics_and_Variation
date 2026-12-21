#!/bin/bash
# ---------------------------------------------------------------------------------------------------------------------
# run_all.sh -- submits the eQTL rerun as SLURM jobs. Run from the repository root on a Hazel login node:
#   bash eqtl_kmer/run_all.sh
#   01  count the NIL / NIL-DH libraries with the count_bias shared k-mer index (array; skipped when none are missing)
#   02  add them to the shared matrix; build eQTL inputs for kmer_shared and star_b73 on the same plants
#   03  original scan (08b_eqtl_scan.py) on each matrix (array of 2)
#   04  compare the runs (cis direction by divergence, eGene agreement, trans, hotspots)
# Without the extra libraries (RILs only):   SKIP_EXTRA=1 bash eqtl_kmer/run_all.sh
# Date: 2026-12-21
# ---------------------------------------------------------------------------------------------------------------------
set -euo pipefail
[ -f eqtl_kmer/config.sh ] || { echo "run from the repository root"; exit 1; }
source eqtl_kmer/config.sh
activate_env
[ -s "$SCAN_SCRIPT" ] || { echo "no scan script at $SCAN_SCRIPT: run bash eqtl_kmer/00_setup_env.sh first"; exit 1; }
mkdir -p "$EQ_WORK" eqtl_kmer/logs
E="--export=ALL,EQ_WORK=$EQ_WORK,CB_WORK=$CB_WORK,PLANT_META=$PLANT_META,SKIP_EXTRA=${SKIP_EXTRA:-0}"
dep=""
rm -f "$EQ_WORK/extra_libraries.tsv"
if [ "${SKIP_EXTRA:-0}" != 1 ]; then
  python $EQ_SCRIPTS/make_extra_libraries.py --export "$EXPORT" --samples "$SAMPLES" --vcf-key "$VCF_DIR/sample_key.tsv" \
    --matrix "$KMER_COUNTS" --out "$EQ_WORK" --per-task "$PER_TASK_EXTRA" || true
fi
if [ -s "$EQ_WORK/extra_libraries.tsv" ]; then
  N=$(tail -n +2 "$EQ_WORK/extra_libraries.tsv" | cut -f1 | sort -n | tail -1)
  j1=$(sbatch --parsable "$E" --array=1-"$N" eqtl_kmer/batch/01_count_extra.slurm)
  dep="--dependency=afterok:$j1"; echo "01 count extra libraries: $j1 (array 1-$N)"
fi
j2=$(sbatch --parsable "$E" $dep eqtl_kmer/batch/02_build_inputs.slurm)
j3=$(sbatch --parsable "$E" --dependency=afterok:$j2 --array=1-2 eqtl_kmer/batch/03_scan.slurm)
j4=$(sbatch --parsable "$E" --dependency=afterok:$j3 eqtl_kmer/batch/04_compare.slurm)
echo "02 build inputs: $j2 -> 03 scans: $j3 (array 1-2) -> 04 compare: $j4"
echo "logs: eqtl_kmer/logs/   results: $EQ_WORK/results/"
