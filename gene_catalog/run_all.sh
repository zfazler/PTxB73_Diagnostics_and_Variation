#!/bin/bash
# ---------------------------------------------------------------------------------------------------------------------
# run_all.sh -- submits the gene-content catalog as a chain of SLURM jobs. Run from the repository root on a Hazel
# login node, after bash gene_catalog/00_setup_env.sh once:     bash gene_catalog/run_all.sh
#   01 gene tables and sequences -> 02 whole-genome alignment (array, one task per chromosome)
#                                -> 03 gene-to-genome mapping            -> 04 classes, expression check, report
# The pan-gene table is downloaded here (login node) if it is missing.
# Date: 2026-12-21
# ---------------------------------------------------------------------------------------------------------------------
set -euo pipefail
[ -f gene_catalog/config.sh ] || { echo "run from the repository root"; exit 1; }
source gene_catalog/config.sh
mkdir -p "$GC_WORK" gene_catalog/logs
if [ "$PANGENE" != none ] && [ ! -s "$PANGENE" ]; then
  mkdir -p "$(dirname "$PANGENE")"
  echo "downloading $PANGENE_URL"
  wget -q -O "$PANGENE.tmp" "$PANGENE_URL" && mv "$PANGENE.tmp" "$PANGENE" \
    || { rm -f "$PANGENE.tmp"; echo "WARNING: pan-gene download failed; the catalog runs without it (PANGENE=none)"; \
         PANGENE=none; }
fi
E="--export=ALL,ENV=$ENV,GC_WORK=$GC_WORK,PANGENE=$PANGENE"
j1=$(sbatch --parsable "$E" gene_catalog/batch/01_genes.slurm)
j2=$(sbatch --parsable "$E" --dependency=afterok:$j1 --array=1-10 gene_catalog/batch/02_wga.slurm)
j3=$(sbatch --parsable "$E" --dependency=afterok:$j1 gene_catalog/batch/03_gene_map.slurm)
j4=$(sbatch --parsable "$E" --dependency=afterok:$j2:$j3 gene_catalog/batch/04_classify.slurm)
echo "submitted: 01 $j1 -> 02 $j2 (array 1-10) + 03 $j3 -> 04 $j4"
echo "logs: gene_catalog/logs/   results: $GC_WORK/results/ (and results.tar.gz)"
