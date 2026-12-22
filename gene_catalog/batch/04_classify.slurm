#!/bin/bash
#SBATCH -J gc_04_classify
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 2
#SBATCH --mem=48G
#SBATCH -t 04:00:00
#SBATCH -o gene_catalog/logs/%x_%j.out
#SBATCH -e gene_catalog/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 04_classify.slurm -- the catalog:
#   classify_genes.py     four classes from the alignment, the gene mapping and the pan-gene table
#   expression_check.py   one-parent genes against the B73 checks and the RILs by genotype; matrix representation
#   summarize_catalog.py  tables, figures, report
# Output: $GC_WORK/results/ (catalog.tsv.gz and the summary files; also results.tar.gz)
# Run from the repository root:  sbatch gene_catalog/batch/04_classify.slurm   (or bash gene_catalog/run_all.sh)
# Date: 2026-12-21
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source gene_catalog/config.sh
set -euo pipefail
activate_env
R="$GC_WORK/results"
mkdir -p "$R"
echo "job ${SLURM_JOB_ID:-local} on $(hostname), $(date)"
python $SCRIPTS/classify_genes.py --ref "$GC_WORK/ref" --wga "$GC_WORK/wga" \
  --b73-hits "$GC_WORK/genemap/b73_to_pt.paf.gz" --pt-hits "$GC_WORK/genemap/pt_to_b73.paf.gz" \
  --pangene "$PANGENE" --out "$R" --cov-shared "$COV_SHARED" --id-shared "$ID_SHARED" \
  --cov-absent "$COV_ABSENT" --syn-pad "$SYN_PAD" --min-block "$MIN_BLOCK"
python $SCRIPTS/expression_check.py --catalog "$R/catalog_draft.tsv.gz" --export "$EXPORT" \
  --b73-counts "$B73_COUNTS" --pt-counts "$PT_COUNTS" --kmer-counts "$KMER_COUNTS" --out "$R/catalog.tsv.gz"
python $SCRIPTS/summarize_catalog.py --catalog "$R/catalog.tsv.gz" --blocks "$R/wga_blocks.tsv" \
  --anchors "$R/synteny_anchors.tsv" \
  --inversions "$R/inversions.tsv" --out "$R"
tar -czf "$GC_WORK/results.tar.gz" -C "$GC_WORK" results
ls -lh "$R" "$GC_WORK/results.tar.gz"
echo "done $(date)"
