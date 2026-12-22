#!/bin/bash
#SBATCH -J te_01_loci
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 04:00:00
#SBATCH -o pt_3prime_ends/logs/%x_%j.out
#SBATCH -e pt_3prime_ends/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 01_loci.slurm -- the same wide 3' locus of every gene in B73 and PT, their pairwise alignments, plant table, PT GTF
# Output: $TE_WORK/ref/{loci.tsv, B73_loci.fa, PT_loci.fa, loci.paf, plants.tsv, PT.gtf}
# Date: 2026-12-22
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source pt_3prime_ends/config.sh
set -euo pipefail
echo "job ${SLURM_JOB_ID:-local} on $(hostname), $(date)"
activate_env
R=$TE_WORK/ref; mkdir -p "$R"
python $TE_SCRIPTS/make_loci.py --b73-fa "$GC_WORK/ref/B73.fa" --b73-gff "$B73_GFF" --pt-fa "$GC_WORK/ref/PT.fa" --pt-gff "$PT_GFF" \
  --b73-genes "$GC_WORK/ref/B73_genes.tsv" --pt-genes "$GC_WORK/ref/PT_genes.tsv" --hits "$GC_WORK/genemap/b73_to_pt.paf.gz" \
  --windows "$(windows_dir)/gene_windows.tsv" --barcode-maps "$BARCODE_MAPS" --plant-meta "$PLANT_META" --units "$EXPORT/units.tsv" --out "$R"
# every B73 locus against all PT loci; only the alignments of a gene to itself are kept
minimap2 -x asm20 -c --eqx --for-only -s 40 -N 50 -p 0.1 --secondary=yes -t "${SLURM_CPUS_PER_TASK:-4}" "$R/PT_loci.fa" "$R/B73_loci.fa" \
  | awk '$1 == $6' > "$R/loci.paf.tmp" && mv "$R/loci.paf.tmp" "$R/loci.paf"
echo "genes with aligned loci: $(cut -f1 "$R/loci.paf" | sort -u | wc -l) of $(($(wc -l < "$R/loci.tsv") - 1))"
echo "done $(date)"
