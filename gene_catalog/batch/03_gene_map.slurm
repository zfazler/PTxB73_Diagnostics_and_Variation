#!/bin/bash
#SBATCH -J gc_03_genemap
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH -o gene_catalog/logs/%x_%j.out
#SBATCH -e gene_catalog/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 03_gene_map.slurm -- each gene's coding sequence spliced-aligned to the whole other genome (minimap2 -x splice,
# forward strand only, up to 20 hits per gene): B73 genes -> PT genome and PT genes -> B73 genome.
# Output: $GC_WORK/genemap/b73_to_pt.paf.gz, pt_to_b73.paf.gz
# Run from the repository root:  sbatch gene_catalog/batch/03_gene_map.slurm   (or bash gene_catalog/run_all.sh)
# Date: 2026-12-21
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source gene_catalog/config.sh
set -euo pipefail
activate_env
T=${SLURM_CPUS_PER_TASK:-4}
mkdir -p "$GC_WORK/genemap"
echo "job ${SLURM_JOB_ID:-local} on $(hostname), $(date)"
for pair in "B73 PT b73_to_pt" "PT B73 pt_to_b73"; do
  set -- $pair
  out="$GC_WORK/genemap/$3.paf.gz"
  if [ ! -s "$out" ]; then
    minimap2 -x splice -uf -c -N 20 -p 0.5 --secondary=yes -t "$T" "$GC_WORK/ref/$2.fa" "$GC_WORK/ref/$1_genes.fa" \
      | gzip > "$out.tmp" && mv "$out.tmp" "$out"
  fi
  echo "$3: $(zcat "$out" | wc -l) hits for $(zcat "$out" | cut -f1 | sort -u | wc -l) genes"
done
echo "done $(date)"
