#!/bin/bash
#SBATCH -J te_07_compare
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 1
#SBATCH --mem=24G
#SBATCH -t 02:00:00
#SBATCH -o pt_3prime_ends/logs/%x_%j.out
#SBATCH -e pt_3prime_ends/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 07_compare.slurm -- own-genome matrix, genotype split, and the tests of whether 3' ends explain the PT-lower excess
# Output: $TE_WORK/results/, and $TE_WORK/pt_3prime_ends_results.tar.gz for copying off Hazel;
# a copy of the results goes to pt_3prime_ends/results/ in the repository, to be committed
# Date: 2026-12-22
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source pt_3prime_ends/config.sh
set -euo pipefail
echo "job ${SLURM_JOB_ID:-local} on $(hostname), $(date)"
activate_env
O=$TE_WORK/results; WD=$(windows_dir); mkdir -p "$O"
python $TE_SCRIPTS/merge_own_genome.py "$TE_WORK/counts" "$TE_WORK/matrices"
python $CB_SCRIPTS/genotype_split.py --counts "$TE_WORK/matrices/counts_own_genome.tsv.gz" --layout genes_x_units --export "$EXPORT" \
  --windows "$WD/gene_windows.tsv" --norm "$NORM" --name own_genome --out "$TE_WORK/matrices/own_genome.genes.tsv.gz"
S=$CB_WORK/split
python $TE_SCRIPTS/compare_ends.py --ends "$TE_WORK/calls/ends.tsv.gz" --capture "$TE_WORK/matrices/capture.tsv.gz" \
  --windows "$WD/gene_windows.tsv" --gene-kmers "$CB_WORK/index/gene_kmers.tsv" \
  --eqtl kmer_shared="$EQ_WORK/scans/kmer_shared/cis_eqtl.tsv" star_b73="$EQ_WORK/scans/star_b73/cis_eqtl.tsv" \
  --split own_genome="$TE_WORK/matrices/own_genome.genes.tsv.gz" kmer_shared="$S/kmer_shared.genes.tsv.gz" \
          star_b73="$S/star_b73.genes.tsv.gz" star_matched="$S/star_matched.genes.tsv.gz" \
  --min-mol "$MIN_MOL" --min-umis "$MIN_UMIS" --out "$O"
cp "$TE_WORK"/calls/{call_ends_report.txt,ends.tsv.gz,sites.tsv.gz,B73_3prime_ends.bed,PT_3prime_ends.bed} "$O/"
# keep a copy in the repository: scratch files are deleted after 30 days
mkdir -p pt_3prime_ends/results && cp "$O"/* pt_3prime_ends/results/
tar -czf "$TE_WORK/pt_3prime_ends_results.tar.gz" -C "$TE_WORK" results
echo "results: $O   packed: $TE_WORK/pt_3prime_ends_results.tar.gz"; echo "done $(date)"
