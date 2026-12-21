#!/bin/bash
#SBATCH -J eqk_04_compare
#SBATCH -A maize_cpu
#SBATCH -p compute_partners
#SBATCH -q p_maize
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -t 01:00:00
#SBATCH -o eqtl_kmer/logs/%x_%j.out
#SBATCH -e eqtl_kmer/logs/%x_%j.err
# ---------------------------------------------------------------------------------------------------------------------
# 04_compare.slurm -- compares the scans: star_b73 (reference), kmer_shared and the EXTRA_EQTL scans that exist.
# Output: $EQ_WORK/results/ (comparison_report.txt, eqtl_compare.png/.pdf, tables, each run's summary and build report)
#         and $EQ_WORK/results.tar.gz (everything small, for copying off Hazel)
# Date: 2026-12-21
# ---------------------------------------------------------------------------------------------------------------------
cd "${SLURM_SUBMIT_DIR:-.}"
source eqtl_kmer/config.sh
set -euo pipefail
activate_env
S=$EQ_WORK/scans; O=$EQ_WORK/results; mkdir -p "$O"
runs=(star_b73="$S/star_b73" kmer_shared="$S/kmer_shared")
for nv in $EXTRA_EQTL; do [ -s "${nv#*=}/cis_eqtl.tsv" ] && runs+=("$nv"); done
python $EQ_SCRIPTS/compare_runs.py "${runs[@]}" --windows "$(windows_dir)/gene_windows.tsv" \
  --gene-info "$CB_WORK/results/gene_info.tsv" --kmer-filter "$EQ_WORK/inputs/kmer_shared/gene_filter.tsv" \
  --markers "$EQ_WORK/inputs/star_b73/markers.tsv" --nbins "$NBINS" --fdr "$FDR" --out "$O"
for n in star_b73 kmer_shared; do
  mkdir -p "$O/$n"; cp "$S/$n"/{cis_eqtl.tsv,trans_eqtl.tsv,hotspots.tsv,summary.txt} "$O/$n/"
done
cp "$EQ_WORK/inputs/build_report.txt" "$EQ_WORK/inputs/plants_used.tsv" "$O/"
tar -czf "$EQ_WORK/results.tar.gz" -C "$EQ_WORK" results
echo "results: $O  (copy off Hazel: $EQ_WORK/results.tar.gz)"; echo "done $(date)"
