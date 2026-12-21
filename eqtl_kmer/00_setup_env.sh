#!/bin/bash
# ---------------------------------------------------------------------------------------------------------------------
# 00_setup_env.sh -- checks what the eQTL rerun needs. Run once, on a login node, from the repository root:
#   bash eqtl_kmer/00_setup_env.sh
# Uses the pt_kmer_check / count_bias conda env (nothing new is built). Clones PTxB73xBRBseq at the pinned commit
# into $EQ_WORK so the original scan script (08b_eqtl_scan.py) runs unchanged. Then lists every input as found/MISSING.
# ---------------------------------------------------------------------------------------------------------------------
set -euo pipefail
source eqtl_kmer/config.sh
[ -d "$ENV" ] || { echo "conda env $ENV not found: build it with bash count_bias/00_setup_env.sh"; exit 1; }
activate_env
python -c "import numpy, pandas, scipy, matplotlib; print('python packages ok')"
mkdir -p "$EQ_WORK"
if [ ! -s "$SCAN_SCRIPT" ]; then
  git clone -q https://github.com/zfazler/PTxB73xBRBseq "$EQ_WORK/PTxB73xBRBseq"
  git -C "$EQ_WORK/PTxB73xBRBseq" checkout -q "$SCAN_COMMIT"
fi
echo "scan script: $SCAN_SCRIPT ($(md5sum < "$SCAN_SCRIPT" | cut -c1-8))"
chk() { if [ -e "$2" ]; then echo "  found    $1  $2"; else echo "  MISSING  $1  $2"; fi; }
echo "inputs:"
chk "sample key       " "$PLANT_META"
chk "VCF              " "$VCF_DIR/b73_x_pt_rils_nils_dh.vcf.gz"
chk "VCF sample key   " "$VCF_DIR/sample_key.tsv"
chk "dkHMM genes      " "$EXPORT/genes.tsv"
chk "dkHMM other units" "$EXPORT/other_units.tsv"
chk "samples.tsv      " "$SAMPLES"
chk "shared k-mer mat." "$KMER_COUNTS"
chk "k-mer index      " "$CB_WORK/index/shared_index.npz"
chk "gene_info.tsv    " "$CB_WORK/results/gene_info.tsv"
chk "gene_windows.tsv " "$(windows_dir)/gene_windows.tsv"
chk "star_b73 counts  " "$STAR_COUNTS"
echo "optional (comparison only):"
for nv in $EXTRA_EQTL; do chk "eQTL ${nv%%=*}" "${nv#*=}/cis_eqtl.tsv"; done
chk "original M5 expr" "$ORIG_ML/plant_log2CPM_M5_adjusted.csv.gz"
