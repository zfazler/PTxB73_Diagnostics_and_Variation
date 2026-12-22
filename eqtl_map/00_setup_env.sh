#!/bin/bash
# ---------------------------------------------------------------------------------------------------------------------
# 00_setup_env.sh -- checks what the genetic-map eQTL scan needs. Run on a login node, from the repository root:
#   bash eqtl_map/00_setup_env.sh
# Nothing new is built: Python is the pt_kmer_check env, R/qtl is the env that made the genetic map.
# ---------------------------------------------------------------------------------------------------------------------
set -euo pipefail
source eqtl_map/config.sh
activate_env
python -c "import numpy, pandas, scipy, matplotlib; print('python packages ok')"
bad=0
chk() { if [ -s "$2" ]; then echo "  found    $1  $2"; else echo "  MISSING  $1  $2"; bad=1; fi; }
chk "Rscript        " "$RSCRIPT"
[ -x "$RSCRIPT" ] && "$RSCRIPT" -e 'suppressMessages(library(qtl)); cat("R/qtl", as.character(packageVersion("qtl")), "ok\n")'
chk "genetic map    " "$MAP"
chk "VCF            " "$VCF_DIR/b73_x_pt_rils_nils_dh.vcf.gz"
chk "dkHMM genes    " "$EXPORT/genes.tsv"
chk "eQTL inputs    " "$EQ_WORK/inputs/$RUN/eqtl_inputs.npz"
chk "1-Mb scan cis  " "$EQ_WORK/scans/$RUN/cis_eqtl.tsv"
chk "1-Mb scan trans" "$EQ_WORK/scans/$RUN/trans_eqtl.tsv"
chk "1-Mb hotspots  " "$EQ_WORK/scans/$RUN/hotspots.tsv"
if [ $bad = 0 ]; then echo "all inputs found"; else echo "fix the MISSING paths in eqtl_map/config.sh"; exit 1; fi
