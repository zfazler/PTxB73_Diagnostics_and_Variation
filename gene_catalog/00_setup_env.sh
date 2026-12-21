#!/bin/bash
# Adds minimap2 to the existing pt_kmer_check conda env ($ENV in config.sh) if it is not there yet, and checks the
# Python packages. Nothing new is built. Run once, on a login node, from the repo root:
#   bash gene_catalog/00_setup_env.sh
set -euo pipefail
source gene_catalog/config.sh
module load conda 2>/dev/null || true
source "$(conda info --base)/etc/profile.d/conda.sh"
[ -d "$ENV" ] || { echo "$ENV not found: build it first with bash pt_kmer_check/00_setup_env.sh"; exit 1; }
conda activate "$ENV"
if ! command -v minimap2 >/dev/null 2>&1; then
  echo "installing minimap2 into $ENV"
  conda install -y -p "$ENV" -c conda-forge -c bioconda minimap2
fi
minimap2 --version
python -c "import numpy, pandas, scipy, matplotlib, pysam; print('python packages ok')"
