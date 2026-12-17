#!/bin/bash
# Creates the conda environment for pt_kmer_check at $ENV (config.sh). Run once, on a login node, from the repo root:
#   bash pt_kmer_check/00_setup_env.sh
set -euo pipefail
source pt_kmer_check/config.sh
module load conda 2>/dev/null || true
source "$(conda info --base)/etc/profile.d/conda.sh"
if [ -d "$ENV" ]; then echo "$ENV exists; to rebuild: conda env remove -p $ENV"; else
  conda env create -p "$ENV" -f envs/pt_kmer_check.yaml
fi
conda activate "$ENV"
kmc 2>&1 | head -1
python -c "import numpy, pandas, scipy, statsmodels, matplotlib, pysam; print('python packages ok')"
