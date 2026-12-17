#!/bin/bash
# Checks (or creates) the conda environment for count_bias at $ENV (config.sh). It is the same environment as
# pt_kmer_check, so if that one is built there is nothing to do. Run once, on a login node, from the repo root:
#   bash count_bias/00_setup_env.sh
set -euo pipefail
source count_bias/config.sh
module load conda 2>/dev/null || true
source "$(conda info --base)/etc/profile.d/conda.sh"
if [ -d "$ENV" ]; then echo "$ENV exists"; else
  conda env create -p "$ENV" -f envs/pt_kmer_check.yaml
fi
conda activate "$ENV"
python -c "import numpy, pandas, scipy, matplotlib, pysam; print('python packages ok')"
