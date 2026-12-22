#!/bin/bash
# ---------------------------------------------------------------------------------------------------------------------
# run_all.sh -- submits the 3' end calls as a chain of SLURM jobs. Run from the repository root on a Hazel login node,
# after bash pt_3prime_ends/00_setup_env.sh:     bash pt_3prime_ends/run_all.sh
#   01 loci -> 02 PT STAR index -> 03 align to PT, index BAMs (array 1-8) -> 04 collect ends (array 1-8)
#           -> 05 call ends -> 06 count (array 1-8) -> 07 compare
# The group's CPU limit is shared, so the chain never uses more than 12 cores at once: one alignment at a time in step 03
# (12 cores), three tasks of 4 cores in steps 04 and 06. To change that:
#   ALIGN_JOBS=2 bash pt_3prime_ends/run_all.sh          two alignments at once (24 cores)
#   COUNT_JOBS=1 bash pt_3prime_ends/run_all.sh          steps 04 and 06 one task at a time (4 cores)
#   scontrol update JobId=<array job> ArrayTaskThrottle=1    change an array that is already submitted
#   START=05 bash pt_3prime_ends/run_all.sh     restart the chain at a step (outputs of the earlier steps must exist)
# Date: 2026-12-22
# ---------------------------------------------------------------------------------------------------------------------
set -euo pipefail
[ -f pt_3prime_ends/config.sh ] || { echo "run from the repository root"; exit 1; }
source pt_3prime_ends/config.sh
mkdir -p "$TE_WORK" pt_3prime_ends/logs
dep=""
sub() {   # step file [sbatch options]
  local n=$1 f=$2; shift 2
  [ "$((10#$n))" -lt "$((10#${START:-01}))" ] && return 0
  local j; j=$(sbatch --parsable --export=ALL,TE_WORK="$TE_WORK" ${dep:+--dependency=afterok:$dep} "$@" "pt_3prime_ends/batch/$f")
  echo "$n $f: job $j${dep:+ (after $dep)}"; dep=$j
}
sub 01 01_loci.slurm
sub 02 02_star_index.slurm
sub 03 03_align.slurm --array=1-8%${ALIGN_JOBS:-1}
sub 04 04_collect.slurm --array=1-8%${COUNT_JOBS:-3}
sub 05 05_call_ends.slurm
sub 06 06_count.slurm --array=1-8%${COUNT_JOBS:-3}
sub 07 07_compare.slurm
echo "logs: pt_3prime_ends/logs/   results: $TE_WORK/results/"
