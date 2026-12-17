# ---------------------------------------------------------------------------------------------------------------------
# config.sh -- paths for the PT parent vs HiLo k-mer check. Sourced by every job; run jobs from the repository root.
# Lines marked FILL IN must be checked before the first run. The rest are the paths the genotyping and requant jobs
# already use on Hazel (b73xpt-ril-genotyping config.yaml and requant/01_build_b73pt_reference.slurm).
# Any variable can be overridden from the environment, e.g.  WORK=/share/... bash pt_kmer_check/run_all.sh
# ---------------------------------------------------------------------------------------------------------------------

# FILL IN: conda env made by 00_setup_env.sh (KMC 3.2.4 + numpy/pandas/scipy/statsmodels/matplotlib/pysam)
ENV=${ENV:-/usr/local/usrapps/maize/zglover/pt_kmer_check_env}
# FILL IN: scratch folder for all intermediate files (~250 GB at peak: KMC temp files for the reads reached 175 GB on the first run)
WORK=${WORK:-/share/maize/zglover/pt_kmer_check}

# dkHMM genotyping folder (b73xpt-ril-genotyping repo as checked out on Hazel)
GENO=${GENO:-/rsstu/users/r/rrellan/CERCA-Cold/ril_genotyping_dkhmm/b73_x_pt}
# genotype export: units.tsv, genes.tsv, individual_call.tsv.gz.  Use $GENO/results_expanded/export with
# SAMPLES=$GENO/samples_expanded.tsv to add Sergio's 149 libraries.
EXPORT=${EXPORT:-$GENO/results/export}
SAMPLES=${SAMPLES:-$GENO/samples.tsv}
# FILL IN (check it exists): dkHMM per-gene projection of the B73 3' windows onto PT HiLo
AUDIT=${AUDIT:-$GENO/results/reference/projection_audit.tsv}

# references (same files as dkHMM and requant/01)
REF=/rsstu/users/r/rrellan/CERCA-Cold/ril_genotyping_dkhmm/ref
B73_FA=${B73_FA:-$REF/Zm-B73-REFERENCE-NAM-5.0.fa}
B73_GFF=${B73_GFF:-$REF/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3}
PT_FA=${PT_FA:-/rsstu/users/r/rrellan/sara/maizegdb/data/All_assembly_sequence/Zm-PT-REFERENCE-HiLo-1.0.fa.gz}
PT_GFF=${PT_GFF:-/rsstu/users/r/rrellan/sara/maizegdb/data/All_gene_model_GFF/Zm-PT-REFERENCE-HiLo-1.0_Zm00109aa.1.gff3.gz}

# method parameters (defaults are what the README describes)
K=${K:-31}                    # k-mer length
MIN_COUNT=${MIN_COUNT:-2}     # a read k-mer must be seen >= this many times across all libraries to count ("solid")
NMIN=${NMIN:-5}               # neither k-mers needed to call a read "neither"
HP=${HP:-10}                  # drop k-mers holding a homopolymer run this long (poly-A)
POLYA=${POLYA:-8}             # cut reads at their first run of this many A (poly-A tail)
PER_TASK=${PER_TASK:-10}      # libraries per array task in step 3
MAX_READS=${MAX_READS:-0}     # reads per library in step 3 (0 = all; e.g. 500000 for a quick first pass)

# SLURM account lines used by the other lab jobs; edit here and in the #SBATCH headers if they change
SCRIPTS=pt_kmer_check/scripts

activate_env() {
  [ "$ENV" = none ] && return 0          # ENV=none: use whatever is on PATH
  module load conda 2>/dev/null || true
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate "$ENV"
}
