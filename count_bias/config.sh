# ---------------------------------------------------------------------------------------------------------------------
# config.sh -- paths and settings for the count-bias check (genotype-split and allele-agnostic counts). Sourced by
# every job; run jobs from the repository root. Any variable can be overridden from the environment, e.g.
#   WORK=/share/... bash count_bias/run_all.sh
# ---------------------------------------------------------------------------------------------------------------------

# conda env: the pt_kmer_check env has everything this needs (numpy/pandas/scipy/matplotlib/pysam)
ENV=${ENV:-/usr/local/usrapps/maize/zglover/pt_kmer_check_env}
# scratch folder for intermediate files and results (tens of GB at most)
WORK=${WORK:-/share/maize/zglover/count_bias}

# dkHMM genotyping folder (b73xpt-ril-genotyping repo as checked out on Hazel)
GENO=${GENO:-/rsstu/users/r/rrellan/CERCA-Cold/ril_genotyping_dkhmm/b73_x_pt}
# genotype export (units.tsv, genes.tsv, individual_call.tsv.gz) and the sample sheet with clean per-library FASTQs.
# Use $GENO/results_expanded/export with SAMPLES=$GENO/samples_expanded.tsv to add Sergio's 149 libraries.
EXPORT=${EXPORT:-$GENO/results/export}
SAMPLES=${SAMPLES:-$GENO/samples.tsv}
AUDIT=${AUDIT:-$GENO/results/reference/projection_audit.tsv}

# Per-gene 3' sequences and divergence (gene_windows.fa / .tsv). pt_kmer_check step 01 already writes them; they
# are reused from there when present. Otherwise step 01 here builds them in $WORK/ref with the same script.
PTK_WORK=${PTK_WORK:-/share/maize/zglover/pt_kmer_check}

# references (only needed when gene_windows are built here)
REF=/rsstu/users/r/rrellan/CERCA-Cold/ril_genotyping_dkhmm/ref
B73_FA=${B73_FA:-$REF/Zm-B73-REFERENCE-NAM-5.0.fa}
B73_GFF=${B73_GFF:-$REF/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3}
PT_FA=${PT_FA:-/rsstu/users/r/rrellan/sara/maizegdb/data/All_assembly_sequence/Zm-PT-REFERENCE-HiLo-1.0.fa.gz}
PT_GFF=${PT_GFF:-/rsstu/users/r/rrellan/sara/maizegdb/data/All_gene_model_GFF/Zm-PT-REFERENCE-HiLo-1.0_Zm00109aa.1.gff3.gz}

# Existing UMI matrices for the genotype split, as NAME=path pairs separated by spaces. The first is the reference in
# the comparisons. Missing files are skipped. Accepted: ML_export plant_counts_raw_UMI.csv.gz (plant_metadata.csv
# next to it) or data/processed/Zea_mays_counts.txt from PTxB73xBRBseq 04_merge_pools.R (needs no edgeR).
# A plant metadata file other than the one next to the counts can be given as NAME=counts::metadata, e.g. eqtl_01's
# plant_metadata_corrected.csv (its geno_plant_id column is used to join plants to genotypes).
#   star_b73   original STARsolo run on B73 v5 alone, re-merged with the corrected (Oct 8) barcode maps
#   star_aug   B73+PT requant, augmented GTF run (requant/01b-03), ML_export of Dec 14
#   star_matched  B73+PT requant, matched-window run (requant/06), merged with requant/04 into its own clone
EXISTING=${EXISTING:-"star_b73=/share/maize/zglover/PTxB73xBRBseq_b73only/data/processed/Zea_mays_counts.txt star_aug=/share/maize/zglover/PTxB73xBRBseq_b73pt_aug/results/ML_export/plant_counts_raw_UMI.csv.gz star_matched=/share/maize/zglover/PTxB73xBRBseq_matched/data/processed/Zea_mays_counts.txt"}

# method parameters (defaults are what the README describes)
K=${K:-31}                    # k-mer length
HP=${HP:-10}                  # drop k-mers holding a homopolymer run this long
POLYA=${POLYA:-8}             # cut reads at their first run of this many A (poly-A tail)
MIN_HITS=${MIN_HITS:-5}       # k-mer hits a read needs on its gene
MIN_FRAC=${MIN_FRAC:-0.8}     # share of the read's hits that must go to that gene
PER_TASK=${PER_TASK:-10}      # libraries per array task in step 02
MAX_READS=${MAX_READS:-0}     # reads per library in step 02 (0 = all; e.g. 500000 for a quick first pass)
NORM=${NORM:-div0}            # size factors from identical-3'-end genes (div0) or all genes (total)
MIN_UMIS=${MIN_UMIS:-5}       # mean UMIs per plant needed in both PT/PT and B73/B73 for a gene to enter the comparison

SCRIPTS=count_bias/scripts
PTK_SCRIPTS=pt_kmer_check/scripts

# gene_windows.{fa,tsv}: from pt_kmer_check when it has them, else from step 01 here
windows_dir() {
  if [ -s "$PTK_WORK/ref/gene_windows.tsv" ] && [ -s "$PTK_WORK/ref/gene_windows.fa" ]; then echo "$PTK_WORK/ref"
  else echo "$WORK/ref"; fi
}

activate_env() {
  [ "$ENV" = none ] && return 0          # ENV=none: use whatever is on PATH
  module load conda 2>/dev/null || true
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate "$ENV"
  export PATH="$ENV/bin:$PATH"           # make sure this env's python wins over any env that was already active
}
