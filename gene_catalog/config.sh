# ---------------------------------------------------------------------------------------------------------------------
# config.sh -- paths and settings for the B73 vs PT gene-content catalog. Sourced by every job; run jobs from the
# repository root. Any variable can be overridden from the environment, e.g.  GC_WORK=/share/... bash gene_catalog/run_all.sh
# ---------------------------------------------------------------------------------------------------------------------

# conda env: the pt_kmer_check env plus minimap2 (00_setup_env.sh adds it there; nothing new is built)
ENV=${ENV:-/usr/local/usrapps/maize/zglover/pt_kmer_check_env}
# scratch folder for alignments and results (~15 GB at peak)
GC_WORK=${GC_WORK:-/share/maize/zglover/gene_catalog}

# dkHMM genotyping folder (b73xpt-ril-genotyping repo as checked out on Hazel): genotype export and projection audit
GENO=${GENO:-/rsstu/users/r/rrellan/CERCA-Cold/ril_genotyping_dkhmm/b73_x_pt}
EXPORT=${EXPORT:-$GENO/results/export}

# references. Uncompressed copies made by pt_kmer_check step 01 ($PTK_WORK/ref/B73.fa, PT.fa) are reused if present.
REF=/rsstu/users/r/rrellan/CERCA-Cold/ril_genotyping_dkhmm/ref
B73_FA=${B73_FA:-$REF/Zm-B73-REFERENCE-NAM-5.0.fa}
B73_GFF=${B73_GFF:-$REF/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3}
PT_FA=${PT_FA:-/rsstu/users/r/rrellan/sara/maizegdb/data/All_assembly_sequence/Zm-PT-REFERENCE-HiLo-1.0.fa.gz}
PT_GFF=${PT_GFF:-/rsstu/users/r/rrellan/sara/maizegdb/data/All_gene_model_GFF/Zm-PT-REFERENCE-HiLo-1.0_Zm00109aa.1.gff3.gz}
PTK_WORK=${PTK_WORK:-/share/maize/zglover/pt_kmer_check}

# Pan-gene table (MaizeGDB Pan-Zea v4, pandagma). run_all.sh downloads it to $GC_WORK/pangenes/ on the login node if
# it is missing. PANGENE=none skips the cross-check.
PANGENE_URL=${PANGENE_URL:-https://download.maizegdb.org/Pan-genes/Pan-Zea/pan-zea.v4.pan-genes_hash.tsv.gz}
PANGENE=${PANGENE:-$GC_WORK/pangenes/$(basename "$PANGENE_URL")}

# Count matrices for the expression check (B73 checks, and RILs by genotype near the gene). Missing files are skipped.
#   B73_COUNTS  B73 gene models: corrected B73-only STARsolo re-merge (genes x samples, 04_merge_pools.R output)
#   PT_COUNTS   PT gene models: the B73+PT augmented requant (PT-only models were counted there), merged by
#               04_merge_pools.R (genes x samples, all features; the ML_export CSV is filtered to expressed genes)
#   KMER_COUNTS allele-agnostic matrix from count_bias (only used to record which genes it holds)
B73_COUNTS=${B73_COUNTS:-/share/maize/zglover/PTxB73xBRBseq_b73only/data/processed/Zea_mays_counts.txt}
PT_COUNTS=${PT_COUNTS:-/share/maize/zglover/PTxB73xBRBseq_b73pt_aug/data/processed/Zea_mays_counts.txt}
KMER_COUNTS=${KMER_COUNTS:-/share/maize/zglover/count_bias/matrices/counts_shared.tsv.gz}

# method parameters (defaults are what the README describes)
COV_SHARED=${COV_SHARED:-0.80}   # coding-sequence coverage of the best syntenic hit for "shared"
ID_SHARED=${ID_SHARED:-0.90}     # identity of that hit for "shared"
COV_ABSENT=${COV_ABSENT:-0.30}   # no hit anywhere in the other genome covering this much -> candidate absent
SYN_PAD=${SYN_PAD:-250000}       # syntenic window = between the partners of the flanking anchor genes, +- this
MIN_BLOCK=${MIN_BLOCK:-5000}     # whole-genome alignment blocks used for exact intervals (bp, primary, mapq >= 5)
GAP_N=${GAP_N:-100}              # N run length counted as an assembly gap
WGA_CHUNK=${WGA_CHUNK:-1000000}  # PT chromosomes are aligned in pieces of this size (memory)

SCRIPTS=gene_catalog/scripts
PTK_SCRIPTS=pt_kmer_check/scripts

activate_env() {
  [ "$ENV" = none ] && return 0          # ENV=none: use whatever is on PATH
  module load conda 2>/dev/null || true
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate "$ENV"
  export PATH="$ENV/bin:$PATH"
}
