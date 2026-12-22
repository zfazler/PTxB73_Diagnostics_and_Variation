# ---------------------------------------------------------------------------------------------------------------------
# config.sh -- paths and settings for the 3' end calls. Sourced by every job; run jobs from the repository root.
# Any variable can be overridden from the environment, e.g.  TE_WORK=/share/... bash pt_3prime_ends/run_all.sh
# It first reads eqtl_kmer/config.sh (and through it count_bias/config.sh), so the env, the dkHMM export, the sample key,
# the k-mer settings and the folders of the earlier steps are shared.
# ---------------------------------------------------------------------------------------------------------------------
source eqtl_kmer/config.sh             # ENV, EXPORT, PLANT_META, CB_WORK, EQ_WORK, PTK_WORK, B73_GFF, PT_GFF, windows_dir

# scratch folder (~150 GB, nearly all of it the PT BAMs and the PT STAR index)
TE_WORK=${TE_WORK:-/share/maize/zglover/pt_3prime_ends}

# gene_catalog folder: genomes, gene tables (step 01) and coding-sequence hits (step 03). The gene classes are not used.
GC_WORK=${GC_WORK:-/share/maize/zglover/gene_catalog}

# trimmed pools, whitelist, and the B73-only STARsolo BAMs (pool_N/Aligned.sortedByCoord.out.bam) that are reused
BRB=${BRB:-/rsstu/users/r/rrellan/CERCA-Cold/PTxB73xBRBseq}
B73_SOLO=${B73_SOLO:-$BRB/starsolo}
# corrected (Oct 8) barcode maps: the PTxB73xBRBseq clone that eqtl_kmer/00_setup_env.sh made at a pinned commit
BARCODE_MAPS=${BARCODE_MAPS:-$EQ_WORK/PTxB73xBRBseq/data/starsolo}
# conda env with STAR (the one that made the B73-only BAMs)
STAR_ENV=${STAR_ENV:-/usr/local/usrapps/maize/zglover/brbseq_environment/env}

# method parameters
TAIL_MIN=${TAIL_MIN:-8}         # unaligned poly-A bases a read needs to mark a 3' end
MERGE=${MERGE:-24}              # poly-A sites within this many bp are one site
LINK=${LINK:-1500}              # a site past the annotated end must lie within this of the previous end
MIN_TAIL=${MIN_TAIL:-20}        # tail molecules needed in each group to compare a gene's ends
MIN_MOL=${MIN_MOL:-100}         # molecules needed in each group for a capture ratio

TE_SCRIPTS=pt_3prime_ends/scripts
# array task -> genome and pool: 1-4 = B73 pools 1-4, 5-8 = PT pools 1-4
task_input() {
  if [ "$1" -le 4 ]; then G=B73; P=$1; BAM=$B73_SOLO/pool_$P/Aligned.sortedByCoord.out.bam; IDX=$TE_WORK/bam_index/B73
  else G=PT; P=$(($1 - 4)); BAM=$TE_WORK/star_pt/pool_$P/Aligned.sortedByCoord.out.bam; IDX=$TE_WORK/bam_index/PT; fi
}
