# ---------------------------------------------------------------------------------------------------------------------
# config.sh -- paths and settings for the eQTL rerun on the allele-agnostic (shared k-mer) counts. Sourced by every
# job; run jobs from the repository root. Any variable can be overridden from the environment, e.g.
#   EQ_WORK=/share/... bash eqtl_kmer/run_all.sh
# It first reads count_bias/config.sh (env, dkHMM export, sample sheet, k-mer parameters), so those settings are shared.
# ---------------------------------------------------------------------------------------------------------------------

# count_bias output folder: counts_shared.tsv.gz, the shared k-mer index and gene_info.tsv come from here
CB_WORK=${CB_WORK:-/share/maize/zglover/count_bias}
WORK=$CB_WORK
source count_bias/config.sh            # ENV, EXPORT, SAMPLES, PTK_WORK, K, HP, POLYA, MIN_HITS, MIN_FRAC, activate_env
unset WORK                             # below, this subproject uses EQ_WORK and CB_WORK only
windows_dir() {                        # count_bias's, with its WORK spelled CB_WORK
  if [ -s "$PTK_WORK/ref/gene_windows.tsv" ]; then echo "$PTK_WORK/ref"; else echo "$CB_WORK/ref"; fi
}

# scratch folder for this rerun (a few GB: count files of the extra libraries, scan matrices)
EQ_WORK=${EQ_WORK:-/share/maize/zglover/eqtl_kmer}

# sample key: eqtl_01's plant table (one row per QC-passed expression plant; geno_plant_id, line_corrected,
# class_corrected, session, plate, chamber_row, chamber_column, eqtl_include)
PLANT_META=${PLANT_META:-/share/maize/zglover/PTxB73xBRBseq_b73pt_matched/results/eqtl_inputs/plant_metadata_corrected.csv}

# genotypes for the scan: the VCF folder eqtl_01 used (b73_x_pt_rils_nils_dh.vcf.gz, 322 plants, DS = PT dosage)
VCF_DIR=${VCF_DIR:-$GENO/share}

# count matrices to scan, as NAME=path pairs. All are scanned on the same plants.
#   kmer_shared  allele-agnostic counts, genes x dkHMM unit_id (count_bias step 03), plus the NIL / NIL-DH libraries
#                that count_bias did not count (step 01 here adds them)
#   star_b73     original STARsolo run on B73 v5 alone, re-merged with the corrected (Oct 8) barcode maps;
#                genes x expression sample_id. This is the baseline: the counts behind the original eQTL.
KMER_COUNTS=${KMER_COUNTS:-$CB_WORK/matrices/counts_shared.tsv.gz}
STAR_COUNTS=${STAR_COUNTS:-/share/maize/zglover/PTxB73xBRBseq_b73only/data/processed/Zea_mays_counts.txt}

# original eQTL scan script (PTxB73xBRBseq scripts/08b_eqtl_scan.py), run unchanged. 00_setup_env.sh clones
# PTxB73xBRBseq at this commit into $EQ_WORK/PTxB73xBRBseq when SCAN_SCRIPT does not exist.
SCAN_COMMIT=${SCAN_COMMIT:-9fac5cc1e6f01647250e8ff77fc6ab107b465f80}
SCAN_SCRIPT=${SCAN_SCRIPT:-$EQ_WORK/PTxB73xBRBseq/scripts/08b_eqtl_scan.py}

# optional, for the comparison (missing paths are skipped):
#   ORIG_ML     an M5-adjusted matrix from the original R export, to check this Python normalization against star_b73
#   EXTRA_EQTL  earlier eQTL outputs (08b folders) shown next to the two runs, as NAME=dir pairs:
#               star_aug / star_matched = the B73+PT requant scans (augmented GTF, matched windows)
ORIG_ML=${ORIG_ML:-/rsstu/users/r/rrellan/CERCA-Cold/ptxb73_anthocyanin/data/raw/expression}
EXTRA_EQTL=${EXTRA_EQTL:-"star_aug=/share/maize/zglover/PTxB73xBRBseq_b73pt_aug/results/eqtl star_matched=/share/maize/zglover/PTxB73xBRBseq_b73pt_matched/results/eqtl"}

# settings (defaults = the original eQTL)
FDR=${FDR:-0.05}
MIN_COUNT=${MIN_COUNT:-10}     # filterByExpr min.count
NBINS=${NBINS:-5}              # divergence bins: div0 + NBINS quantile bins (as in count_bias)
PER_TASK_EXTRA=${PER_TASK_EXTRA:-10}

EQ_SCRIPTS=eqtl_kmer/scripts
CB_SCRIPTS=count_bias/scripts
