# ---------------------------------------------------------------------------------------------------------------------
# config.sh -- paths and settings for the eQTL scan on the B73 x PT genetic map (cM). Sourced by every job; run jobs
# from the repository root. Any variable can be overridden from the environment, e.g.  EM_WORK=/share/... bash ...
# It first reads eqtl_kmer/config.sh (env, VCF, dkHMM export, eqtl_kmer inputs and scans).
# ---------------------------------------------------------------------------------------------------------------------
source eqtl_kmer/config.sh             # ENV, GENO, EXPORT, VCF_DIR, EQ_WORK, FDR, activate_env

# output folder for this subproject (under 1 GB)
EM_WORK=${EM_WORK:-/share/maize/zglover/eqtl_map}

# count matrix to scan: a run of eqtl_kmer (its $EQ_WORK/inputs/<run>/eqtl_inputs.npz and $EQ_WORK/scans/<run>/)
RUN=${RUN:-kmer_shared}

# genetic map from b73xpt-ril-genotyping/genetic_map (R/qtl est.map, BC1S5, Kosambi) and the R env that made it
MAP=${MAP:-$GENO/genetic_map/results/b73xpt_genetic_map.tsv}
RQTL=${RQTL:-/usr/local/usrapps/maize/zglover/rqtl}
RSCRIPT=${RSCRIPT:-$RQTL/bin/Rscript}

# settings, all in cM
STEP=${STEP:-1}                # spacing of the scan positions
CIS_CM=${CIS_CM:-2}            # cis: scan positions within this distance of the gene
DISTAL_CM=${DISTAL_CM:-20}     # same-chromosome trans: at least this far from the gene
HOT_CM=${HOT_CM:-2}            # hotspots: width of the sliding window
N_PERM=${N_PERM:-200}          # permutations for the hotspot threshold

EM_SCRIPTS=eqtl_map/scripts
