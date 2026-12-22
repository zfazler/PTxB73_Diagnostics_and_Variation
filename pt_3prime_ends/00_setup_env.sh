#!/bin/bash
# ---------------------------------------------------------------------------------------------------------------------
# 00_setup_env.sh -- checks what the 3' end calls need. Run once, on a login node, from the repository root:
#   bash pt_3prime_ends/00_setup_env.sh
# Nothing is built or installed: the pt_kmer_check env (with minimap2 from gene_catalog) and the BRB-seq env (STAR) are
# reused. Every input is listed as found or MISSING.
# ---------------------------------------------------------------------------------------------------------------------
set -euo pipefail
source pt_3prime_ends/config.sh
bad=0
chk() { if [ -s "$2" ]; then echo "  found    $1  $2"; else echo "  MISSING  $1  $2"; bad=1; fi; }
activate_env
python -c "import numpy, pandas, scipy, matplotlib, pysam; print('python packages ok, pysam', pysam.__version__)"
command -v minimap2 >/dev/null && echo "minimap2 $(minimap2 --version)" || { echo "minimap2 MISSING: bash gene_catalog/00_setup_env.sh adds it"; bad=1; }
[ -x "$STAR_ENV/bin/STAR" ] && echo "STAR $("$STAR_ENV/bin/STAR" --version)" || { echo "STAR MISSING in $STAR_ENV"; bad=1; }
echo "inputs:"
for p in 1 2 3 4; do
  chk "B73-only BAM $p " "$B73_SOLO/pool_$p/Aligned.sortedByCoord.out.bam"
  chk "trimmed R1 $p   " "$BRB/trimmed/pool_${p}_R1.fastq.gz"
  chk "trimmed R2 $p   " "$BRB/trimmed/pool_${p}_R2.fastq.gz"
  chk "barcode map $p  " "$BARCODE_MAPS/pool_${p}_barcode_map.tsv"
done
chk "whitelist      " "$BRB/data/starsolo/barcode_whitelist.txt"
for G in B73 PT; do chk "$G genome     " "$GC_WORK/ref/$G.fa"; chk "$G gene table " "$GC_WORK/ref/${G}_genes.tsv"; done
chk "B73 GFF        " "$B73_GFF"; chk "PT GFF         " "$PT_GFF"
chk "CDS hits in PT " "$GC_WORK/genemap/b73_to_pt.paf.gz"
chk "gene_windows   " "$(windows_dir)/gene_windows.tsv"
chk "sample key     " "$PLANT_META"
chk "dkHMM units    " "$EXPORT/units.tsv"; chk "dkHMM calls    " "$EXPORT/individual_call.tsv.gz"
chk "k-mer index    " "$CB_WORK/index/shared_index.npz"; chk "gene_kmers     " "$CB_WORK/index/gene_kmers.tsv"
for n in kmer_shared star_b73 star_matched; do chk "split $n" "$CB_WORK/split/$n.genes.tsv.gz"; done
for n in kmer_shared star_b73; do chk "eQTL $n" "$EQ_WORK/scans/$n/cis_eqtl.tsv"; done
[ $bad = 0 ] && echo "all inputs found" || echo "something is MISSING (above); fix the path in pt_3prime_ends/config.sh before run_all.sh"
