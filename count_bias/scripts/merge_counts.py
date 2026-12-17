"""
merge_counts.py
---------------
Step 3a: joins the per-library counts of count_reads.py into one gene x unit UMI matrix per counting mode:

  counts_shared.tsv.gz   allele-agnostic counts (k-mers shared by the B73 and PT alleles only): the new matrix
  counts_b73.tsv.gz      B73 k-mers only (how a B73-only reference counts)
  counts_pt.tsv.gz       PT k-mers only
  counts_union.tsv.gz    k-mers of either allele

Columns are dkHMM unit_ids (the genotype plant IDs that eqtl_01 joins expression to), rows gene_ids. Genes without a
projected PT window have no shared or PT k-mers; they are left out of counts_shared and counts_pt.
Also writes library_summary.tsv (per-library reads and UMIs by mode) and gene_info.tsv (k-mer counts per gene from
gene_kmers.tsv, divergence from gene_windows.tsv, and total UMIs per mode).
Run   : python merge_counts.py --libraries libraries.tsv --counts DIR --gene-kmers gene_kmers.tsv
                               --windows gene_windows.tsv --out DIR
Date: 2026-12-17
"""
import argparse, os
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('--libraries', required=True); ap.add_argument('--counts', required=True)
ap.add_argument('--gene-kmers', required=True); ap.add_argument('--windows', required=True)
ap.add_argument('--out', required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
MODES = ['shared', 'b73', 'pt', 'union']

libs = pd.read_csv(a.libraries, sep='\t', dtype=str)
gk = pd.read_csv(a.gene_kmers, sep='\t').set_index('gene_id')
mats = {m: {} for m in MODES}
summ, missing = [], []
for lib in libs.itertuples():
    f = f'{a.counts}/{lib.library}.counts.tsv.gz'
    if not os.path.exists(f):
        missing.append(lib.library); continue
    d = pd.read_csv(f, sep='\t').set_index('gene_id')
    for m in MODES:
        mats[m][lib.unit_id] = d[f'umis_{m}']
    summ.append(pd.read_csv(f'{a.counts}/{lib.library}.summary.tsv', sep='\t'))
if missing:
    print(f'WARNING: {len(missing)} libraries have no counts (step 02 not finished?): {", ".join(missing[:10])}')
if not summ:
    raise SystemExit('no counted libraries found')
units = [u for u in libs.unit_id if u in mats['shared']]
info = gk.copy()
for m in MODES:
    M = pd.DataFrame(mats[m]).reindex(index=gk.index, columns=units).fillna(0).astype(np.int64)
    if m in ('shared', 'pt'):
        M = M[gk.n_pt > 0]
    M.index.name = 'gene_id'
    M.to_csv(f'{a.out}/counts_{m}.tsv.gz', sep='\t', compression='gzip')
    info[f'umis_{m}'] = M.sum(axis=1).reindex(info.index)
    print(f'counts_{m}.tsv.gz: {M.shape[0]} genes x {M.shape[1]} units, {int(M.to_numpy().sum()):,} UMIs')
w = pd.read_csv(a.windows, sep='\t').set_index('gene_id')
for c in ['kmer_div', 'identity', 'query_coverage', 'has_pt_window']:
    if c in w:
        info[c] = w[c].reindex(info.index)
info.reset_index().to_csv(f'{a.out}/gene_info.tsv', sep='\t', index=False, float_format='%.5g')
S = pd.concat(summ)
S.to_csv(f'{a.out}/library_summary.tsv', sep='\t', index=False)
r = {m: S[f'umis_{m}'].sum() for m in MODES}
print('UMIs kept relative to union: ' + ', '.join(f'{m} {r[m] / max(r["union"], 1):.3f}' for m in MODES))
