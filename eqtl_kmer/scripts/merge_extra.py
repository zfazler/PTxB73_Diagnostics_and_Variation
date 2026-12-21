"""
merge_extra.py
--------------
Adds the NIL / NIL-DH libraries counted in step 01 (count_bias count_reads.py, same index and settings) to the shared
k-mer matrix from count_bias, so the k-mer run has every plant the original eQTL had.
Rows are kept exactly as in the count_bias matrix (genes with a projected PT window); new columns are the extra units'
umis_<mode> (default: shared).
Output: <out> (genes x units, UMIs) and a short report on stdout.
Run   : python merge_extra.py --matrix counts_shared.tsv.gz --libraries extra_libraries.tsv --counts DIR --out FILE
Date: 2026-12-21
"""
import argparse, os
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('--matrix', required=True); ap.add_argument('--libraries', required=True)
ap.add_argument('--counts', required=True); ap.add_argument('--out', required=True)
ap.add_argument('--mode', default='shared')
a = ap.parse_args()

M = pd.read_csv(a.matrix, sep='\t', index_col=0)
libs = pd.read_csv(a.libraries, sep='\t', dtype=str) if os.path.exists(a.libraries) else pd.DataFrame(columns=['library', 'unit_id'])
add, missing = {}, []
for lib in libs.itertuples():
    f = f'{a.counts}/{lib.library}.counts.tsv.gz'
    if not os.path.exists(f):
        missing.append(lib.library); continue
    d = pd.read_csv(f, sep='\t', index_col=0)
    add[lib.unit_id] = d[f'umis_{a.mode}'].reindex(M.index).fillna(0).astype(np.int64)
if missing:
    print(f'WARNING: {len(missing)} extra libraries have no counts (step 01 not finished?): {", ".join(missing[:10])}')
dup = [u for u in add if u in M.columns]
if dup:
    print(f'note: {len(dup)} extra units are already in the matrix; the matrix columns are kept: {", ".join(dup[:5])}')
    for u in dup:
        add.pop(u)
out = pd.concat([M, pd.DataFrame(add, index=M.index)], axis=1) if add else M
out.index.name = 'gene_id'
os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
out.to_csv(a.out, sep='\t', compression='gzip')
tot = out.sum(axis=0)
print(f'{out.shape[0]} genes x {out.shape[1]} units ({M.shape[1]} from count_bias + {len(add)} extra); '
      f'median UMIs per unit: count_bias {int(tot[M.columns].median()):,}'
      + (f', extra {int(tot[list(add)].median()):,}' if add else ''))
