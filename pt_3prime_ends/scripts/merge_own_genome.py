"""
merge_own_genome.py
-------------------
Step 07a: merges the per-pool counts of step 06 into one matrix in which every plant is counted on the genome of the
allele it carries at the gene: PT/PT plants on PT HiLo, B73/B73 plants and B73 checks on B73 v5. Hets and uncertain calls
are counted on B73; they serve only the size factors, not the PT/PT vs B73/B73 comparison. Also sums the capture tables over pools.

Output: counts_own_genome.tsv.gz (gene_id x unit_id), capture.tsv.gz
Run   : python merge_own_genome.py COUNTS_DIR OUT_DIR
Date: 2026-12-22
"""
import glob, os, sys
import pandas as pd

src, out = sys.argv[1:3]
os.makedirs(out, exist_ok=True)
M = {}
for G in ('B73', 'PT'):
    f = sorted(glob.glob(f'{src}/{G}_pool*.counts.tsv.gz'))
    m = [pd.read_csv(x, sep='\t', index_col=0) for x in f]
    M[G] = pd.concat(m, axis=1).fillna(0)
    print(f'{G}: {len(f)} pools, {M[G].shape[0]} genes x {M[G].shape[1]} plants')
# step 06 counts a plant only at genes where its group belongs to that genome, so the two matrices never both hold counts
own = M['B73'].add(M['PT'], fill_value=0).fillna(0).astype(int)
own.index.name = 'gene_id'
own.to_csv(f'{out}/counts_own_genome.tsv.gz', sep='\t')
c = pd.concat([pd.read_csv(x, sep='\t') for x in sorted(glob.glob(f'{src}/*.capture.tsv.gz'))])
c.groupby(['gene_id', 'group'], as_index=False).sum().to_csv(f'{out}/capture.tsv.gz', sep='\t', index=False)
print(f'own-genome matrix: {own.shape[0]} genes x {own.shape[1]} plants, {own.to_numpy().sum():,} molecules')
