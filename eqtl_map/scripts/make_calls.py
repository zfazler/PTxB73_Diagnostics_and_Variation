"""
make_calls.py
-------------
Genotype calls of the eQTL scan plants at the genetic map's markers, in the order of eqtl_inputs.npz (joined on
geno_plant_id, the dkHMM unit_id). Each map marker is one gene of the VCF; GT 0/0, 0/1, 1/1 -> 1, 2, 3 (R/qtl codes for
B73/B73, het, PT/PT), missing calls -> NA.
Writes <out>/calls.tsv (plants x markers) and <out>/map_markers.tsv (marker, chr, cM, pos_bp).
Run: python make_calls.py --inputs eqtl_inputs.npz --vcf b73_x_pt_rils_nils_dh.vcf.gz --map b73xpt_genetic_map.tsv --out DIR
"""
import argparse, gzip, os
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
for x in ('--inputs', '--vcf', '--map', '--out'):
    ap.add_argument(x, required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
ids = np.load(a.inputs, allow_pickle=True)['geno_ids'].astype(str)
mp = pd.read_csv(a.map, sep='\t').sort_values(['chr', 'pos_bp']).reset_index(drop=True)
assert (mp.groupby('chr').cM.diff().dropna() >= -1e-6).all(), 'cM must not decrease along a chromosome'
want = {(f'chr{c}', int(p)): m for c, p, m in zip(mp.chr, mp.pos_bp, mp.marker)}
code = {'0/0': 1, '0/1': 2, '1/0': 2, '1/1': 3}
G = {}
with gzip.open(a.vcf, 'rt') as f:
    for l in f:
        if l.startswith('##'):
            continue
        t = l.rstrip('\n').split('\t')
        if l.startswith('#'):
            miss = set(ids) - set(t[9:])
            assert not miss, f'plants missing from the VCF: {sorted(miss)[:5]}'
            col = [t.index(u, 9) for u in ids]; continue
        mk = want.get((t[0], int(t[1])))
        if mk is not None and mk not in G:
            k = t[8].split(':').index('GT')
            G[mk] = [code.get(t[j].split(':')[k].replace('|', '/'), np.nan) for j in col]
lost = [m for m in mp.marker if m not in G]
print(f'{len(ids)} plants; {len(mp)} map markers, {len(G)} found in the VCF' + (f'; not found: {lost[:5]}' if lost else ''))
assert len(lost) <= 0.02 * len(mp), 'too many map markers missing from the VCF: is this the map of the same marker set?'
mp = mp[mp.marker.isin(G)]
d = pd.DataFrame({m: G[m] for m in mp.marker}, index=ids)
v = d.stack().value_counts(normalize=True)
print(f'missing {d.isna().mean().mean():.3f}; B73/het/PT {v.get(1, 0):.3f}/{v.get(2, 0):.3f}/{v.get(3, 0):.3f}')
d.to_csv(f'{a.out}/calls.tsv', sep='\t', index_label='unit_id', na_rep='NA', float_format='%d')
mp[['marker', 'chr', 'cM', 'pos_bp']].to_csv(f'{a.out}/map_markers.tsv', sep='\t', index=False)
