"""
count_regions.py
----------------
Step 06: counts molecules over the counting regions of step 05, each allele on its own genome, and records what share of
them the earlier counting methods could have seen. One pool and one genome per call; reads are selected as in step 04.

Per gene x plant: molecules in the region (coding start to the furthest accepted 3' end). Plants that are het or uncertain
at a gene are counted on B73; they only serve the size factors, never the PT/PT vs B73/B73 comparison.
Per gene x group: of those molecules, how many
  window   overlap the padded 3' window used by the matched-window counts
  shared   are placed on the gene by the shared (allele-agnostic) k-mers of count_bias, with its rule
           (>= --min-hits hits, >= --min-frac of the read's hits)
  b73      are placed by the B73 k-mers, as a B73-only reference sees the gene
  ptonly   carry >= --min-hits PT-only k-mers of the gene (label check: near zero in B73/B73 plants)
"PT share / B73 share" of a method is its capture ratio: below 1, the method loses PT molecules.

Output: <out>/<genome>_pool<N>.counts.tsv.gz (gene_id x unit_id), <genome>_pool<N>.capture.tsv.gz
Date: 2026-12-22
"""
import argparse, os, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'pt_kmer_check', 'scripts'))
from kmerlib import encode_batch, kmer_codes, member, revcomp
from endlib import load_groups, open_bam, to_pos, to_rel

ap = argparse.ArgumentParser()
ap.add_argument('--genome', choices=['B73', 'PT'], required=True); ap.add_argument('--pool', type=int, required=True)
ap.add_argument('--bam', required=True); ap.add_argument('--index-dir', required=True)
ap.add_argument('--regions', required=True); ap.add_argument('--plants', required=True)
ap.add_argument('--calls', required=True); ap.add_argument('--index', required=True, help='count_bias shared_index.npz')
ap.add_argument('--out', required=True); ap.add_argument('--procs', type=int, default=4)
ap.add_argument('--k', type=int, default=31); ap.add_argument('--hp', type=int, default=10); ap.add_argument('--polya', type=int, default=8)
ap.add_argument('--min-hits', type=int, default=5); ap.add_argument('--min-frac', type=float, default=0.8)
a = ap.parse_args()
t0 = time.time()
g = a.genome[0].lower()
L = pd.read_csv(a.regions, sep='\t', dtype={f'{g}_seq': str}).sort_values([f'{g}_seq', f'{g}_anchor']).reset_index(drop=True)
BC, UNITS, GRP = load_groups(a.plants, a.calls, a.pool, L.gene_id)
USE = {'B73': ('BB', 'ctrl', 'other'), 'PT': ('PP',)}[a.genome]
z = np.load(a.index)
GK, GG, GF = z['kmers'], z['gene'], z['flag']
GIDX = {x: i for i, x in enumerate(z['genes'])}
BAM = None
COLS = ['total', 'window', 'shared', 'b73', 'ptonly']


def kmer_flags(seqs, gi):
    """-> booleans (shared, b73, ptonly) per read sequence (sense strand)"""
    out = np.zeros((len(seqs), 3), bool)
    pa = b'A' * a.polya
    for k in range(0, len(seqs), 20000):
        q = [s[:s.find(pa)] if pa in s else s for s in seqs[k:k + 20000]]
        c, v = kmer_codes(encode_batch(q, a.k), a.k, a.hp)
        ri, ci = np.nonzero(v)
        code = c[ri, ci]; hit = member(GK, code); ri = ri[hit]
        p = np.searchsorted(GK, code[hit]); mine, f = GG[p] == gi, GF[p]
        for m, sel in enumerate((f == 3, (f & 1) > 0, f == 2)):
            own = np.bincount(ri[sel & mine], minlength=len(q)); al = np.bincount(ri[sel], minlength=len(q))
            out[k:k + 20000, m] = (own >= a.min_hits) & (own >= a.min_frac * al)
    return out


def one(i):
    r = L.iloc[i]
    s, an = r[f'{g}_strand'], int(r[f'{g}_anchor'])
    end = min(int(r[f'{g}_end_rel']) + 60, int(r[f'{g}_hi_rel']))
    x, y = sorted((to_pos(int(r[f'{g}_start_rel']) - 200, an, s), to_pos(end, an, s)))
    wl, wh = r[f'{g}_win_lo'], r[f'{g}_win_hi']
    rev, grp = s == '-', GRP[i]
    ok = np.isin(grp, USE)
    mol, inwin, seqs = {}, [], []
    for rd in BAM.fetch(r[f'{g}_seq'], max(0, x - 1), y):
        if rd.is_reverse != rev or rd.is_secondary or rd.is_supplementary or rd.reference_start + 1 < x or rd.reference_end > y:
            continue
        j = BC.get(rd.get_tag('CR'))
        if j is None or not ok[j] or rd.get_tag('NH') != 1:
            continue
        w = bool(rd.reference_end >= wl and rd.reference_start + 1 <= wh)
        k = (j, rd.get_tag('UR'))
        m = mol.get(k)
        if m is None:                                        # the molecule's first read gives its sequence
            mol[k] = len(inwin); inwin.append(w)
            q = rd.query_sequence.encode(); seqs.append(revcomp(q) if rev else q)
        elif w:
            inwin[m] = True
    if not mol:
        return None
    pj = np.fromiter((k[0] for k in mol), int, len(mol))
    f = kmer_flags(seqs, GIDX.get(r.gene_id, -1))
    M = np.column_stack([np.ones(len(pj), bool), inwin, f])
    gg = grp[pj]
    return r.gene_id, np.bincount(pj, minlength=len(UNITS)), [(q, *M[gg == q].sum(0)) for q in USE if (gg == q).any()]


def chunk(c):
    global BAM
    if BAM is None:
        BAM = open_bam(a.bam, a.index_dir)
    return [x for x in map(one, range(*c)) if x]


os.makedirs(a.out, exist_ok=True)
ids, mats, caps = [], [], []
with Pool(a.procs) as p:
    step = 100
    for k, res in enumerate(p.imap_unordered(chunk, [(i, min(i + step, len(L))) for i in range(0, len(L), step)])):
        for gene, n, c in res:
            ids.append(gene); mats.append(n); caps += [(gene, *x) for x in c]
        if k % 50 == 0:
            print(f'  {min((k + 1) * step, len(L))}/{len(L)} regions, {time.time() - t0:.0f} s', flush=True)
base = f'{a.out}/{a.genome}_pool{a.pool}'
keep = np.isin(GRP, USE).any(0)
M = pd.DataFrame(np.array(mats), index=pd.Index(ids, name='gene_id'), columns=UNITS).loc[:, keep].sort_index()
M.to_csv(f'{base}.counts.tsv.gz', sep='\t')
C = pd.DataFrame(caps, columns=['gene_id', 'group'] + COLS)
C.to_csv(f'{base}.capture.tsv.gz', sep='\t', index=False)
for q, d in C.groupby('group'):
    print(f'{a.genome} pool {a.pool} {q}: {d.total.sum():,} molecules; ' + ', '.join(f'{c} {d[c].sum() / d.total.sum():.1%}' for c in COLS[1:]))
print(f'wrote {base}.* in {time.time() - t0:.0f} s')
