"""
collect_ends.py
---------------
Step 04: per gene, where do molecules end? One pool and one genome per call.

Each allele is read on its own genome, so no read has to align across B73-PT differences:
  --genome B73   plants that are B73/B73 at the gene (BB) and the B73 checks (ctrl)
  --genome PT    plants that are PT/PT at the gene (PP)
Reads: uniquely mapped, on the gene's strand, both ends inside the wide locus of loci.tsv. The raw barcode and UMI tags
(CR, UR) are used, with the barcode corrected here (1 mismatch), because STARsolo writes CB/UB = "-" for reads outside
annotated genes, and those are the reads that show an unannotated 3' end. One molecule = plant x gene x raw UMI.
  site   molecules with a read that runs into the poly-A tail give the exact end (endlib.tail_site)
  last   3' end of the furthest read of every molecule, in 25-bp bins (support for genes with few tail reads)

Output: <out>/<genome>_pool<N>.tsv.gz (gene_id, group, kind = site / last / total, rel, n)
Date: 2026-12-22
"""
import argparse, gzip, os, time
from collections import Counter
from multiprocessing import Pool
import numpy as np, pandas as pd
from endlib import load_groups, open_bam, tail_site, to_pos, to_rel

ap = argparse.ArgumentParser()
ap.add_argument('--genome', choices=['B73', 'PT'], required=True); ap.add_argument('--pool', type=int, required=True)
ap.add_argument('--bam', required=True); ap.add_argument('--index-dir', required=True)
ap.add_argument('--loci', required=True); ap.add_argument('--plants', required=True)
ap.add_argument('--calls', required=True); ap.add_argument('--out', required=True)
ap.add_argument('--tail-min', type=int, default=8); ap.add_argument('--procs', type=int, default=4)
a = ap.parse_args()
t0 = time.time()
g = a.genome[0].lower()
L = pd.read_csv(a.loci, sep='\t', dtype={f'{g}_seq': str})
L = L[L.overlap == 0].sort_values([f'{g}_seq', f'{g}_anchor']).reset_index(drop=True)
BC, UNITS, GRP = load_groups(a.plants, a.calls, a.pool, L.gene_id)
USE = {'B73': ('BB', 'ctrl'), 'PT': ('PP',)}[a.genome]
BAM = None


def one(i):
    r = L.iloc[i]
    s, an = r[f'{g}_strand'], int(r[f'{g}_anchor'])
    lo_rel, hi_rel = int(r[f'{g}_start_rel']) - 200, int(r[f'{g}_hi_rel'])
    x, y = sorted((to_pos(lo_rel, an, s), to_pos(hi_rel, an, s)))
    rev, grp = s == '-', GRP[i]
    ok = np.isin(grp, USE)
    site, last = {}, {}
    for rd in BAM.fetch(r[f'{g}_seq'], max(0, x - 1), y):
        if rd.is_reverse != rev or rd.is_secondary or rd.is_supplementary or rd.reference_start + 1 < x or rd.reference_end > y:
            continue
        j = BC.get(rd.get_tag('CR'))
        if j is None or not ok[j] or rd.get_tag('NH') != 1:
            continue
        k = (j, rd.get_tag('UR'))
        e = to_rel(rd.reference_start + 1 if rev else rd.reference_end, an, s)
        if e > last.get(k, -10 ** 9):
            last[k] = e
        t = tail_site(rd, rev, a.tail_min)
        if t is not None:
            t = to_rel(t, an, s)
            if t > site.get(k, -10 ** 9):
                site[k] = t
    out = Counter()
    for (j, _), v in site.items():
        out[grp[j], 'site', v] += 1
    for (j, _), v in last.items():
        out[grp[j], 'last', v // 25 * 25] += 1; out[grp[j], 'total', 0] += 1
    return [(r.gene_id, *k, n) for k, n in out.items()]


def chunk(c):
    global BAM
    if BAM is None:
        BAM = open_bam(a.bam, a.index_dir)
    return [x for i in range(*c) for x in one(i)]


os.makedirs(a.out, exist_ok=True)
dest = f'{a.out}/{a.genome}_pool{a.pool}.tsv.gz'
tot = Counter()
with Pool(a.procs) as p, gzip.open(dest + '.tmp', 'wt') as o:
    o.write('gene_id\tgroup\tkind\trel\tn\n')
    step = 100
    for k, res in enumerate(p.imap_unordered(chunk, [(i, min(i + step, len(L))) for i in range(0, len(L), step)])):
        for x in res:
            o.write('\t'.join(map(str, x)) + '\n'); tot[x[1], x[2]] += x[4]
        if k % 50 == 0:
            print(f'  {min((k + 1) * step, len(L))}/{len(L)} loci, {time.time() - t0:.0f} s', flush=True)
os.replace(dest + '.tmp', dest)
for q in USE:
    print(f'{a.genome} pool {a.pool} {q}: {tot[q, "total"]:,} molecules, {tot[q, "site"]:,} with a poly-A tail '
          f'({tot[q, "site"] / max(tot[q, "total"], 1):.1%})')
print(f'wrote {dest} in {time.time() - t0:.0f} s')
