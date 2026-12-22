"""
call_ends.py
------------
Step 05: turns the poly-A sites of step 04 into 3' end calls, compares PT with B73, and sets the counting regions.

Sites. PT sites are moved to B73 coordinates through the alignment of the two loci, then sites of all plants are grouped
(greedy: the strongest position takes everything within --merge bp). PT sites more than --merge bp from any aligned base
are kept apart as PT-specific sequence, B73 sites likewise as B73-specific. A site is dropped when the genome right after
it is A-rich in either genome (>= 7 A in 10 bp, or 6 in a row): oligo-dT can prime there without a poly-A tail, and
dropping it in both genomes keeps the comparison fair. Sites carrying < --min-use of a group's tail molecules are noise.
Sites past the annotated end are accepted only while each lies within --link bp of the previous end, so transcripts from
unrelated downstream sequence are not taken for a longer UTR.
Classes (genes with >= --min-tail tail molecules in both groups); "main" = most used site:
  same_end        same main site, or no clear change in site use
  usage_shift     different main site, but the PT main site is also used (>= 10%) in B73/B73 plants
  new_site        the PT main site is hardly used in B73/B73 plants, though B73 has the sequence
  novel_sequence  the PT or the B73 main site lies in sequence the other genome does not have there
shift_bp = PT main site minus B73 main site along the B73 transcript, positive = longer in PT. For novel_sequence, which
has no common coordinate, it is the difference in distance from the stop codon.
A different main site needs a total variation distance >= --min-tvd between the site-use profiles and FDR < 0.05.
The same comparison of B73/B73 RILs with the B73 checks (both on B73) gives the false-positive rate.
Regions. The gene's counting region ends at the furthest accepted site of either genome, at the matching base in both.

Output: sites.tsv.gz, ends.tsv.gz (one row per gene), regions.tsv (loci.tsv + b_end_rel, p_end_rel),
        B73_3prime_ends.bed and PT_3prime_ends.bed (accepted sites, name = gene|use), call_ends_report.txt
Date: 2026-12-22
"""
import argparse, glob, re, sys, os
from collections import defaultdict
import numpy as np, pandas as pd
from scipy.stats import chi2_contingency
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'pt_kmer_check', 'scripts'))
from kmerlib import read_fasta
from endlib import UPSTREAM, load_lifts, to_pos

ap = argparse.ArgumentParser()
ap.add_argument('--collected', required=True); ap.add_argument('--loci', required=True)
ap.add_argument('--ref', required=True, help='step 01 folder (loci FASTAs, loci.paf)')
ap.add_argument('--out', required=True)
ap.add_argument('--merge', type=int, default=24); ap.add_argument('--link', type=int, default=1500)
ap.add_argument('--min-use', type=float, default=0.05); ap.add_argument('--min-tail', type=int, default=20)
ap.add_argument('--min-tvd', type=float, default=0.2)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
LOG = []


def say(s=''):
    print(s, flush=True); LOG.append(s)


L = pd.read_csv(a.loci, sep='\t', dtype={'b_seq': str, 'p_seq': str}).set_index('gene_id', drop=False)
files = sorted(glob.glob(f'{a.collected}/*_pool*.tsv.gz'))
C = pd.concat([pd.read_csv(f, sep='\t') for f in files]).groupby(['gene_id', 'group', 'kind', 'rel']).n.sum().reset_index()
say(f'{len(files)} files from step 04: ' + ', '.join(os.path.basename(f) for f in files))
for q in ('BB', 'ctrl', 'PP'):
    t, s = (C.n[(C.group == q) & (C.kind == k)].sum() for k in ('total', 'site'))
    say(f'  {q:5s} {t:12,} molecules, {s:11,} with a poly-A tail ({s / max(t, 1):.1%})')
SEQ = {'b': dict(read_fasta(f'{a.ref}/B73_loci.fa')), 'p': dict(read_fasta(f'{a.ref}/PT_loci.fa'))}
LIFT = load_lifts(f'{a.ref}/loci.paf')
D = defaultdict(lambda: defaultdict(dict))
for gene, grp, rel, n in C[C.kind == 'site'][['gene_id', 'group', 'rel', 'n']].itertuples(index=False):
    D[gene][grp][int(rel)] = int(n)
Q = {}
for (gene, grp), d in C[C.kind == 'last'].groupby(['gene_id', 'group']):
    cs = d.sort_values('rel'); Q[gene, grp] = cs.rel.to_numpy()[np.searchsorted(cs.n.cumsum(), .9 * cs.n.sum())]
TOT = C[C.kind == 'total'].set_index(['gene_id', 'group']).n


def a_rich(g, gene, rel):
    i = UPSTREAM + int(rel) + 1
    s = SEQ[g][gene][max(i, 0):i + 10]
    return s.count(b'A') >= 7 or b'AAAAAA' in s


def cluster(pos):
    """pos: {coordinate: weight} -> list of (peak, members)"""
    left, out = dict(pos), []
    while left:
        p = max(left, key=lambda k: (left[k], -k))
        mem = [k for k in left if abs(k - p) <= a.merge]
        out.append((p, mem))
        for k in mem:
            del left[k]
    return out


GR = ('PP', 'BB', 'ctrl')
sites, genes = [], []


def compare(S, x, y, gene):
    """Site use of group x against group y over the accepted sites S."""
    nx, ny = np.array([s[x] for s in S], float), np.array([s[y] for s in S], float)
    if nx.sum() < a.min_tail or ny.sum() < a.min_tail:
        return None
    ux, uy = nx / nx.sum(), ny / ny.sum()
    i, j = int(ux.argmax()), int(uy.argmax())
    m = (nx + ny) >= 5
    p = chi2_contingency(np.array([nx[m], ny[m]]))[1] if m.sum() > 1 else 1.0
    return dict(i=i, j=j, tvd=.5 * np.abs(ux - uy).sum(), p=p, use_other=uy[i])


for r in L[L.overlap == 0].itertuples():
    gene = r.gene_id
    lf = LIFT.get(gene)
    d = D.get(gene, {})
    lo = -100 if r.source.startswith('cds') else r.b_start_rel
    al, bp, npt = defaultdict(float), defaultdict(lambda: dict.fromkeys(GR, 0)), defaultdict(int)
    tot = {q: max(sum(d.get(q, {}).values()), 1) for q in GR}
    for rel, n in d.get('PP', {}).items():
        if rel < lo:
            continue
        b, dist = lf.p2b(rel) if lf else (np.nan, np.inf)
        if dist <= a.merge:
            al[int(b)] += n / tot['PP']; bp[int(b)]['PP'] += n
        else:
            npt[rel] += n
    for q in ('BB', 'ctrl'):
        for rel, n in d.get(q, {}).items():
            if rel >= lo:
                al[rel] += n / tot[q]; bp[rel][q] += n
    S = []
    for peak, mem in cluster(al):
        s = dict(b=float(peak), p=np.nan, only='')
        if lf:
            y, dist = lf.b2p(peak)
            s.update(p=y, only='' if dist <= a.merge else 'B73')
        else:
            s['only'] = 'B73'
        s.update({q: sum(bp[k][q] for k in mem) for q in GR}); S.append(s)
    for peak, mem in cluster(npt):
        S.append(dict(b=lf.p2b(peak)[0] if lf else np.nan, p=float(peak), only='PT', PP=sum(npt[k] for k in mem), BB=0, ctrl=0))
    for s in S:
        s['a_rich'] = int((s['only'] != 'PT' and a_rich('b', gene, s['b'])) or (s['only'] != 'B73' and a_rich('p', gene, s['p'])))
    good = [s for s in S if not s['a_rich']]
    gt = {q: max(sum(s[q] for s in good), 1) for q in GR}
    acc = set()
    for g, base, qs, skip in (('b', r.b_base_rel, ('BB', 'ctrl'), 'PT'), ('p', r.p_base_rel, ('PP',), 'B73')):
        end = base
        for k, s in sorted(((k, s) for k, s in enumerate(good) if s['only'] != skip and not np.isnan(s[g])), key=lambda t: t[1][g]):
            if max(s[q] / gt[q] for q in qs) < a.min_use or max(s[q] for q in qs) < 3:
                continue
            if s[g] <= end + a.link:
                acc.add(k); end = max(end, s[g])
    for k, s in enumerate(good):
        s['accepted'] = int(k in acc)
    A = [s for s in good if s['accepted']]
    # counting region: furthest accepted site or annotated end, matched between the genomes
    be, pe = [r.b_base_rel], [r.p_base_rel]
    if lf:
        be.append(lf.p2b(r.p_base_rel)[0]); pe.append(lf.b2p(r.b_base_rel)[0])
    be += [s['b'] for s in A]; pe += [s['p'] for s in A]
    o = dict(gene_id=gene, source=r.source, b_end_rel=int(min(np.nanmax(be), r.b_hi_rel)), p_end_rel=int(min(np.nanmax(pe), r.p_hi_rel)),
             aligned=int(lf is not None), n_sites=len(A), q90_last_BB=Q.get((gene, 'BB'), np.nan), q90_last_PP=Q.get((gene, 'PP'), np.nan))
    for q in GR:
        o[f'molecules_{q}'] = int(TOT.get((gene, q), 0)); o[f'tail_{q}'] = int(sum(s[q] for s in A))
    for tag, x, y in (('', 'PP', 'BB'), ('null_', 'ctrl', 'BB')):
        c = compare(A, x, y, gene) if A else None
        if c is None:
            continue
        sx, sy = A[c['i']], A[c['j']]
        o.update({f'{tag}tvd': c['tvd'], f'{tag}p': c['p'], f'{tag}main_differs': int(c['i'] != c['j']), f'{tag}use_of_main_in_BB': c['use_other']})
        if tag == '':
            novel = sx['only'] == 'PT' or sy['only'] == 'B73'
            sh = (sx['p'] if sx['only'] != 'B73' else sx['b']) - (sy['b'] if sy['only'] != 'PT' else sy['p']) if novel else sx['b'] - sy['b']     # novel: distance from the anchor in each genome
            o.update(main_BB_b=sy['b'], main_BB_p=sy['p'], main_PP_b=sx['b'], main_PP_p=sx['p'], novel=int(novel), raw_shift=sh)
        else:
            o.update(null_raw_shift=sx['b'] - sy['b'], null_novel=0)
    genes.append(o)
    for s in S:
        sites.append(dict(gene_id=gene, b_rel=s['b'], p_rel=s['p'], only_in=s['only'], a_rich=s['a_rich'], accepted=s.get('accepted', 0),
                          **{f'n_{q}': s[q] for q in GR}, **{f'use_{q}': s[q] / gt[q] if not s['a_rich'] else np.nan for q in GR}))
G, S = pd.DataFrame(genes), pd.DataFrame(sites)


def bh(p):
    ok = p.notna(); q = pd.Series(np.nan, index=p.index); v = p[ok].sort_values()
    x = (v * len(v) / np.arange(1, len(v) + 1))[::-1].cummin()[::-1].clip(upper=1); q[x.index] = x
    return q


for tag in ('', 'null_'):
    if f'{tag}p' not in G:
        G[[f'{tag}{c}' for c in ('tvd', 'p', 'main_differs', 'use_of_main_in_BB', 'raw_shift', 'novel')]] = np.nan
    G[f'{tag}q'] = bh(G[f'{tag}p'])
    ch = G[f'{tag}main_differs'].eq(1) & (G[f'{tag}tvd'] >= a.min_tvd) & (G[f'{tag}q'] < .05)
    G[f'{tag}end_class'] = np.select([G[f'{tag}p'].isna(), ~ch, G[f'{tag}novel'].eq(1), G[f'{tag}use_of_main_in_BB'] >= .1],
                                     ['not_called', 'same_end', 'novel_sequence', 'usage_shift'], 'new_site')
    G[f'{tag}shift_bp'] = np.where(G[f'{tag}p'].isna(), np.nan, np.where(ch, G[f'{tag}raw_shift'], 0))
G = G.drop(columns=['raw_shift', 'null_raw_shift', 'novel', 'null_novel'], errors='ignore')
S.to_csv(f'{a.out}/sites.tsv.gz', sep='\t', index=False, float_format='%.4g')
G.to_csv(f'{a.out}/ends.tsv.gz', sep='\t', index=False, float_format='%.5g')
L.reset_index(drop=True).merge(G[['gene_id', 'b_end_rel', 'p_end_rel']], on='gene_id').to_csv(f'{a.out}/regions.tsv', sep='\t', index=False, float_format='%.10g')
A = S[S.accepted == 1].join(L[['b_seq', 'b_strand', 'b_anchor', 'p_seq', 'p_strand', 'p_anchor']], on='gene_id')
for g, name, skip, use in (('b', 'B73', 'PT', 'BB'), ('p', 'PT', 'B73', 'PP')):
    x = A[(A.only_in != skip) & A[f'{g}_rel'].notna() & (A[f'use_{use}'] >= a.min_use)]
    pos = np.where(x[f'{g}_strand'] == '+', x[f'{g}_anchor'] + x[f'{g}_rel'], x[f'{g}_anchor'] - x[f'{g}_rel']).astype(int)
    pd.DataFrame(dict(c=x[f'{g}_seq'], s=pos - 1, e=pos, n=x.gene_id + '|' + x[f'use_{use}'].round(2).astype(str), v=(1000 * x[f'use_{use}']).astype(int),
                      t=x[f'{g}_strand'])).sort_values(['c', 's']).to_csv(f'{a.out}/{name}_3prime_ends.bed', sep='\t', header=False, index=False)

say(f'\nloci: {len(G)} ({G.source.value_counts().to_dict()}); aligned between the genomes: {G.aligned.sum()}')
say(f'poly-A sites: {len(S)}, A-rich (dropped) {S.a_rich.sum()}, accepted {S.accepted.sum()}')
for tag, name in (('', 'PT/PT vs B73/B73'), ('null_', 'B73 checks vs B73/B73 (null)')):
    k = G[G[f'{tag}end_class'] != 'not_called']; n = max(len(k), 1)
    say(f'\n{name}: {len(k)} genes with >= {a.min_tail} tail molecules in both')
    for c in ('same_end', 'usage_shift', 'new_site', 'novel_sequence'):
        x = k[k[f'{tag}end_class'] == c]; sh = x[f'{tag}shift_bp']
        say(f'  {c:15s} {len(x):6d} ({len(x) / n:6.1%})' + ('' if c == 'same_end' or not len(x) else
            f'   longer {(sh > 0).sum()}, shorter {(sh < 0).sum()}, median |shift| {sh.abs().median():.0f} bp'))
open(f'{a.out}/call_ends_report.txt', 'w').write('\n'.join(LOG) + '\n')
