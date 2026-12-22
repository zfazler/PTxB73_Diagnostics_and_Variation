"""
make_loci.py
------------
Step 01: defines, for every B73 gene, the same locus in both genomes, wide enough to see 3' ends that fall outside the
count windows used so far, plus the plant table and a PT GTF for STAR.

Anchor (rel 0) and span of a gene:
  cds     B73: stop codon of the representative transcript. PT: the end of the same coding sequence's spliced hit in
          PT HiLo (gene_catalog step 03, b73_to_pt.paf.gz; needs >= --min-qcov coverage and its last base within 60 bp
          of the end). When the gene has a projected 3' window in PT, the hit must lie next to that window. Without a
          window, the best hit on the same chromosome is used.
  window  no usable coding-sequence hit, but a projected window: anchor = end of the 3' window in both genomes, span
          starts 1 kb upstream of the window.
Downstream the locus runs max(5 kb, annotated 3' UTR + 2 kb) past the anchor in both genomes, cut where the coding
sequence of the next gene on the same strand begins (PT: PT gene models and the hits of the other B73 genes).
Genes whose locus overlaps another gene's coding sequence on the same strand are flagged (overlap = 1) and left out later.

Output (--out): loci.tsv (per gene: <g>_seq, strand, anchor, start_rel, base_rel = annotated / projected 3' end,
                hi_rel, win_lo, win_hi = the padded count window, for g = b and p), B73_loci.fa, PT_loci.fa
                (sense strand, from 1,500 bp upstream of the anchor), plants.tsv, PT.gtf
Date: 2026-12-22
"""
import argparse, gzip, os, re, sys, time
from collections import defaultdict
import numpy as np, pandas as pd, pysam
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'pt_kmer_check', 'scripts'))
from kmerlib import open_text, revcomp
from endlib import UPSTREAM, to_pos, to_rel

ap = argparse.ArgumentParser()
ap.add_argument('--b73-fa', required=True); ap.add_argument('--b73-gff', required=True)
ap.add_argument('--pt-fa', required=True); ap.add_argument('--pt-gff', required=True)
ap.add_argument('--b73-genes', required=True, help='B73_genes.tsv (gene_catalog step 01)')
ap.add_argument('--pt-genes', required=True, help='PT_genes.tsv (gene_catalog step 01)')
ap.add_argument('--hits', required=True, help='b73_to_pt.paf.gz (gene_catalog step 03)')
ap.add_argument('--windows', required=True, help='gene_windows.tsv (pt_kmer_check step 01)')
ap.add_argument('--barcode-maps', required=True, help='folder with pool_N_barcode_map.tsv')
ap.add_argument('--plant-meta', required=True, help='plant_metadata_corrected.csv (sample_id -> geno_plant_id)')
ap.add_argument('--units', required=True, help='dkHMM export units.tsv')
ap.add_argument('--out', required=True)
ap.add_argument('--down', type=int, default=5000)
ap.add_argument('--min-qcov', type=float, default=0.8)
ap.add_argument('--min-id', type=float, default=0.85, help='identity needed for a hit when there is no window')
ap.add_argument('--pad-up', type=int, default=1000); ap.add_argument('--pad-down', type=int, default=300)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
t0 = time.time()


def log(m):
    print(f'[{time.time() - t0:5.0f} s] {m}', flush=True)


def norm(x):
    return re.sub(r'^(chr)0*(\d+)$', r'\1\2', str(x), flags=re.I).lower()


# ---------------------------------------------------------------- plants
meta = pd.read_csv(a.plant_meta, dtype=str)
units = pd.read_csv(a.units, sep='\t', dtype=str).drop_duplicates('unit_id').set_index('unit_id')
pl = pd.concat([pd.read_csv(f'{a.barcode_maps}/pool_{p}_barcode_map.tsv', sep='\t', dtype=str).assign(pool=p)
                for p in range(1, 5) if os.path.exists(f'{a.barcode_maps}/pool_{p}_barcode_map.tsv')])
pl['unit_id'] = pl.sample_id.map(meta.drop_duplicates('sample_id').set_index('sample_id').geno_plant_id)
pl['role'] = pl.unit_id.map(units.role).fillna('none')
pl[['pool', 'barcode', 'sample_id', 'unit_id', 'role']].to_csv(f'{a.out}/plants.tsv', sep='\t', index=False)
log(f'plants: {len(pl)} barcodes in {pl.pool.nunique()} pools; roles {pl.role.value_counts().to_dict()}')

# ---------------------------------------------------------------- genes, coding spans, PT GTF
fa = {'b': pysam.FastaFile(a.b73_fa), 'p': pysam.FastaFile(a.pt_fa)}


def spans(gff, genes, gtf=None, refs=()):
    """CDS (else exon) span of each gene's representative transcript; optionally writes all exons as GTF."""
    g = pd.read_csv(genes, sep='\t', dtype={'seq': str})
    want = {t: ('CDS' if k == 'cds' else 'exon') for t, k in zip(g.tx, g.seq_type)}
    ext, tx2g = {}, {}
    by = {norm(r): r for r in refs}
    out = open(gtf, 'w') if gtf else None
    with open_text(gff, 'rt') as f:
        for line in f:
            p = line.rstrip('\n').split('\t')
            if line.startswith('#') or len(p) < 9:
                continue
            at = dict(kv.split('=', 1) for kv in p[8].split(';') if '=' in kv)
            if p[2] not in ('exon', 'CDS'):
                if 'ID' in at and 'Parent' in at:
                    tx2g[at['ID']] = at['Parent']
                continue
            for t in at.get('Parent', '').split(','):
                if want.get(t) == p[2]:
                    lo, hi = ext.get(t, (10 ** 12, 0))
                    ext[t] = (min(lo, int(p[3])), max(hi, int(p[4])))
                if out and p[2] == 'exon' and norm(p[0]) in by:
                    out.write('\t'.join([by[norm(p[0])], 'gff', 'exon', p[3], p[4], '.', p[6], '.',
                                         f'gene_id "{tx2g.get(t, t)}"; transcript_id "{t}";']) + '\n')
    if out:
        out.close()
    g['lo'] = [ext.get(t, (np.nan,) * 2)[0] for t in g.tx]
    g['hi'] = [ext.get(t, (np.nan,) * 2)[1] for t in g.tx]
    return g.dropna(subset=['lo', 'hi']).astype({'lo': int, 'hi': int})


gb = spans(a.b73_gff, a.b73_genes)
gp = spans(a.pt_gff, a.pt_genes, f'{a.out}/PT.gtf', fa['p'].references)
log(f'genes with a coding span: B73 {len(gb)}, PT {len(gp)}; wrote PT.gtf')
w = pd.read_csv(a.windows, sep='\t', dtype={'chrom': str, 'pt_contig': str}).set_index('gene_id')

# ---------------------------------------------------------------- coding-sequence hits in PT
hits = defaultdict(list)
with gzip.open(a.hits, 'rt') as f:
    for line in f:
        p = line.rstrip('\n').split('\t')
        ql, qs, qe = int(p[1]), int(p[2]), int(p[3])
        if (qe - qs) / ql < a.min_qcov or ql - qe > 60:
            continue
        t = {x[:2]: x[5:] for x in p[12:]}
        miss = ql - qe
        ts, te = int(p[7]) + 1, int(p[8])
        s = p[4]
        hits[p[0]].append(dict(seq=p[5], s=s, stop=te + miss if s == '+' else ts - miss,
                               start=ts if s == '+' else te, ident=1 - float(t.get('de', 0)), AS=int(t.get('AS', 0))))

rows = []
for r in gb.itertuples():
    x = w.loc[r.gene_id] if r.gene_id in w.index else None
    hasw = x is not None and x.has_pt_window == 1
    s = r.strand
    stop, start = (r.hi, r.lo) if s == '+' else (r.lo, r.hi)
    d = dict(gene_id=r.gene_id, b_seq=r.seq, b_strand=s, has_window=int(hasw))
    if x is not None:
        wl, wh = int(x.b73_win_start), int(x.b73_win_end)
        d['b_win_lo'], d['b_win_hi'] = (wl - a.pad_up, wh + a.pad_down) if s == '+' else (wl - a.pad_down, wh + a.pad_up)
        bend = wh if s == '+' else wl
    else:
        bend = r.end if s == '+' else r.start
    if hasw:
        ps, d['p_win_lo'], d['p_win_hi'] = x.pt_strand, int(x.pt_start), int(x.pt_end)
        pend = d['p_win_hi'] - a.pad_down if ps == '+' else d['p_win_lo'] + a.pad_down
        pwst = d['p_win_lo'] + a.pad_up if ps == '+' else d['p_win_hi'] - a.pad_up
    h = hits.get(r.gene_id, [])
    if hasw:                                             # hit next to the projected window (B73 UTR length + 10 kb)
        lim = abs(bend - stop) + 10_000
        h = [k for k in h if k['seq'] == x.pt_contig and k['s'] == ps and abs(k['stop'] - pend) <= lim]
    else:
        h = [k for k in h if norm(k['seq']) == norm(r.seq) and k['ident'] >= a.min_id]
    if h:
        k = max(h, key=lambda k: k['AS'])
        d.update(source='cds' if hasw else 'cds_no_window', p_seq=k['seq'], p_strand=k['s'], b_anchor=stop, p_anchor=k['stop'],
                 b_start_rel=to_rel(start, stop, s), p_start_rel=to_rel(k['start'], k['stop'], k['s']),
                 b_base_rel=max(0, to_rel(bend, stop, s)),
                 p_base_rel=max(0, to_rel(pend, k['stop'], k['s'])) if hasw else 0, cds_identity=k['ident'])
    elif hasw:
        bws = int(x.b73_win_start) if s == '+' else int(x.b73_win_end)
        d.update(source='window', p_seq=x.pt_contig, p_strand=ps, b_anchor=bend, p_anchor=pend,
                 b_start_rel=to_rel(bws, bend, s) - 1000, p_start_rel=to_rel(pwst, pend, ps) - 1000,
                 b_base_rel=0, p_base_rel=0)
    else:
        continue
    rows.append(d)
L = pd.DataFrame(rows)
log(f'loci: {len(L)} of {len(gb)} B73 genes; {L.source.value_counts().to_dict()}')

# ---------------------------------------------------------------- downstream limit and overlaps
D = np.maximum(a.down, L.b_base_rel + 2000)
gp['gene_id'] = 'model:' + gp.gene_id
for g, own in (('b', gb[['seq', 'strand', 'lo', 'hi', 'gene_id']]), ('p', None)):
    lo = np.where(L[f'{g}_strand'] == '+', L[f'{g}_anchor'] + L[f'{g}_start_rel'], L[f'{g}_anchor'])
    hi = np.where(L[f'{g}_strand'] == '+', L[f'{g}_anchor'], L[f'{g}_anchor'] - L[f'{g}_start_rel'])
    me = pd.DataFrame(dict(seq=L[f'{g}_seq'], strand=L[f'{g}_strand'], lo=lo, hi=hi, gene_id=L.gene_id))
    others = own if g == 'b' else pd.concat([gp[['seq', 'strand', 'lo', 'hi', 'gene_id']], me[L.source != 'window']])
    ix = {k: v.sort_values('lo') for k, v in others.groupby(['seq', 'strand'])}
    lim, ov = [], []
    for q in me.itertuples():
        o = ix.get((q.seq, q.strand))
        if o is None:
            lim.append(np.inf); ov.append(0); continue
        olo, ohi, oid = o.lo.to_numpy(), o.hi.to_numpy(), o.gene_id.to_numpy()
        m = ohi < q.lo if q.strand == '-' else olo > q.hi
        nxt = (olo[m].min() - q.hi if q.strand == '+' else q.lo - ohi[m].max()) if m.any() else np.inf
        c = (olo <= q.hi) & (ohi >= q.lo) & (oid != q.gene_id)
        if g == 'p':
            c &= ~np.char.startswith(oid.astype(str), 'model:')       # a PT model on the hit is the gene itself
        lim.append(nxt - 1); ov.append(int(c.any()))
    L[f'{g}_hi_rel'] = np.minimum(D, lim).astype(int)
    L[f'{g}_overlap'] = ov
L['overlap'] = ((L.b_overlap + L.p_overlap) > 0).astype(int)
log(f'loci overlapping another gene on the same strand: {int(L.overlap.sum())} (B73 {L.b_overlap.sum()}, PT {L.p_overlap.sum()}); '
    f'cut by the next gene before {a.down} bp: B73 {(L.b_hi_rel < D).sum()}, PT {(L.p_hi_rel < D).sum()}')

for g, name in (('b', 'B73'), ('p', 'PT')):
    with open(f'{a.out}/{name}_loci.fa', 'w') as o:
        for r in L.itertuples():
            seq, s, an, hi = (getattr(r, f'{g}_{k}') for k in ('seq', 'strand', 'anchor', 'hi_rel'))
            x, y = sorted((to_pos(-UPSTREAM, an, s), to_pos(hi, an, s)))
            ln = fa[g].get_reference_length(seq)
            q = fa[g].fetch(seq, max(x, 1) - 1, min(y, ln)).upper()
            q = 'N' * max(0, 1 - x) + q + 'N' * max(0, y - ln)
            o.write(f'>{r.gene_id}\n{q if s == "+" else revcomp(q.encode()).decode()}\n')
L.drop(columns=['b_overlap', 'p_overlap']).to_csv(f'{a.out}/loci.tsv', sep='\t', index=False, float_format='%.10g')
log('wrote loci.tsv, B73_loci.fa, PT_loci.fa')
