"""
classify_genes.py
-----------------
Step 04a of the gene-content catalog. Puts every B73 v5 gene and every PT HiLo gene into one of four classes from
three kinds of evidence:

  1. Whole-genome alignment (step 02: PT chromosome vs B73 chromosome, minimap2 asm10). Primary blocks of
     >= --min-block bp (mapq >= 5) are anchors. Each gene's midpoint is projected through the containing block (or
     the nearest one within --syn-dist) to its expected position in the other genome.
  2. Gene-to-genome mapping (step 03: each gene's representative coding sequence spliced-aligned to the whole other
     genome, minimap2 -x splice, up to 20 hits). For each hit: coverage of the coding sequence and identity
     (1 - gap-compressed divergence). A hit is "syntenic" if it lies within --syn-dist of the expected position.
  3. Pan-gene table (optional; MaizeGDB Pan-Zea v4): the pan-gene of each gene and whether the two partners share it.

Classes (per gene; the same rules for both genomes, "other" = the other genome):
  shared         best syntenic hit covers >= --cov-shared at >= --id-shared, AND an annotated gene of the other
                 genome overlaps that hit (the partner), AND the hit is not one of several equally good copies
  B73_only /     no hit anywhere in the other genome covers >= --cov-absent of the coding sequence, the gene has a WGA
  PT_only        anchor, and the expected interval in the other genome holds no assembly gap (N run)
  uncertain      everything else, with a reason:
                   no_wga_anchor        no alignment block within --syn-dist (position in the other genome unknown)
                   assembly_gap         no hit, but the expected interval holds an N run (absence not provable)
                   partial              syntenic hit below the coverage threshold (fragment, partial deletion)
                   divergent            syntenic hit with enough coverage but identity below the threshold
                   non_syntenic         good hits only away from the syntenic position (transposed / dispersed copy)
                   multicopy            two or more hits as good as the syntenic one (duplicated; reads ambiguous)
                   unannotated_in_other a good syntenic hit, but no gene model there (annotation problem)
                   pangene_conflict     no hit, but the pan-gene table puts a gene of the other genome in its pan-gene

Confidence: shared genes are "high" when the partner is reciprocal (its own syntenic partner is this gene) or both
are in the same pan-gene, else "medium". One-parent genes are "high" when the other genome's expected interval is
short (< half the gene's genomic span: the locus itself is deleted), else "medium" (the locus is there but holds
unrelated sequence). The expression check (expression_check.py) adds its verdict afterwards.

Also writes wga_blocks.tsv (the anchor blocks) and wga_inversions.tsv (inverted blocks >= 50 kb, merged within
100 kb), which summarize large-scale collinearity.

Run   : python classify_genes.py --ref DIR --wga DIR --b73-hits b73_to_pt.paf.gz --pt-hits pt_to_b73.paf.gz
                                 [--pangene table.tsv.gz|none] --out DIR [thresholds]
Date: 2026-12-21
"""
import argparse, glob, gzip, os, re, time
from collections import defaultdict
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('--ref', required=True, help='step 01 folder (B73_genes.tsv, PT_genes.tsv, *_gaps.bed)')
ap.add_argument('--wga', required=True, help='folder of step 02 PAFs (*.paf or *.paf.gz)')
ap.add_argument('--b73-hits', required=True, help='B73 genes aligned to the PT genome (PAF)')
ap.add_argument('--pt-hits', required=True, help='PT genes aligned to the B73 genome (PAF)')
ap.add_argument('--pangene', default='none')
ap.add_argument('--out', required=True)
ap.add_argument('--cov-shared', type=float, default=0.80)
ap.add_argument('--id-shared', type=float, default=0.90)
ap.add_argument('--cov-absent', type=float, default=0.30)
ap.add_argument('--syn-dist', type=int, default=1_000_000)
ap.add_argument('--min-block', type=int, default=5000)
ap.add_argument('--copy-delta', type=float, default=0.02, help='identity margin for an equally good extra copy')
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
t0 = time.time()
OTHER = {'B73': 'PT', 'PT': 'B73'}


def log(msg):
    print(f'[{time.time() - t0:6.0f} s] {msg}', flush=True)


def opn(p):
    return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)


def read_paf(path, cigar=False):
    rows = []
    with opn(path) as f:
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) < 12:
                continue
            tags = dict((t[:2], t[5:]) for t in p[12:])
            nm, bl = int(p[9]), int(p[10])
            ident = 1 - float(tags['de']) if 'de' in tags else (nm / bl if bl else 0.0)
            rows.append((p[0], int(p[1]), int(p[2]), int(p[3]), p[4], p[5], int(p[7]), int(p[8]), nm, bl,
                         int(p[11]), tags.get('tp', 'P'), int(tags.get('AS', nm)), ident)
                        + ((tags.get('cg', ''),) if cigar else ()))
    return pd.DataFrame(rows, columns=['qname', 'qlen', 'qs', 'qe', 'strand', 'tname', 'ts', 'te', 'nmatch', 'blen',
                                       'mapq', 'tp', 'AS', 'identity'] + (['cg'] if cigar else []))


CG = re.compile(r'(\d+)([MIDNSHP=X])')


def cigar_arrays(cg):
    """CIGAR -> (T, Q, both): target and query offsets at the start of each run of operations, and whether the run
    consumes both sequences (match / mismatch). Consecutive M, =, X are merged into one run."""
    ops = CG.findall(cg)
    if not ops:
        return None
    n = np.array([int(x) for x, _ in ops], dtype=np.int64)
    o = np.array([y for _, y in ops])
    both = np.isin(o, ['M', '=', 'X'])
    tcons = both | np.isin(o, ['D', 'N'])
    qcons = both | (o == 'I')
    keep = np.ones(len(o), bool)
    keep[1:] = ~(both[1:] & both[:-1])                       # start of a new run
    run = np.cumsum(keep) - 1
    tl = np.bincount(run, weights=n * tcons).astype(np.int64)
    ql = np.bincount(run, weights=n * qcons).astype(np.int64)
    T = np.concatenate([[0], np.cumsum(tl)[:-1]])
    Q = np.concatenate([[0], np.cumsum(ql)[:-1]])
    return T, Q, both[keep]


# ---------------------------------------------------------------- inputs
genes = {G: pd.read_csv(f'{a.ref}/{G}_genes.tsv', sep='\t', dtype={'seq': str}) for G in ('B73', 'PT')}
gaps = {}
for G in ('B73', 'PT'):
    gb = pd.read_csv(f'{a.ref}/{G}_gaps.bed', sep='\t', header=None, names=['seq', 's', 'e'], dtype={'seq': str})
    gaps[G] = {s: (d.s.to_numpy(), d.e.to_numpy()) for s, d in gb.sort_values(['seq', 's']).groupby('seq')}
log(f'genes: B73 {len(genes["B73"])}, PT {len(genes["PT"])}')

files = sorted(glob.glob(f'{a.wga}/*.paf')) + sorted(glob.glob(f'{a.wga}/*.paf.gz'))
if not files:
    raise SystemExit(f'no PAF files in {a.wga}')
w = pd.concat([read_paf(f, cigar=True) for f in files], ignore_index=True)
log(f'WGA: {len(w)} alignments in {len(files)} files, {w.blen.sum() / 1e6:.0f} Mb aligned')
blk = w[(w.tp == 'P') & (w.mapq >= 5) & ((w.te - w.ts) >= a.min_block)].copy()
# B73 = target, PT = query
blk = blk.rename(columns={'tname': 'b73_seq', 'ts': 'b73_s', 'te': 'b73_e', 'qname': 'pt_seq', 'qs': 'pt_s',
                          'qe': 'pt_e'})[['b73_seq', 'b73_s', 'b73_e', 'pt_seq', 'pt_s', 'pt_e', 'strand', 'identity',
                                          'mapq', 'cg']].reset_index(drop=True)
CIG = [cigar_arrays(c) for c in blk.cg]
blk = blk.drop(columns='cg')
del w
blk.to_csv(f'{a.out}/wga_blocks.tsv', sep='\t', index=False, float_format='%.4f')


def map_through(b, pos, G):
    """Exact position in the other genome of 0-based position pos of genome G inside block b (via its CIGAR).
    Positions inside an indel map to the indel's edge."""
    r = blk.iloc[b]
    c = CIG[b]
    if G == 'B73':
        off = pos - r.b73_s
        if c is None:
            frac = off / max(r.b73_e - r.b73_s, 1)
            q = frac * (r.pt_e - r.pt_s)
        else:
            T, Q, both = c
            k = max(np.searchsorted(T, off, 'right') - 1, 0)
            q = Q[k] + (off - T[k] if both[k] else 0)
        return int(r.pt_s + q) if r.strand == '+' else int(r.pt_e - q)
    off = pos - r.pt_s if r.strand == '+' else r.pt_e - pos
    if c is None:
        return int(r.b73_s + off / max(r.pt_e - r.pt_s, 1) * (r.b73_e - r.b73_s))
    T, Q, both = c
    k = max(np.searchsorted(Q, off, 'right') - 1, 0)
    return int(r.b73_s + T[k] + (off - Q[k] if both[k] else 0))
log(f'anchor blocks: {len(blk)} (>= {a.min_block} bp), covering {(blk.b73_e - blk.b73_s).sum() / 1e6:.0f} Mb of B73 '
    f'and {(blk.pt_e - blk.pt_s).sum() / 1e6:.0f} Mb of PT')

# inverted blocks >= 50 kb, merged when within 100 kb on B73
inv = blk[blk.strand == '-'].sort_values(['b73_seq', 'b73_s'])
merged = []
for s, d in inv.groupby('b73_seq'):
    cur = None
    for r in d.itertuples():
        if cur and r.b73_s - cur[2] <= 100_000 and r.pt_seq == cur[3]:
            cur = [cur[0], cur[1], max(cur[2], r.b73_e), cur[3], min(cur[4], r.pt_s), max(cur[5], r.pt_e), cur[6] + 1]
        else:
            if cur:
                merged.append(cur)
            cur = [s, r.b73_s, r.b73_e, r.pt_seq, r.pt_s, r.pt_e, 1]
    if cur:
        merged.append(cur)
inv = pd.DataFrame(merged, columns=['b73_seq', 'b73_s', 'b73_e', 'pt_seq', 'pt_s', 'pt_e', 'n_blocks'])
inv = inv[(inv.b73_e - inv.b73_s) >= 50_000]
inv.to_csv(f'{a.out}/wga_inversions.tsv', sep='\t', index=False)
log(f'inverted segments >= 50 kb: {len(inv)} ({(inv.b73_e - inv.b73_s).sum() / 1e6:.1f} Mb of B73)')


def side_blocks(G):
    """Blocks seen from genome G: own seq/start/end, other seq/start/end, strand."""
    if G == 'B73':
        return blk.rename(columns={'b73_seq': 'seq', 'b73_s': 's', 'b73_e': 'e', 'pt_seq': 'oseq', 'pt_s': 'os',
                                   'pt_e': 'oe'})
    return blk.rename(columns={'pt_seq': 'seq', 'pt_s': 's', 'pt_e': 'e', 'b73_seq': 'oseq', 'b73_s': 'os',
                               'b73_e': 'oe'})


def project(G, g):
    """Expected position of each gene of G in the other genome. Returns a DataFrame indexed like g:
      proj_seq, proj_pos   the gene midpoint mapped through the block containing it (exact, via the CIGAR), or the
                           nearest block edge within --syn-dist
      anchor_dist          distance from the midpoint to that block (0 = inside)
      int_seq/int_s/int_e  the gene's interval in the other genome: its start and end mapped through the block that
                           contains both, else the stretch between the anchors flanking the gene. A short interval
                           for a gene with no hit means the locus itself is deleted in the other genome."""
    B = side_blocks(G)
    out = pd.DataFrame(index=g.index, columns=['proj_seq', 'proj_pos', 'anchor_dist', 'int_seq', 'int_s', 'int_e'],
                       dtype=object)
    for seq, gg in g.groupby('seq'):
        bb = B[B.seq == seq]
        if bb.empty:
            continue
        bid = bb.index.to_numpy()
        s, e = bb.s.to_numpy(), bb.e.to_numpy()
        os_, oe, st, oseq = bb.os.to_numpy(), bb.oe.to_numpy(), bb.strand.to_numpy(), bb.oseq.to_numpy()
        L = e - s
        for i, a0, a1 in zip(gg.index, gg.start.to_numpy() - 1, gg.end.to_numpy()):
            mid = (a0 + a1) // 2
            dist = np.maximum(np.maximum(s - mid, mid - e + 1), 0)
            key = np.where(dist == 0, -L.astype(float), dist.astype(float))
            j = int(key.argmin())
            if dist[j] > a.syn_dist:
                continue
            if dist[j] == 0:
                pp = map_through(bid[j], mid, G)
            else:   # nearest edge of the nearest block
                edge = s[j] if mid < s[j] else e[j] - 1
                pp = map_through(bid[j], edge, G)
            out.loc[i, ['proj_seq', 'proj_pos', 'anchor_dist']] = (oseq[j], pp, int(dist[j]))
            inside = np.flatnonzero((s <= a0) & (e >= a1))
            if len(inside):
                jj = inside[L[inside].argmax()]
                p0, p1 = map_through(bid[jj], a0, G), map_through(bid[jj], a1 - 1, G)
                out.loc[i, ['int_seq', 'int_s', 'int_e']] = (oseq[jj], min(p0, p1), max(p0, p1))
                continue
            same = oseq == oseq[j]
            left = np.flatnonzero((s < a0) & (e >= a0 - a.syn_dist) & same)
            right = np.flatnonzero((e > a1) & (s <= a1 + a.syn_dist) & same)
            if len(left) and len(right):
                jl, jr = left[e[left].argmax()], right[s[right].argmin()]
                pl = map_through(bid[jl], min(e[jl], a0) - 1, G)     # last aligned base before the gene
                pr = map_through(bid[jr], max(s[jr], a1), G)         # first aligned base after it
                if abs(pr - pl) <= 5 * a.syn_dist:
                    out.loc[i, ['int_seq', 'int_s', 'int_e']] = (oseq[jl], min(pl, pr), max(pl, pr))
    return out


def gap_overlap(G, seq, s, e, pad=10_000):
    if seq not in gaps[G] or pd.isna(s):
        return 0
    gs, ge = gaps[G][seq]
    s, e = s - pad, e + pad
    m = (gs < e) & (ge > s)
    return int((np.minimum(ge[m], e) - np.maximum(gs[m], s)).sum())


def annotate_partner(G_other, hits):
    """For each hit row (tname, ts, te) -> overlapping gene of the other genome with the largest overlap."""
    g = genes[G_other]
    by = {s: (d.start.to_numpy() - 1, d.end.to_numpy(), d.gene_id.to_numpy())
          for s, d in g.sort_values('start').groupby('seq')}
    part, ov = [], []
    for r in hits.itertuples():
        best, bo = None, 0
        if r.tname in by:
            s, e, ids = by[r.tname]
            j = np.searchsorted(s, r.te)
            for k in range(max(0, j - 50), j):
                o = min(e[k], r.te) - max(s[k], r.ts)
                if o > bo:
                    best, bo = ids[k], o
        part.append(best); ov.append(bo)
    return part, ov


# ---------------------------------------------------------------- pan-genes
pan, pan_members = {}, defaultdict(set)
if a.pangene != 'none' and os.path.exists(a.pangene):
    gid = re.compile(r'Zm\d{5}[a-z]{2}\d{6}')
    with opn(a.pangene) as f:
        for line in f:
            if line.startswith('#'):
                continue
            p = line.rstrip('\n').split('\t')
            ids = [x for x in (gid.search(f) for f in p) if x]
            non = [f for f in p if f and not gid.search(f)]
            if not ids or not non:
                continue
            pid = non[0]
            for m in ids:
                pan[m.group(0)] = pid
                pan_members[pid].add(m.group(0))
    prefixes = {m[:9] for m in pan}
    log(f'pan-gene table: {len(pan_members)} pan-genes, {len(pan)} gene models, {len(prefixes)} annotations; '
        f'B73 v5 (Zm00001eb) {"present" if "Zm00001eb" in prefixes else "ABSENT"}, '
        f'PT HiLo (Zm00109aa) {"present" if "Zm00109aa" in prefixes else "ABSENT"}')
else:
    log('no pan-gene table: cross-check skipped')
PREFIX = {'B73': 'Zm00001eb', 'PT': 'Zm00109aa'}
pt_in_pan = any(k.startswith('Zm00109aa') for k in pan)


# ---------------------------------------------------------------- per-genome classification
hits_all = {'B73': read_paf(a.b73_hits), 'PT': read_paf(a.pt_hits)}
res = {}
for G in ('B73', 'PT'):
    O = OTHER[G]
    g = genes[G].set_index('gene_id', drop=False)
    h = hits_all[G]
    h = h[h.qname.isin(g.index)].copy()
    h['qcov'] = (h.qe - h.qs) / h.qlen
    log(f'{G} -> {O}: {len(h)} hits for {h.qname.nunique()} of {len(g)} genes')
    pr = project(G, g.reset_index(drop=True)).set_index(g.index)
    g = g.join(pr)
    good = h[h.qcov >= a.cov_absent].copy()
    good['partner'], good['partner_overlap'] = annotate_partner(O, good)
    good = good.join(g[['proj_seq', 'proj_pos']], on='qname')
    hm = (good.ts + good.te) / 2
    good['syntenic'] = (good.tname == good.proj_seq) & ((hm - good.proj_pos.astype(float)).abs() <= a.syn_dist)
    good['strong'] = (good.qcov >= a.cov_shared) & (good.identity >= a.id_shared)
    gb = good.sort_values('AS', ascending=False).groupby('qname')
    best = gb.head(1).set_index('qname')
    syn = good[good.syntenic].sort_values('AS', ascending=False).groupby('qname').head(1).set_index('qname')
    nstrong = good[good.strong].groupby('qname').size()
    besth = h.sort_values('AS', ascending=False).groupby('qname').head(1).set_index('qname')

    o = g[['gene_id', 'seq', 'start', 'end', 'strand', 'seq_type', 'seq_len', 'biotype',
           'proj_seq', 'proj_pos', 'anchor_dist', 'int_seq', 'int_s', 'int_e']].copy()
    o.insert(0, 'genome', G)
    o['max_qcov'] = besth.qcov.reindex(o.index).fillna(0)
    o['n_hits_good'] = good.groupby('qname').size().reindex(o.index).fillna(0).astype(int)
    o['best_qcov'], o['best_id'] = best.qcov.reindex(o.index), best.identity.reindex(o.index)
    o['best_hit'] = (best.tname + ':' + (best.ts + 1).astype(str) + '-' + best.te.astype(str)).reindex(o.index)
    o['best_syntenic'] = best.syntenic.reindex(o.index)
    o['syn_qcov'], o['syn_id'] = syn.qcov.reindex(o.index), syn.identity.reindex(o.index)
    o['syn_hit'] = (syn.tname + ':' + (syn.ts + 1).astype(str) + '-' + syn.te.astype(str)).reindex(o.index)
    o['partner'] = syn.partner.reindex(o.index)
    o['n_strong'] = nstrong.reindex(o.index).fillna(0).astype(int)
    # extra copies as good as the syntenic hit
    sid = o.syn_id.copy()
    eq = good[good.strong].join(sid.rename('sid'), on='qname')
    o['n_equal_copies'] = (eq[eq.identity >= eq.sid - a.copy_delta].groupby('qname').size()
                           .reindex(o.index).fillna(0).astype(int))
    o['int_len'] = (o.int_e - o.int_s).where(o.int_s.notna())
    o['int_gap_bp'] = [gap_overlap(O, s, x, y) for s, x, y in zip(o.int_seq, o.int_s, o.int_e)]
    o['pangene'] = o.gene_id.map(pan)
    o['pan_n_annot'] = o.pangene.map(lambda p: len({m[:9] for m in pan_members[p]}) if isinstance(p, str) else np.nan)
    o['pan_has_other'] = o.pangene.map(lambda p: any(m.startswith(PREFIX[O]) for m in pan_members[p])
                                       if isinstance(p, str) else np.nan)
    res[G] = o

# ---------------------------------------------------------------- classes
for G in ('B73', 'PT'):
    O = OTHER[G]
    o, other = res[G], res[O]
    cls, why = [], []
    for r in o.itertuples():
        if r.n_hits_good == 0:
            if pd.isna(r.proj_seq):
                c, y = 'uncertain', 'no_wga_anchor'
            elif r.int_gap_bp > 0 or pd.isna(r.int_s):
                c, y = 'uncertain', 'assembly_gap' if r.int_gap_bp > 0 else 'no_wga_anchor'
            elif pt_in_pan and r.pan_has_other is True:
                c, y = 'uncertain', 'pangene_conflict'
            else:
                c, y = f'{G}_only', ''
        elif pd.isna(r.syn_qcov):
            c, y = 'uncertain', 'no_wga_anchor' if pd.isna(r.proj_seq) else 'non_syntenic'
        elif r.syn_qcov < a.cov_shared:
            c, y = 'uncertain', 'partial'
        elif r.syn_id < a.id_shared:
            c, y = 'uncertain', 'divergent'
        elif r.n_equal_copies >= 2:
            c, y = 'uncertain', 'multicopy'
        elif not isinstance(r.partner, str):
            c, y = 'uncertain', 'unannotated_in_other'
        else:
            c, y = 'shared', ''
        cls.append(c); why.append(y)
    o['class'], o['reason'] = cls, why

for G in ('B73', 'PT'):
    O = OTHER[G]
    o, other = res[G], res[O]
    back = other.partner.where(other['class'].eq('shared'))
    o['reciprocal'] = o.partner.map(back).eq(o.gene_id) & o['class'].eq('shared')
    o['same_pangene'] = [(isinstance(p, str) and isinstance(q, str) and p == q) for p, q in
                         zip(o.pangene, o.partner.map(other.pangene))]
    span = o.end - o.start + 1
    conf = np.where(o['class'].eq('shared'), np.where(o.reciprocal | o.same_pangene, 'high', 'medium'),
                    np.where(o['class'].str.endswith('_only'),
                             np.where(o.int_len < 0.5 * span, 'high', 'medium'), ''))
    o['confidence'] = conf

cat = pd.concat([res['B73'], res['PT']], ignore_index=True)
cat.to_csv(f'{a.out}/catalog_draft.tsv.gz', sep='\t', index=False, float_format='%.4g')
for G in ('B73', 'PT'):
    o = res[G]
    log(f'{G}: ' + ', '.join(f'{k} {v}' for k, v in o['class'].value_counts().items()) +
        ' | uncertain: ' + ', '.join(f'{k} {v}' for k, v in o.reason[o['class'].eq('uncertain')].value_counts().items()))
log(f'wrote {a.out}/catalog_draft.tsv.gz')
