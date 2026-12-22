"""
classify_genes.py
-----------------
Step 04a of the gene-content catalog. Puts every B73 v5 gene and every PT HiLo gene into one of four classes.

Evidence:
  1. Gene-to-genome mapping (step 03): each gene's representative coding sequence spliced-aligned to the whole other
     genome (minimap2 -x splice, up to 20 hits). Per hit: coverage of the coding sequence, identity (1 - gap-
     compressed divergence), and the annotated gene of the other genome it overlaps (partner).
  2. Synteny from gene order. Anchor pairs = genes whose best hit is strong (coverage >= --cov-shared, identity >=
     --id-shared), unique (no second strong hit within --copy-delta identity), lands on an annotated gene, and that
     gene's best hit lands back on them (mutual). Anchors off the chromosome's collinear backbone are dropped
     (more than --collinear-tol from the running median of 21 neighbours). A gene's syntenic window in the other
     genome is the stretch between the partners of its two flanking anchors, padded by --syn-pad.
  3. Whole-genome alignment (step 02): only blocks that agree with the gene-anchor backbone (block midpoint within
     --collinear-tol of where the anchors put it) are kept. They give a gene's exact interval in the other genome
     (start and end mapped base by base through the block's CIGAR), used to tell a deleted locus (short interval)
     from a replaced one, and to find assembly gaps.
  4. Pan-gene table (optional; MaizeGDB Pan-Zea v4).

Classes (same rules for both genomes; "other" = the other genome):
  shared         best syntenic hit covers >= --cov-shared at >= --id-shared, an annotated gene of the other genome
                 overlaps it (the partner), and it is not one of several equally good strong copies
  B73_only /     the gene has synteny anchors, the expected interval holds no assembly gap, and either
  PT_only          no_hit             no hit anywhere in the other genome covers >= --cov-absent, or
                   paralog_elsewhere  nothing in the syntenic window, and every hit elsewhere is diverged (identity
                                      < --id-shared) or is another gene's anchor partner (a paralog)
  uncertain      everything else, with a reason:
                   no_synteny_anchor    no anchors on the gene's chromosome/contig (unplaced scaffolds)
                   assembly_gap         no hit, but the expected interval holds an N run
                   partial              syntenic hit below the coverage threshold
                   divergent            syntenic hit with enough coverage but identity below the threshold
                   non_syntenic         good hits only outside the syntenic window (transposed / dispersed copy)
                   multicopy            two or more strong hits as good as the syntenic one
                   unannotated_in_other a good syntenic hit, but no gene model there
                   pangene_conflict     no hit, but the pan-gene table puts a gene of the other genome in its pan-gene

Confidence: shared genes are "high" when the pair is reciprocal or both are in the same pan-gene, else "medium".
One-parent genes are "high" when the collinear alignment puts the gene's interval in the other genome at under half
the gene's span (the locus is deleted), else "medium". expression_check.py adds its verdict afterwards.

Also writes synteny_anchors.tsv, wga_blocks.tsv (collinear blocks), and inversions.tsv: stretches of >= 4 anchors
whose local order (over 5 anchors) runs against the chromosome's main orientation (gene-anchor inversions).

Run   : python classify_genes.py --ref DIR --wga DIR --b73-hits b73_to_pt.paf.gz --pt-hits pt_to_b73.paf.gz
                                 [--pangene table.tsv.gz|none] --out DIR [thresholds]
Date: 2026-12-22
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
ap.add_argument('--syn-pad', type=int, default=250_000, help='padding of the syntenic window (bp)')
ap.add_argument('--collinear-tol', type=int, default=2_000_000)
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
gpos = {G: genes[G].assign(mid=(genes[G].start + genes[G].end) // 2).set_index('gene_id') for G in genes}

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


# ---------------------------------------------------------------- gene hits
hits = {}
for G, path in [('B73', a.b73_hits), ('PT', a.pt_hits)]:
    h = read_paf(path)
    h = h[h.qname.isin(gpos[G].index)].copy()
    h['qcov'] = (h.qe - h.qs) / h.qlen
    h = h[h.qcov >= a.cov_absent].copy()
    h['partner'], h['partner_overlap'] = annotate_partner(OTHER[G], h)
    h['strong'] = (h.qcov >= a.cov_shared) & (h.identity >= a.id_shared)
    h['hmid'] = (h.ts + h.te) // 2
    hits[G] = h.sort_values(['qname', 'AS'], ascending=[True, False])
    log(f'{G} -> {OTHER[G]}: {len(h)} hits covering >= {a.cov_absent} for {h.qname.nunique()} genes')

# ---------------------------------------------------------------- synteny anchors
def unique_best(G):
    h = hits[G]
    best = h.groupby('qname').head(1).set_index('qname')
    st = h[h.strong].join(best.identity.rename('bid'), on='qname')
    ncopy = st[st.identity >= st.bid - a.copy_delta].groupby('qname').size()
    best = best[best.strong & best.partner.notna()]
    return best[ncopy.reindex(best.index).fillna(0).eq(1)].partner


ub, up = unique_best('B73'), unique_best('PT')
pairs = ub[ub.map(up).eq(ub.index)]
anc = pd.DataFrame({'b73': pairs.index, 'pt': pairs.values})
anc['b73_seq'] = anc.b73.map(gpos['B73'].seq); anc['b73_pos'] = anc.b73.map(gpos['B73'].mid)
anc['pt_seq'] = anc.pt.map(gpos['PT'].seq); anc['pt_pos'] = anc.pt.map(gpos['PT'].mid)
# main partner chromosome per B73 chromosome; then the collinear backbone
keep = []
for s, d in anc.groupby('b73_seq'):
    main = d.pt_seq.value_counts().idxmax()
    d = d[d.pt_seq.eq(main)].sort_values('b73_pos')
    if len(d) < 5:
        continue
    for _ in range(2):
        med = d.pt_pos.rolling(21, center=True, min_periods=5).median()
        d = d[(d.pt_pos - med).abs() <= a.collinear_tol]
    keep.append(d)
n0 = len(anc)
anc = pd.concat(keep, ignore_index=True) if keep else anc.iloc[0:0]
anc.to_csv(f'{a.out}/synteny_anchors.tsv', sep='\t', index=False)
log(f'synteny anchors: {n0} mutual unique pairs, {len(anc)} on the collinear backbone '
    f'({anc.b73_seq.nunique()} B73 chromosomes)')

ANC = {}
for G, O in [('B73', 'PT'), ('PT', 'B73')]:
    g, o = G.lower(), O.lower()
    ANC[G] = {s: (d[f'{g}_pos'].to_numpy(), d[f'{o}_pos'].to_numpy(), d[f'{o}_seq'].iloc[0])
              for s, d in anc.sort_values(f'{g}_pos').groupby(f'{g}_seq')}


def window(G, seq, x):
    """Syntenic window of a position of genome G in the other genome: (other seq, lo, hi, interpolated position,
    distance to the nearest anchor), or None if the sequence has no anchors."""
    if seq not in ANC[G]:
        return None
    xs, ys, oseq = ANC[G][seq]
    j = np.searchsorted(xs, x)
    fl = [k for k in (j - 1, j) if 0 <= k < len(xs)]
    lo, hi = min(ys[fl]), max(ys[fl])
    return oseq, lo, hi, float(np.interp(x, xs, ys)), int(min(abs(xs[k] - x) for k in fl))


# ---------------------------------------------------------------- collinear whole-genome alignment blocks
files = sorted(glob.glob(f'{a.wga}/*.paf')) + sorted(glob.glob(f'{a.wga}/*.paf.gz'))
if not files:
    raise SystemExit(f'no PAF files in {a.wga}')
w = pd.concat([read_paf(f, cigar=True) for f in files], ignore_index=True)
log(f'WGA: {len(w)} alignments in {len(files)} files, {w.blen.sum() / 1e6:.0f} Mb aligned')
blk = w[(w.tp == 'P') & (w.mapq >= 5) & ((w.te - w.ts) >= a.min_block)]
blk = blk.rename(columns={'tname': 'b73_seq', 'ts': 'b73_s', 'te': 'b73_e', 'qname': 'pt_seq', 'qs': 'pt_s',
                          'qe': 'pt_e'})[['b73_seq', 'b73_s', 'b73_e', 'pt_seq', 'pt_s', 'pt_e', 'strand', 'identity',
                                          'mapq', 'cg']].reset_index(drop=True)
del w
ok = []
for r in blk.itertuples():
    wv = window('B73', r.b73_seq, (r.b73_s + r.b73_e) / 2)
    ok.append(wv is not None and wv[0] == r.pt_seq and abs(wv[3] - (r.pt_s + r.pt_e) / 2) <= a.collinear_tol)
ok = np.array(ok, bool)
log(f'WGA blocks >= {a.min_block} bp: {len(blk)}; collinear with the gene anchors: {ok.sum()} '
    f'({(blk.b73_e - blk.b73_s)[ok].sum() / 1e6:.0f} Mb of B73, {(blk.pt_e - blk.pt_s)[ok].sum() / 1e6:.0f} Mb of PT)')
blk = blk[ok].reset_index(drop=True)
CIG = [cigar_arrays(c) for c in blk.cg]
blk = blk.drop(columns='cg')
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

# ---------------------------------------------------------------- inversions from gene order
inv_rows = []
for s, d in anc.groupby('b73_seq'):
    d = d.sort_values('b73_pos').reset_index(drop=True)
    if len(d) < 10:
        continue
    main_dir = np.sign(np.corrcoef(d.b73_pos, d.pt_pos)[0, 1])
    y = d.pt_pos.to_numpy()
    # local direction over 5 anchors (robust to single out-of-order genes); runs separated by <= 2 anchors merged
    loc = np.zeros(len(y), bool)
    loc[2:-2] = np.sign(y[4:] - y[:-4]) == -main_dir
    idx = np.flatnonzero(loc)
    runs = []
    for k in idx:
        if runs and k - runs[-1][1] <= 3:
            runs[-1][1] = k
        else:
            runs.append([k, k])
    n = len(y)
    for j0, j1 in runs:
        l, r = max(j0 - 1, 0), min(j1 + 1, n - 1)    # extend while neighbouring anchors keep the reversed order
        while l - 1 >= 0 and np.sign(y[l] - y[l - 1]) == -main_dir:
            l -= 1
        while r + 1 < n and np.sign(y[r + 1] - y[r]) == -main_dir:
            r += 1
        seg = d.iloc[l:r + 1]
        if len(seg) >= 4:
            inv_rows.append((s, seg.b73_pos.min(), seg.b73_pos.max(), seg.pt_seq.iloc[0], seg.pt_pos.min(),
                             seg.pt_pos.max(), len(seg), ','.join(seg.b73.head(3))))
inv = pd.DataFrame(inv_rows, columns=['b73_seq', 'b73_s', 'b73_e', 'pt_seq', 'pt_s', 'pt_e', 'n_anchors',
                                      'first_genes'])
inv.to_csv(f'{a.out}/inversions.tsv', sep='\t', index=False)
log(f'inverted segments (>= 4 anchors in reverse order): {len(inv)}, '
    f'{(inv.b73_e - inv.b73_s).sum() / 1e6:.1f} Mb of B73; largest '
    f'{(inv.b73_e - inv.b73_s).max() / 1e6 if len(inv) else 0:.2f} Mb')


def side_blocks(G):
    if G == 'B73':
        return blk.rename(columns={'b73_seq': 'seq', 'b73_s': 's', 'b73_e': 'e', 'pt_seq': 'oseq', 'pt_s': 'os',
                                   'pt_e': 'oe'})
    return blk.rename(columns={'pt_seq': 'seq', 'pt_s': 's', 'pt_e': 'e', 'b73_seq': 'oseq', 'b73_s': 'os',
                               'b73_e': 'oe'})


def wga_interval(G, g):
    """Gene interval in the other genome from the collinear blocks: start and end mapped through the block that
    contains both, else the stretch between the blocks flanking the gene (each within 1 Mb)."""
    B = side_blocks(G)
    out = pd.DataFrame(index=g.index, columns=['int_seq', 'int_s', 'int_e'], dtype=object)
    for seq, gg in g.groupby('seq'):
        bb = B[B.seq == seq]
        if bb.empty:
            continue
        bid = bb.index.to_numpy()
        s, e, oseq = bb.s.to_numpy(), bb.e.to_numpy(), bb.oseq.to_numpy()
        L = e - s
        for i, a0, a1 in zip(gg.index, gg.start.to_numpy() - 1, gg.end.to_numpy()):
            inside = np.flatnonzero((s <= a0) & (e >= a1))
            if len(inside):
                jj = inside[L[inside].argmax()]
                p0, p1 = map_through(bid[jj], a0, G), map_through(bid[jj], a1 - 1, G)
                out.loc[i] = (oseq[jj], min(p0, p1), max(p0, p1))
                continue
            left = np.flatnonzero((s < a0) & (e >= a0 - 1_000_000))
            right = np.flatnonzero((e > a1) & (s <= a1 + 1_000_000))
            if len(left) and len(right):
                jl, jr = left[e[left].argmax()], right[s[right].argmin()]
                if oseq[jl] != oseq[jr]:
                    continue
                pl = map_through(bid[jl], min(e[jl], a0) - 1, G)
                pr = map_through(bid[jr], max(s[jr], a1), G)
                if abs(pr - pl) <= 2_000_000:
                    out.loc[i] = (oseq[jl], min(pl, pr), max(pl, pr))
    return out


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


# ---------------------------------------------------------------- per-genome evidence
res = {}
for G in ('B73', 'PT'):
    O = OTHER[G]
    g = genes[G].set_index('gene_id', drop=False)
    h = hits[G]
    W = [window(G, s, (x + y) / 2) for s, x, y in zip(g.seq, g.start, g.end)]
    wdf = pd.DataFrame([(None,) * 5 if v is None else v for v in W], index=g.index,
                       columns=['proj_seq', 'win_lo', 'win_hi', 'proj_pos', 'anchor_dist'])
    hj = h.join(wdf[['proj_seq', 'win_lo', 'win_hi']], on='qname')
    h = h.assign(syntenic=(hj.tname == hj.proj_seq) & (hj.hmid >= hj.win_lo - a.syn_pad)
                 & (hj.hmid <= hj.win_hi + a.syn_pad))
    best = h.groupby('qname').head(1).set_index('qname')
    syn = h[h.syntenic].groupby('qname').head(1).set_index('qname')
    iv = wga_interval(G, g.reset_index(drop=True)).set_index(g.index)

    o = g[['gene_id', 'seq', 'start', 'end', 'strand', 'seq_type', 'seq_len', 'biotype']].copy()
    o.insert(0, 'genome', G)
    o = o.join(wdf).join(iv)
    o['n_hits_good'] = h.groupby('qname').size().reindex(o.index).fillna(0).astype(int)
    o['best_qcov'], o['best_id'] = best.qcov.reindex(o.index), best.identity.reindex(o.index)
    o['max_qcov'] = o.best_qcov.fillna(0)
    o['best_hit'] = (best.tname + ':' + (best.ts + 1).astype(str) + '-' + best.te.astype(str)).reindex(o.index)
    o['best_syntenic'] = best.syntenic.reindex(o.index)
    o['syn_qcov'], o['syn_id'] = syn.qcov.reindex(o.index), syn.identity.reindex(o.index)
    o['syn_hit'] = (syn.tname + ':' + (syn.ts + 1).astype(str) + '-' + syn.te.astype(str)).reindex(o.index)
    o['partner'] = syn.partner.reindex(o.index)
    o['n_strong'] = h[h.strong].groupby('qname').size().reindex(o.index).fillna(0).astype(int)
    eq = h[h.strong].join(o.syn_id.rename('sid'), on='qname')
    o['n_equal_copies'] = (eq[eq.identity >= eq.sid - a.copy_delta].groupby('qname').size()
                           .reindex(o.index).fillna(0).astype(int))
    o['int_len'] = (o.int_e - o.int_s).where(o.int_s.notna()).astype(float)
    # region checked for assembly gaps: the alignment interval, else the anchor window when short, else +-50 kb
    gs_, ge_, gq_ = [], [], []
    for r in o.itertuples():
        if pd.notna(r.int_s):
            gq_.append(r.int_seq); gs_.append(r.int_s); ge_.append(r.int_e)
        elif pd.notna(r.win_lo) and r.win_hi - r.win_lo <= 1_000_000:
            gq_.append(r.proj_seq); gs_.append(r.win_lo); ge_.append(r.win_hi)
        elif pd.notna(r.proj_pos):
            gq_.append(r.proj_seq); gs_.append(r.proj_pos - 50_000); ge_.append(r.proj_pos + 50_000)
        else:
            gq_.append(None); gs_.append(np.nan); ge_.append(np.nan)
    o['int_gap_bp'] = [gap_overlap(O, s, x, y) for s, x, y in zip(gq_, gs_, ge_)]
    o['is_anchor'] = o.gene_id.isin(anc[G.lower()])
    o['pangene'] = o.gene_id.map(pan)
    o['pan_n_annot'] = o.pangene.map(lambda p: len({m[:9] for m in pan_members[p]}) if isinstance(p, str) else np.nan)
    o['pan_has_other'] = o.pangene.map(lambda p: any(m.startswith(PREFIX[O]) for m in pan_members[p])
                                       if isinstance(p, str) else np.nan)
    res[G] = o

# ---------------------------------------------------------------- classes
for G in ('B73', 'PT'):
    o = res[G]
    cls, why = [], []
    for r in o.itertuples():
        if r.n_hits_good == 0:
            if pd.isna(r.proj_seq):
                c, y = 'uncertain', 'no_synteny_anchor'
            elif r.int_gap_bp > 0:
                c, y = 'uncertain', 'assembly_gap'
            elif pt_in_pan and r.pan_has_other is True:
                c, y = 'uncertain', 'pangene_conflict'
            else:
                c, y = f'{G}_only', ''
        elif pd.isna(r.syn_qcov):
            c, y = 'uncertain', 'no_synteny_anchor' if pd.isna(r.proj_seq) else 'non_syntenic'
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

# Genes absent at their syntenic locus whose only hits are paralogs elsewhere count as one-parent genes: every hit is
# either diverged (identity < --id-shared) or lands on a gene of the other genome that is the anchor partner of a
# different gene. Strong hits to anything else (e.g. an unannotated or unpaired copy) keep them non_syntenic.
for G in ('B73', 'PT'):
    O, o = OTHER[G], res[G]
    owner = dict(zip(anc[O.lower()], anc[G.lower()]))         # other-genome anchor gene -> its own partner here
    h = hits[G]
    h = h[h.qname.isin(o.index[o.reason.eq('non_syntenic')])]
    para = h.partner.map(owner)
    h_ok = (h.identity < a.id_shared) | (para.notna() & para.ne(h.qname))
    allpara = h_ok.groupby(h.qname).all()
    allpara = allpara[allpara].index
    m = o.index.isin(allpara) & o.int_gap_bp.eq(0)
    o.loc[m, 'class'], o.loc[m, 'reason'] = f'{G}_only', 'paralog_elsewhere'
    o.loc[o['class'].eq(f'{G}_only') & o.reason.eq(''), 'reason'] = 'no_hit'
    log(f'{G}: {int(m.sum())} non_syntenic genes whose hits are all paralogs elsewhere -> {G}_only (paralog_elsewhere)')

for G in ('B73', 'PT'):
    O = OTHER[G]
    o, other = res[G], res[O]
    back = other.partner.where(other['class'].eq('shared'))
    o['reciprocal'] = o.partner.map(back).eq(o.gene_id) & o['class'].eq('shared')
    o['same_pangene'] = [(isinstance(p, str) and isinstance(q, str) and p == q) for p, q in
                         zip(o.pangene, o.partner.map(other.pangene))]
    span = o.end - o.start + 1
    o['confidence'] = np.where(o['class'].eq('shared'), np.where(o.reciprocal | o.same_pangene, 'high', 'medium'),
                               np.where(o['class'].str.endswith('_only'),
                                        np.where(o.int_len < 0.5 * span, 'high', 'medium'), ''))

cat = pd.concat([res['B73'], res['PT']], ignore_index=True)
cat.to_csv(f'{a.out}/catalog_draft.tsv.gz', sep='\t', index=False, float_format='%.4g')
for G in ('B73', 'PT'):
    o = res[G]
    log(f'{G}: ' + ', '.join(f'{k} {v}' for k, v in o['class'].value_counts().items()) +
        ' | uncertain: ' + ', '.join(f'{k} {v}' for k, v in o.reason[o['class'].eq('uncertain')].value_counts().items()))
log(f'wrote {a.out}/catalog_draft.tsv.gz')
