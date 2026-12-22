"""
endlib.py
---------
Shared helpers for the 3' end calls.

Coordinates. Inside a locus every position is "rel": the distance along the transcript from the gene's anchor (last
base of the stop codon, or the end of the projected 3' window when the coding sequence has no usable hit in PT).
rel 0 = anchor, positive = downstream, same meaning on both strands and in both genomes.

  Lift       moves rel positions between the B73 and PT copy of a locus through their pairwise alignment
  tail_site  last transcribed base before the poly-A tail of one aligned read
  load_plants / barcode_table   barcodes -> plants, with 1-mismatch correction of the raw barcode (CR)
Date: 2026-12-22
"""
import re
from collections import defaultdict
import numpy as np, pandas as pd

UPSTREAM = 1500                 # locus FASTAs start this many bp upstream of the anchor
_CG = re.compile(r'(\d+)([MIDNSHP=X])')


def to_rel(pos, anchor, strand):
    return pos - anchor if strand == '+' else anchor - pos


def to_pos(rel, anchor, strand):
    return anchor + rel if strand == '+' else anchor - rel


class Lift:
    """Pairwise alignment of one gene's two loci. b2p(x) / p2b(x) return (lifted rel, dist): dist = 0 when the base
    itself is aligned (gaps up to max_gap count as aligned), else the distance to the nearest aligned base, whose
    partner is returned. (nan, inf) when the loci have no alignment."""

    def __init__(self, hits, max_gap=10):
        self.max_gap = max_gap
        kept = []
        for h in sorted(hits, key=lambda h: -h['AS']):
            ok = True
            for k in kept:
                # collinear with the better hits, and no large overlap with them in either genome
                if np.sign(h['bs'] + h['be'] - k['bs'] - k['be']) != np.sign(h['ps'] + h['pe'] - k['ps'] - k['pe']):
                    ok = False
                for s, e in (('bs', 'be'), ('ps', 'pe')):
                    if min(h[e], k[e]) - max(h[s], k[s]) > 0.3 * (h[e] - h[s]):
                        ok = False
            if ok:
                kept.append(h)
        blocks = []
        for h in kept:
            b, p = h['bs'], h['ps']
            for n, o in _CG.findall(h['cg']):
                n = int(n)
                if o in 'M=X':
                    blocks.append((b, p, n)); b += n; p += n
                elif o == 'I':
                    b += n                              # query = B73
                elif o in 'DN':
                    p += n
        blocks.sort()
        self.B = np.array([x[0] for x in blocks], float) - UPSTREAM
        self.P = np.array([x[1] for x in blocks], float) - UPSTREAM
        self.n = np.array([x[2] for x in blocks], float)

    def _go(self, x, A, C):
        if not len(A):
            return np.nan, np.inf
        off = x - A
        d = np.where(off < 0, -off, np.maximum(off - self.n + 1, 0))
        i = int(np.argmin(d))
        y = C[i] + min(max(off[i], 0), self.n[i] - 1)
        return float(y), (0.0 if d[i] <= self.max_gap else float(d[i]))

    def b2p(self, x):
        return self._go(x, self.B, self.P)

    def p2b(self, x):
        return self._go(x, self.P, self.B)


def load_lifts(paf):
    """PAF of B73 loci (query) against PT loci (target), already restricted to pairs of the same gene -> {gene: Lift}"""
    H = defaultdict(list)
    with open(paf) as f:
        for line in f:
            p = line.rstrip('\n').split('\t')
            if p[0] != p[5] or p[4] != '+':
                continue
            t = {x[:2]: x[5:] for x in p[12:]}
            H[p[0]].append(dict(bs=int(p[2]), be=int(p[3]), ps=int(p[7]), pe=int(p[8]), AS=int(t.get('AS', 0)),
                                cg=t['cg']))
    return {g: Lift(h) for g, h in H.items()}


_RC = str.maketrans('ACGTN', 'TGCAN')


def tail_site(r, rev, tail_min, tail_frac=0.85):
    """Genomic position (1-based) of the last non-A base before the poly-A tail, or None if the read shows no tail.
    The tail must be >= tail_min unaligned bases at the read's transcript-3' end, >= tail_frac A over its first 20.
    A's that match the genome directly before the tail cannot be told from tail, so the site is moved back to the last
    aligned base that is not A. This makes sites comparable between genomes."""
    cig = r.cigartuples
    q = r.query_sequence
    if q is None:
        return None
    op, n = cig[0] if rev else cig[-1]
    if op != 4 or n < tail_min:
        return None
    m = min(n, 20)
    clip = q[n - m:n] if rev else q[len(q) - n:len(q) - n + m]
    if clip.count('T' if rev else 'A') < tail_frac * m:
        return None
    if rev:
        pos, i, aln, base, step = r.reference_start + 1, n, cig[1], 'T', 1
    else:
        pos, i, aln, base, step = r.reference_end, len(q) - n - 1, cig[-2], 'A', -1
    back = 0
    while back < aln[1] - 1 and q[i] == base:
        i += step; pos += step; back += 1
    return pos


def barcode_table(barcodes):
    """raw barcode -> barcode, for exact matches and unique 1-mismatch matches."""
    out, clash = {b: b for b in barcodes}, set()
    for b in barcodes:
        for i in range(len(b)):
            for c in 'ACGTN':
                v = b[:i] + c + b[i + 1:]
                if c == b[i] or v in barcodes:
                    continue
                if v in out and out[v] != b:
                    clash.add(v)
                out[v] = b
    for v in clash:
        del out[v]
    return out


def load_groups(plants, calls_path, pool, genes):
    """-> (raw barcode -> plant index, unit ids, group array genes x plants: 'PP', 'BB', 'ctrl', or
    'other' = het or uncertain at the gene)."""
    pl = pd.read_csv(plants, sep='\t', dtype=str)
    whole = barcode_table(set(pl.barcode[pl.pool == str(pool)]))
    pl = pl[(pl.pool == str(pool)) & pl.role.isin(['sample', 'parent_a'])].reset_index(drop=True)
    idx = {b: i for i, b in enumerate(pl.barcode)}
    bc = {raw: idx[b] for raw, b in whole.items() if b in idx}
    calls = pd.read_csv(calls_path, sep='\t', index_col=0)
    grp = np.full((len(genes), len(pl)), 'other', dtype=object)
    cg = calls.reindex(genes)
    for j, r in pl.iterrows():
        if r.role == 'parent_a':
            grp[:, j] = 'ctrl'
        elif r.unit_id in cg:
            v = cg[r.unit_id].to_numpy()
            grp[:, j] = np.select([v == 2, v == 0], ['PP', 'BB'], 'other')
    return bc, pl.unit_id.tolist(), grp


def open_bam(path, index_dir):
    """Opens a BAM whose index may live elsewhere (the BAM folder may not be writable)."""
    import os, pysam
    own = f'{index_dir}/{os.path.basename(os.path.dirname(path))}.bai'
    for i in (own, path + '.bai'):
        if os.path.exists(i):
            return pysam.AlignmentFile(path, index_filename=i)
    raise SystemExit(f'no index for {path}: run samtools index / step 03')
