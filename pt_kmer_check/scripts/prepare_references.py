"""
prepare_references.py
---------------------
Step 1a of the PT parent vs HiLo k-mer check. Writes the sequences the later steps need:

  B73_transcripts.fa, PT_transcripts.fa   every mRNA of each annotation, spliced. They are counted into the parent
                                          k-mer databases together with the genomes, so that reads crossing a splice
                                          junction are not called "neither" just because the junction k-mers are
                                          not in the genome sequence.
  gene_windows.fa                         per B73 gene, the sequences used to assign reads to genes:
                                            <gene>|b73_spliced   last --tx3 exonic bp of the 3'-most transcript
                                                                 + --down bp downstream genomic (sense strand)
                                            <gene>|b73_genomic   genomic span of those --tx3 exonic bp (introns
                                                                 included, for pre-mRNA reads) + --down bp
                                            <gene>|pt_window     the gene's dkHMM 3' window projected onto PT HiLo
                                                                 (projection_audit.tsv), padded --up bp upstream
                                                                 and --down bp downstream, as in requant/01b
                                            <gene>|b73_core      last --win exonic bp (the dkHMM marker window);
                                                                 used only for the k-mer divergence below
  gene_windows.tsv                        one row per gene: B73 location, PT window, projection identity and
                                          coverage, kmer_div = share of the B73 core window's 31-mers that are not
                                          in the padded PT window (0 = identical 3' end, NA = no PT window)

PT windows are taken for every gene whose projection covers >= --min-cov of the window, with NO identity filter
(unlike requant/01b, which kept identity >= 0.90): the divergent genes are the ones this check is about.

Run   : python prepare_references.py --b73-fa B73.fa --b73-gff B73.gff3[.gz] --pt-fa PT.fa --pt-gff PT.gff3[.gz]
                 --audit projection_audit.tsv [--genes genes.tsv] --out DIR
        (FASTAs must be uncompressed or bgzipped; a .fai index is made if missing.)
Date: 2026-12-17
"""
import argparse, os, re, sys, time
from collections import defaultdict
import numpy as np, pandas as pd
import pysam
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kmerlib import open_text, revcomp, seq_kmers

ap = argparse.ArgumentParser()
ap.add_argument('--b73-fa', required=True); ap.add_argument('--b73-gff', required=True)
ap.add_argument('--pt-fa', required=True); ap.add_argument('--pt-gff', required=True)
ap.add_argument('--audit', required=True)
ap.add_argument('--genes', help='dkHMM export genes.tsv: restrict windows to these gene_ids')
ap.add_argument('--out', required=True)
ap.add_argument('--win', type=int, default=500)
ap.add_argument('--tx3', type=int, default=1500)
ap.add_argument('--up', type=int, default=1000)
ap.add_argument('--down', type=int, default=300)
ap.add_argument('--min-cov', type=float, default=0.50)
ap.add_argument('--k', type=int, default=31)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
t0 = time.time()


def log(msg):
    print(f'[{time.time() - t0:6.0f} s] {msg}', flush=True)


def parse_gff(path):
    """-> transcripts DataFrame (tx, gene, seq, strand) and exons dict tx -> sorted [(start, end)] (1-based)."""
    tx, exons = {}, defaultdict(list)
    with open_text(path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 9:
                continue
            attr = dict(kv.split('=', 1) for kv in p[8].split(';') if '=' in kv)
            if p[2] in ('mRNA', 'transcript'):
                tx[attr['ID']] = (attr.get('Parent', attr['ID']).split(',')[0], p[0], p[6])
            elif p[2] == 'exon':
                for par in attr.get('Parent', '').split(','):
                    exons[par].append((int(p[3]), int(p[4])))
    t = pd.DataFrame([(k, *v) for k, v in tx.items() if k in exons], columns=['tx', 'gene', 'seq', 'strand'])
    return t, {k: sorted(v) for k, v in exons.items()}


def norm_name(x):
    """chr01 / Chr1 / chr1 -> chr1 (case-insensitive, leading zeros of the number dropped)."""
    return re.sub(r'^(chr)0*(\d+)$', r'\1\2', str(x), flags=re.I).lower()


def match_seqids(t, fa, name):
    """Renames GFF seqids that are missing from the FASTA when they match a FASTA name after norm_name
    (the PT HiLo GFF says chr01, its FASTA chr1)."""
    refs = set(fa.references)
    by_norm = {norm_name(r): r for r in fa.references}
    miss = ~t.seq.isin(refs)
    if miss.any():
        fixed = t.loc[miss, 'seq'].map(lambda x: by_norm.get(norm_name(x)))
        n = int(fixed.notna().sum())
        t.loc[fixed.dropna().index, 'seq'] = fixed.dropna()
        if n:
            ex = sorted(set(zip(t.loc[fixed.dropna().index, 'seq'], fixed.dropna())))[:2]
            log(f'{name}: renamed GFF seqids of {n} transcripts to the FASTA names (e.g. -> {ex[0][0]})')
    return t


def fasta(path):
    if not os.path.exists(path + '.fai'):
        log(f'indexing {path}'); pysam.faidx(path)
    return pysam.FastaFile(path)


def fetch(fa, seq, start, end):
    """1-based inclusive, clipped to the contig."""
    L = fa.get_reference_length(seq)
    start, end = max(1, start), min(L, end)
    return fa.fetch(seq, start - 1, end).upper().encode() if end >= start else b''


def spliced(fa, seq, strand, ex):
    s = b''.join(fetch(fa, seq, x, y) for x, y in ex)
    return revcomp(s) if strand == '-' else s


# ---- 1. annotations and full transcript FASTAs ----
fa_b, fa_p = fasta(a.b73_fa), fasta(a.pt_fa)
tb, exb = parse_gff(a.b73_gff)
tp, exp_ = parse_gff(a.pt_gff)
log(f'B73: {tb.gene.nunique()} genes, {len(tb)} transcripts; PT: {tp.gene.nunique()} genes, {len(tp)} transcripts')
tb = match_seqids(tb, fa_b, 'B73')
tp = match_seqids(tp, fa_p, 'PT')
for name, t, ex, fa in [('B73', tb, exb, fa_b), ('PT', tp, exp_, fa_p)]:
    refs = set(fa.references)
    miss = (~t.seq.isin(refs)).sum()
    if miss:
        log(f'WARNING: {miss} {name} transcripts on sequences missing from the FASTA (skipped); '
            f'GFF seqids e.g. {t.seq[~t.seq.isin(refs)].iloc[0]!r}, FASTA e.g. {fa.references[0]!r}')
    with open(f'{a.out}/{name}_transcripts.fa', 'w') as o:
        for r in t[t.seq.isin(refs)].itertuples():
            o.write(f'>{r.tx}\n{spliced(fa, r.seq, r.strand, ex[r.tx]).decode()}\n')
    log(f'wrote {name}_transcripts.fa')

# ---- 2. B73 3' windows ----
if a.genes:
    keep = set(pd.read_csv(a.genes, sep='\t', usecols=['gene_id']).gene_id)
    tb = tb[tb.gene.isin(keep)]
tb = tb[tb.seq.isin(set(fa_b.references))].copy()
tb['end3'] = [exb[x][-1][1] if s == '+' else -exb[x][0][0] for x, s in zip(tb.tx, tb.strand)]
best = tb.sort_values(['gene', 'end3'], ascending=[True, False]).drop_duplicates('gene')   # 3'-most transcript


def last_exonic(ex, strand, n):
    """Exon pieces covering the last n exonic bp (in transcript order)."""
    order = ex if strand == '-' else ex[::-1]          # 3' exon first
    out, need = [], n
    for x, y in order:
        ln = y - x + 1
        take = min(need, ln)
        out.append((y - take + 1, y) if strand == '+' else (x, x + take - 1))
        need -= take
        if need == 0:
            break
    return sorted(out)


# ---- 3. PT windows from the projection audit ----
au = pd.read_csv(a.audit, sep='\t')
need_cols = {'gene_id', 'assembly', 'contig', 'start', 'end', 'strand', 'identity', 'query_coverage'}
if not need_cols <= set(au.columns):
    sys.exit(f'projection audit lacks columns {need_cols - set(au.columns)}; has {list(au.columns)}')
au = au[(au.assembly.astype(str) == 'PT') & au.contig.notna()].copy()
au['score'] = au.identity.fillna(0) * au.query_coverage.fillna(0)
au = au.sort_values('score', ascending=False).drop_duplicates('gene_id').set_index('gene_id')
pt_refs = set(fa_p.references)
log(f'projection audit: {len(au)} genes with a PT hit; {(au.query_coverage >= a.min_cov).sum()} with coverage >= {a.min_cov}')

rows = []
with open(f'{a.out}/gene_windows.fa', 'w') as o:
    for r in best.itertuples():
        ex = exb[r.tx]
        x3 = last_exonic(ex, r.strand, a.tx3)
        core = last_exonic(ex, r.strand, a.win)
        if r.strand == '+':
            dn = fetch(fa_b, r.seq, ex[-1][1] + 1, ex[-1][1] + a.down)
            gs, ge = x3[0][0], ex[-1][1] + a.down
        else:
            dn = revcomp(fetch(fa_b, r.seq, ex[0][0] - a.down, ex[0][0] - 1))
            gs, ge = ex[0][0] - a.down, x3[-1][1]
        sp = spliced(fa_b, r.seq, r.strand, x3) + dn
        gn = fetch(fa_b, r.seq, gs, ge)
        gn = revcomp(gn) if r.strand == '-' else gn
        cs = spliced(fa_b, r.seq, r.strand, core)
        o.write(f'>{r.gene}|b73_spliced\n{sp.decode()}\n>{r.gene}|b73_genomic\n{gn.decode()}\n'
                f'>{r.gene}|b73_core\n{cs.decode()}\n')
        row = dict(gene_id=r.gene, chrom=r.seq, strand=r.strand, b73_win_start=core[0][0], b73_win_end=core[-1][1],
                   pt_contig=np.nan, pt_start=np.nan, pt_end=np.nan, pt_strand=np.nan, identity=np.nan,
                   query_coverage=np.nan, has_pt_window=0, kmer_div=np.nan, n_core_kmers=0)
        if r.gene in au.index:
            h = au.loc[r.gene]
            row.update(identity=h.identity, query_coverage=h.query_coverage)
            if h.query_coverage >= a.min_cov and str(h.contig) in pt_refs:
                s = r.strand if h.strand != '-' else {'+': '-', '-': '+'}[r.strand]
                w0, w1 = int(h.start) + 1, int(h.end)                      # PAF 0-based start -> 1-based
                fs, fe = (w0 - a.up, w1 + a.down) if s == '+' else (w0 - a.down, w1 + a.up)
                pw = fetch(fa_p, str(h.contig), fs, fe)
                pw = revcomp(pw) if s == '-' else pw
                o.write(f'>{r.gene}|pt_window\n{pw.decode()}\n')
                ck = seq_kmers(cs, a.k)
                pk = seq_kmers(pw, a.k)
                row.update(pt_contig=h.contig, pt_start=max(1, fs), pt_end=fe, pt_strand=s, has_pt_window=1,
                           n_core_kmers=len(ck),
                           kmer_div=float(np.mean(~np.isin(ck, pk))) if len(ck) else np.nan)
        rows.append(row)
w = pd.DataFrame(rows)
w.to_csv(f'{a.out}/gene_windows.tsv', sep='\t', index=False, float_format='%.5g')
log(f'wrote gene_windows.fa/.tsv: {len(w)} genes, {int(w.has_pt_window.sum())} with a PT window; '
    f'kmer_div median {w.kmer_div.median():.3f}, share identical (0) {np.mean(w.kmer_div.dropna() == 0):.3f}')
