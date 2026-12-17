"""
count_reads.py
--------------
Step 2b: counts each library's reads per gene with the k-mer index from build_shared_index.py, in four ways from the
same pass over the reads (the reads are processed identically; only the k-mers allowed to place a read differ):

  shared  k-mers present in BOTH the gene's B73 3' sequence and its PT HiLo window   <- allele-agnostic counts
  b73     k-mers of the B73 sequence (as a B73-only reference sees the gene)
  pt      k-mers of the PT window (as a PT-only reference would)
  union   k-mers of either allele

A read goes to the gene with most of its hits in that mode when that gene has >= --min-hits hits and >= --min-frac
of the read's hits in that mode. In "shared" mode a read from the B73 allele and a read from the PT allele at the
same position carry the same shared k-mers (shared k-mers are identical sequence), so both are placed alike;
allele-specific k-mers are ignored rather than counted against the read.
Each read is first cut at its first run of --polya A's (poly-A tail). Reads are counted raw and deduplicated by UMI
(gene x UMI, UMI = text after the last "_" in the read name).

Output per library (OUT_DIR/<library>.counts.tsv.gz): gene_id, umis_<mode>, reads_<mode>;
       OUT_DIR/<library>.summary.tsv: reads, and reads and UMIs assigned in each mode.
Run   : python count_reads.py --libraries libraries.tsv --task N --index shared_index.npz --out DIR
        (libraries.tsv from pt_kmer_check's make_libraries.py)
Date: 2026-12-17
"""
import argparse, os, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'pt_kmer_check', 'scripts'))
from kmerlib import encode_batch, kmer_codes, member, read_fastq_batches

ap = argparse.ArgumentParser()
ap.add_argument('--libraries', required=True); ap.add_argument('--task', type=int, required=True)
ap.add_argument('--index', required=True); ap.add_argument('--out', required=True)
ap.add_argument('--k', type=int, default=31); ap.add_argument('--hp', type=int, default=10)
ap.add_argument('--min-hits', type=int, default=5); ap.add_argument('--min-frac', type=float, default=0.8)
ap.add_argument('--polya', type=int, default=8, help='cut each read at its first run of this many A; 0 = off')
ap.add_argument('--batch', type=int, default=100000)
ap.add_argument('--max-reads', type=int, default=0, help='stop after this many reads per library (0 = all)')
a = ap.parse_args()
t0 = time.time()
MODES = {'shared': lambda f: f == 3, 'b73': lambda f: (f & 1) > 0, 'pt': lambda f: (f & 2) > 0,
         'union': lambda f: f > 0}

libs = pd.read_csv(a.libraries, sep='\t', dtype=str)
libs = libs[libs.task.astype(int) == a.task]
idx = np.load(a.index)
gk, gg, gf, genes = idx['kmers'], idx['gene'], idx['flag'], idx['genes']
G = len(genes)
print(f'task {a.task}: {len(libs)} libraries; index {G} genes / {len(gk):,} k-mers', flush=True)
os.makedirs(a.out, exist_ok=True)


def assign(rows, genes_hit, n):
    """rows/genes_hit: one entry per k-mer hit. Returns (read, gene) for reads placed under min-hits / min-frac."""
    if not len(rows):
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    key, cnt = np.unique(rows * G + genes_hit, return_counts=True)
    rr, rg = key // G, key % G
    tot = np.bincount(rr, weights=cnt, minlength=n)
    o = np.lexsort((-cnt, rr))
    first = np.ones(len(o), bool); first[1:] = rr[o][1:] != rr[o][:-1]
    br, bg, bc = rr[o][first], rg[o][first], cnt[o][first]
    ok = (bc >= a.min_hits) & (bc >= a.min_frac * tot[br])
    return br[ok], bg[ok]


for lib in libs.itertuples():
    out_c = f'{a.out}/{lib.library}.counts.tsv.gz'
    if os.path.exists(out_c) and os.path.exists(f'{a.out}/{lib.library}.summary.tsv'):
        print(f'{lib.library}: done already, skipped', flush=True); continue
    acc = {m: ([], []) for m in MODES}
    n_reads = 0
    for batch in read_fastq_batches(lib.fastq, a.batch):
        if a.max_reads and n_reads >= a.max_reads:
            break
        names = [x[0] for x in batch]; seqs = [x[1] for x in batch]
        if a.polya:
            pa = b'A' * a.polya
            seqs = [q[:q.find(pa)] if pa in q else q for q in seqs]
        n = len(seqs); n_reads += n
        C, v = kmer_codes(encode_batch(seqs, a.k), a.k, a.hp)
        ridx, col = np.nonzero(v)
        codes = C[ridx, col]
        hit = member(gk, codes)
        pos = np.searchsorted(gk, codes[hit])
        hr, hg, hf = ridx[hit].astype(np.int64), gg[pos].astype(np.int64), gf[pos]
        umi = None
        for m, sel in MODES.items():
            s = sel(hf)
            br, bg = assign(hr[s], hg[s], n)
            if not len(br):
                continue
            if umi is None:
                umi = np.array([hash(x.rsplit(b'_', 1)[-1]) & ((1 << 40) - 1) for x in names], np.int64)
            acc[m][0].append(bg); acc[m][1].append(umi[br])
    res = {'gene_id': genes}
    summ = dict(library=lib.library, unit_id=lib.unit_id, role=lib.role, line=lib.line, reads=n_reads)
    for m in MODES:
        g = np.concatenate(acc[m][0]) if acc[m][0] else np.zeros(0, np.int64)
        u = np.concatenate(acc[m][1]) if acc[m][1] else np.zeros(0, np.int64)
        res[f'reads_{m}'] = np.bincount(g, minlength=G)
        _, fi = np.unique((g << 40) | u, return_index=True)
        res[f'umis_{m}'] = np.bincount(g[fi], minlength=G)
        summ[f'reads_{m}'] = int(len(g)); summ[f'umis_{m}'] = int(len(fi))
    r = pd.DataFrame(res)
    r = r[r[[f'reads_{m}' for m in MODES]].sum(axis=1) > 0]
    r[['gene_id'] + [f'umis_{m}' for m in MODES] + [f'reads_{m}' for m in MODES]].to_csv(
        out_c + '.tmp', sep='\t', index=False, compression='gzip')
    os.replace(out_c + '.tmp', out_c)
    pd.DataFrame([summ]).to_csv(f'{a.out}/{lib.library}.summary.tsv', sep='\t', index=False)
    print(f'{lib.library}: {n_reads:,} reads; UMIs ' + ', '.join(f'{m} {summ[f"umis_{m}"]:,}' for m in MODES)
          + f'; {time.time() - t0:.0f} s', flush=True)
print(f'task {a.task} done in {time.time() - t0:.0f} s')
