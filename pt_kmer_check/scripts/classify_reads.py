"""
classify_reads.py
-----------------
Step 3: for each library, assigns reads to genes with the k-mer gene index and classifies every assigned read by
its solid 31-mers (k-mers seen >= MIN_COUNT times across all libraries, from step 2):

  b73only k-mer   in B73 (genome or transcripts) and not in PT HiLo
  ptonly  k-mer   in PT HiLo and not in B73
  neither k-mer   in neither B73 nor PT HiLo        <- the quantity of interest
  (k-mers in both parents, or seen too rarely to be trusted, are uninformative and not counted by class)

  read class      neither   >= --nmin neither k-mers (a real allele difference covers up to 31 k-mers of a read;
                            --nmin keeps isolated recurrent errors out)
                  mixed     B73-only and PT-only k-mers, no neither
                  b73       B73-only k-mers only
                  pt        PT-only k-mers only
                  shared    no informative k-mer (identical in both parents over the read)
  neither_any     >= 1 neither k-mer (a looser count, reported alongside)

Poly-A: each read is cut at its first run of --polya A's. The junction of a transcript end and its poly-A tail is in
no genome, so without the cut every tailed read would look "neither".
Read assignment: a read goes to the gene with most of its gene-index hits when that gene has >= --min-hits hits and
>= --min-frac of all hits. Reads are counted raw and UMI-deduplicated (first read of each gene x UMI; the UMI is the
text after the last "_" in the read name, as written by fix_umi_names.sh).

Output per library (OUT_DIR/<library>.genes.tsv.gz): gene_id, reads_<class>, reads_neither_any, reads_total,
       umis_<class>, umis_neither_any, umis_total, kmers_valid, kmers_b73only, kmers_ptonly, kmers_neither
       and one row per library in OUT_DIR/<library>.summary.tsv.
Run   : python classify_reads.py --libraries libraries.tsv --task N --index gene_index.npz --kmers DIR --out DIR
        (DIR holds b73only.npy, ptonly.npy, neither.npy from step 2)
Date: 2026-12-17
"""
import argparse, os, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kmerlib import encode_batch, kmer_codes, member, read_fastq_batches

ap = argparse.ArgumentParser()
ap.add_argument('--libraries', required=True); ap.add_argument('--task', type=int, required=True)
ap.add_argument('--index', required=True); ap.add_argument('--kmers', required=True); ap.add_argument('--out', required=True)
ap.add_argument('--k', type=int, default=31); ap.add_argument('--hp', type=int, default=10)
ap.add_argument('--min-hits', type=int, default=5); ap.add_argument('--min-frac', type=float, default=0.8)
ap.add_argument('--nmin', type=int, default=5)
ap.add_argument('--polya', type=int, default=8,
                help='cut each read at its first run of this many A (poly-A tail + what follows); 0 = off')
ap.add_argument('--batch', type=int, default=100000)
ap.add_argument('--max-reads', type=int, default=0, help='stop after this many reads per library (0 = all)')
a = ap.parse_args()
t0 = time.time()
CLS = ['shared', 'b73', 'pt', 'mixed', 'neither']

libs = pd.read_csv(a.libraries, sep='\t', dtype=str)
libs = libs[libs.task.astype(int) == a.task]
idx = np.load(a.index)
gk, gg, genes = idx['kmers'], idx['gene'], idx['genes']
G = len(genes)
S = {n: np.load(f'{a.kmers}/{n}.npy', mmap_mode='r') for n in ['b73only', 'ptonly', 'neither']}
S = {n: np.asarray(v) for n, v in S.items()}
print(f'task {a.task}: {len(libs)} libraries; index {G} genes / {len(gk):,} k-mers; '
      + ', '.join(f'{n} {len(v):,}' for n, v in S.items()), flush=True)
os.makedirs(a.out, exist_ok=True)

for lib in libs.itertuples():
    out_genes = f'{a.out}/{lib.library}.genes.tsv.gz'
    if os.path.exists(out_genes) and os.path.exists(f'{a.out}/{lib.library}.summary.tsv'):
        print(f'{lib.library}: done already, skipped', flush=True); continue
    acc = {k: [] for k in ['gene', 'cls', 'nany', 'umi', 'nv', 'nb', 'np', 'nn']}
    n_reads = n_kmer = n_hit = n_ambig = 0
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
        nv = np.bincount(ridx, minlength=n)
        n_kmer += int((nv > 0).sum())
        # gene assignment
        hit = member(gk, codes)
        hr = ridx[hit]
        hg = gg[np.searchsorted(gk, codes[hit])].astype(np.int64)
        key, cnt = np.unique(hr.astype(np.int64) * G + hg, return_counts=True)
        rr, rg = key // G, key % G
        tot = np.bincount(rr, weights=cnt, minlength=n)
        o = np.lexsort((-cnt, rr))
        first = np.ones(len(o), bool); first[1:] = rr[o][1:] != rr[o][:-1]
        br, bg, bc = rr[o][first], rg[o][first], cnt[o][first]
        n_hit += len(br)
        ok = (bc >= a.min_hits) & (bc >= a.min_frac * tot[br])
        n_ambig += int((~ok & (bc >= a.min_hits)).sum())
        br, bg = br[ok], bg[ok]
        if not len(br):
            continue
        # k-mer classes per read
        nb = np.bincount(ridx, weights=member(S['b73only'], codes), minlength=n).astype(np.int64)
        npt = np.bincount(ridx, weights=member(S['ptonly'], codes), minlength=n).astype(np.int64)
        nn = np.bincount(ridx, weights=member(S['neither'], codes), minlength=n).astype(np.int64)
        cls = np.where(nn >= a.nmin, 4, np.where((nb > 0) & (npt > 0), 3, np.where(nb > 0, 1, np.where(npt > 0, 2, 0))))
        acc['gene'].append(bg); acc['cls'].append(cls[br]); acc['nany'].append((nn[br] > 0))
        acc['nv'].append(nv[br]); acc['nb'].append(nb[br]); acc['np'].append(npt[br]); acc['nn'].append(nn[br])
        acc['umi'].append(np.array([hash(names[i].rsplit(b'_', 1)[-1]) & ((1 << 40) - 1) for i in br], np.int64))
    if acc['gene']:
        d = {k: np.concatenate(v) for k, v in acc.items()}
    else:
        d = {k: np.zeros(0, np.int64) for k in acc}
    g, c = d['gene'].astype(np.int64), d['cls'].astype(np.int64)
    res = {'gene_id': genes}
    rc = np.bincount(g * 5 + c, minlength=G * 5).reshape(G, 5)
    for j, nm in enumerate(CLS):
        res[f'reads_{nm}'] = rc[:, j]
    res['reads_neither_any'] = np.bincount(g, weights=d['nany'], minlength=G).astype(np.int64)
    res['reads_total'] = rc.sum(1)
    _, fi = np.unique((g << 40) | d['umi'].astype(np.int64), return_index=True)
    uc = np.bincount(g[fi] * 5 + c[fi], minlength=G * 5).reshape(G, 5)
    for j, nm in enumerate(CLS):
        res[f'umis_{nm}'] = uc[:, j]
    res['umis_neither_any'] = np.bincount(g[fi], weights=d['nany'][fi], minlength=G).astype(np.int64)
    res['umis_total'] = uc.sum(1)
    for nm, k in [('kmers_valid', 'nv'), ('kmers_b73only', 'nb'), ('kmers_ptonly', 'np'), ('kmers_neither', 'nn')]:
        res[nm] = np.bincount(g, weights=d[k], minlength=G).astype(np.int64)
    r = pd.DataFrame(res)
    r = r[r.reads_total > 0]
    r.to_csv(out_genes + '.tmp', sep='\t', index=False, compression='gzip')
    os.replace(out_genes + '.tmp', out_genes)
    summ = pd.DataFrame([dict(library=lib.library, unit_id=lib.unit_id, role=lib.role, line=lib.line,
                              reads=n_reads, reads_with_kmers=n_kmer, reads_hitting_index=n_hit,
                              reads_ambiguous=n_ambig, reads_assigned=int(len(g)), umis_assigned=int(len(fi)),
                              genes_with_reads=int(len(r)),
                              **{f'reads_{nm}': int(rc[:, j].sum()) for j, nm in enumerate(CLS)})])
    summ.to_csv(f'{a.out}/{lib.library}.summary.tsv', sep='\t', index=False)
    print(f'{lib.library}: {n_reads:,} reads, {len(g):,} assigned ({100 * len(g) / max(n_reads, 1):.1f}%), '
          f'neither {100 * rc[:, 4].sum() / max(len(g), 1):.2f}%, {time.time() - t0:.0f} s', flush=True)
print(f'task {a.task} done in {time.time() - t0:.0f} s')
