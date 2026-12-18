"""
classify_reads.py
-----------------
Step 3: for each library, assigns reads to genes with the k-mer gene index and classifies every assigned read by its
31-mers against the two parents (B73.npy, PT.npy from step 2: every k-mer of each genome plus its transcripts):

  b73only k-mer   in B73 and not in PT HiLo
  ptonly  k-mer   in PT HiLo and not in B73
  neither k-mer   in neither parent                  <- the quantity of interest
  (k-mers in both parents are uninformative)

Sequencing errors also make "neither" k-mers (one error breaks up to 31 of them), and at this depth the same error
recurs many times across the data set, so a global "seen >= 2 times" filter does not remove them. Instead a neither
k-mer counts only when it is SUPPORTED: carried by >= --min-mol distinct molecules (gene x UMI) of the same library.
A real difference between the plant and both references is on every molecule of that allele; a random error is on
one. PCR duplicates share a UMI, so they cannot support each other.

  read class      neither   >= --nmin supported neither k-mers
                  mixed     B73-only and PT-only k-mers, no neither
                  b73       B73-only k-mers only
                  pt        PT-only k-mers only
                  shared    no informative k-mer (identical in both parents over the read)
  neither_any     >= --nmin neither k-mers with or without support (the unfiltered count, reported alongside)

Poly-A: each read is cut at its first run of --polya A's. The junction of a transcript end and its poly-A tail is in
no genome, so without the cut every tailed read would look "neither".
Read assignment: a read goes to the gene with most of its gene-index hits when that gene has >= --min-hits hits and
>= --min-frac of all hits. Reads are counted raw and UMI-deduplicated (first read of each gene x UMI; the UMI is the
text after the last "_" in the read name, as written by fix_umi_names.sh).

Output per library (OUT_DIR/<library>.genes.tsv.gz): gene_id, reads_<class>, reads_neither_any, reads_total,
       umis_<class>, umis_neither_any, umis_total, kmers_valid, kmers_b73only, kmers_ptonly, kmers_neither,
       kmers_neither_raw; and one row per library in OUT_DIR/<library>.summary.tsv.
Run   : python classify_reads.py --libraries libraries.tsv --task N --index gene_index.npz --kmers DIR --out DIR
        (DIR holds B73.npy and PT.npy from step 2)
Date: 2026-12-18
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
ap.add_argument('--min-mol', type=int, default=2, help='molecules (gene x UMI) of the library that must carry a '
                'neither k-mer for it to count')
ap.add_argument('--polya', type=int, default=8,
                help='cut each read at its first run of this many A (poly-A tail + what follows); 0 = off')
ap.add_argument('--batch', type=int, default=100000)
ap.add_argument('--max-reads', type=int, default=0, help='stop after this many reads per library (0 = all)')
a = ap.parse_args()
t0 = time.time()
CLS = ['shared', 'b73', 'pt', 'mixed', 'neither']


def member_sorted(arr, q):
    """member() with the queries sorted first: far fewer cache misses on a 0.8-billion-entry array."""
    u, inv = np.unique(q, return_inverse=True)
    return member(arr, u)[inv]


libs = pd.read_csv(a.libraries, sep='\t', dtype=str)
libs = libs[libs.task.astype(int) == a.task]
idx = np.load(a.index)
gk, gg, genes = idx['kmers'], idx['gene'], idx['genes']
G = len(genes)
B73 = np.load(f'{a.kmers}/B73.npy')
PT = np.load(f'{a.kmers}/PT.npy')
print(f'task {a.task}: {len(libs)} libraries; index {G} genes / {len(gk):,} k-mers; B73 {len(B73):,} k-mers, '
      f'PT {len(PT):,} k-mers; loaded in {time.time() - t0:.0f} s', flush=True)
os.makedirs(a.out, exist_ok=True)

for lib in libs.itertuples():
    out_genes = f'{a.out}/{lib.library}.genes.tsv.gz'
    if os.path.exists(out_genes) and os.path.exists(f'{a.out}/{lib.library}.summary.tsv'):
        print(f'{lib.library}: done already, skipped', flush=True); continue
    acc = {k: [] for k in ['gene', 'umi', 'nv', 'nb', 'np', 'nraw']}
    nk_code, nk_row = [], []
    n_reads = n_kmer = n_hit = n_ambig = n_rows = 0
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
        # parent membership, only for k-mers of assigned reads
        row_of = np.full(n, -1, np.int64); row_of[br] = np.arange(len(br)) + n_rows
        keep = row_of[ridx] >= 0
        kr, kc = ridx[keep], codes[keep]
        inB, inP = member_sorted(B73, kc), member_sorted(PT, kc)
        nei = ~inB & ~inP
        acc['nb'].append(np.bincount(kr, weights=inB & ~inP, minlength=n)[br].astype(np.int64))
        acc['np'].append(np.bincount(kr, weights=inP & ~inB, minlength=n)[br].astype(np.int64))
        acc['nraw'].append(np.bincount(kr, weights=nei, minlength=n)[br].astype(np.int64))
        acc['nv'].append(nv[br]); acc['gene'].append(bg)
        acc['umi'].append(np.array([hash(names[i].rsplit(b'_', 1)[-1]) & ((1 << 40) - 1) for i in br], np.int64))
        nk_code.append(kc[nei]); nk_row.append(row_of[kr[nei]])
        n_rows += len(br)
    if n_rows:
        d = {k: np.concatenate(v) for k, v in acc.items()}
        ncode, nrow = np.concatenate(nk_code), np.concatenate(nk_row)
    else:
        d = {k: np.zeros(0, np.int64) for k in acc}
        ncode, nrow = np.zeros(0, np.uint64), np.zeros(0, np.int64)
    g = d['gene'].astype(np.int64)
    mol = (g << 40) | d['umi'].astype(np.int64)                         # molecule = gene x UMI
    # supported neither k-mers: carried by >= min_mol distinct molecules of this library
    if len(ncode):
        pm = mol[nrow]
        o = np.lexsort((pm, ncode))
        sc, sm = ncode[o], pm[o]
        newpair = np.ones(len(o), bool); newpair[1:] = (sc[1:] != sc[:-1]) | (sm[1:] != sm[:-1])
        newcode = np.ones(len(o), bool); newcode[1:] = sc[1:] != sc[:-1]
        code_id = np.cumsum(newcode) - 1
        nmol = np.bincount(code_id, weights=newpair)
        sup = np.empty(len(o), bool); sup[o] = nmol[code_id] >= a.min_mol
        nn = np.bincount(nrow, weights=sup, minlength=n_rows).astype(np.int64)
    else:
        nn = np.zeros(n_rows, np.int64)
    nb, npt, nraw = d['nb'], d['np'], d['nraw']
    c = np.where(nn >= a.nmin, 4, np.where((nb > 0) & (npt > 0), 3, np.where(nb > 0, 1, np.where(npt > 0, 2, 0))))
    nany = nraw >= a.nmin
    res = {'gene_id': genes}
    rc = np.bincount(g * 5 + c, minlength=G * 5).reshape(G, 5)
    for j, nm in enumerate(CLS):
        res[f'reads_{nm}'] = rc[:, j]
    res['reads_neither_any'] = np.bincount(g, weights=nany, minlength=G).astype(np.int64)
    res['reads_total'] = rc.sum(1)
    _, fi = np.unique(mol, return_index=True)
    uc = np.bincount(g[fi] * 5 + c[fi], minlength=G * 5).reshape(G, 5)
    for j, nm in enumerate(CLS):
        res[f'umis_{nm}'] = uc[:, j]
    res['umis_neither_any'] = np.bincount(g[fi], weights=nany[fi], minlength=G).astype(np.int64)
    res['umis_total'] = uc.sum(1)
    for nm, arr in [('kmers_valid', d['nv']), ('kmers_b73only', nb), ('kmers_ptonly', npt), ('kmers_neither', nn),
                    ('kmers_neither_raw', nraw)]:
        res[nm] = np.bincount(g, weights=arr, minlength=G).astype(np.int64)
    r = pd.DataFrame(res)
    r = r[r.reads_total > 0]
    r.to_csv(out_genes + '.tmp', sep='\t', index=False, compression='gzip')
    os.replace(out_genes + '.tmp', out_genes)
    summ = pd.DataFrame([dict(library=lib.library, unit_id=lib.unit_id, role=lib.role, line=lib.line,
                              reads=n_reads, reads_with_kmers=n_kmer, reads_hitting_index=n_hit,
                              reads_ambiguous=n_ambig, reads_assigned=int(len(g)), umis_assigned=int(len(fi)),
                              genes_with_reads=int(len(r)), reads_neither_any=int(nany.sum()),
                              **{f'reads_{nm}': int(rc[:, j].sum()) for j, nm in enumerate(CLS)})])
    summ.to_csv(f'{a.out}/{lib.library}.summary.tsv', sep='\t', index=False)
    print(f'{lib.library}: {n_reads:,} reads, {len(g):,} assigned ({100 * len(g) / max(n_reads, 1):.1f}%), '
          f'neither {100 * rc[:, 4].sum() / max(len(g), 1):.2f}% (unfiltered {100 * nany.sum() / max(len(g), 1):.2f}%), '
          f'{time.time() - t0:.0f} s', flush=True)
print(f'task {a.task} done in {time.time() - t0:.0f} s')
