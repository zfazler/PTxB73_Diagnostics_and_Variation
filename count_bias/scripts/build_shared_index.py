"""
build_shared_index.py
---------------------
Step 2a: k-mer -> gene index for allele-agnostic counting. Uses the per-gene 3' sequences that pt_kmer_check's
prepare_references.py writes to gene_windows.fa:
  <gene>|b73_spliced, <gene>|b73_genomic   the B73 allele (B73 v5 3' region, spliced and genomic)
  <gene>|pt_window                         the PT allele (the dkHMM 3' window projected onto PT HiLo, padded)
Every k-mer gets flags: 1 = in the gene's B73 sequences, 2 = in its PT window, 3 = in both ("shared").
A read from either allele that lies in sequence identical between the alleles carries exactly the same shared
k-mers, so counting reads by shared k-mers alone treats the two alleles the same way.
k-mers found in more than one gene (paralogs, overlapping genes) and poly-A / low-complexity k-mers are dropped.

Output: shared_index.npz (kmers sorted uint64, gene int32, flag uint8, genes) and gene_kmers.tsv
        (gene_id, n_b73, n_pt, n_shared, shared_frac = n_shared / n_b73; genes without a PT window have n_pt 0).
Run   : python build_shared_index.py gene_windows.fa OUT_DIR [--k 31 --hp 10]
Date: 2026-12-17
"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'pt_kmer_check', 'scripts'))
from kmerlib import read_fasta, seq_kmers

ap = argparse.ArgumentParser()
ap.add_argument('fasta'); ap.add_argument('out')
ap.add_argument('--k', type=int, default=31); ap.add_argument('--hp', type=int, default=10)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

genes, gidx, ks, gs, fs = [], {}, [], [], []
for name, seq in read_fasta(a.fasta):
    gene, part = name.rsplit('|', 1)
    if part not in ('b73_spliced', 'b73_genomic', 'pt_window'):
        continue
    if gene not in gidx:
        gidx[gene] = len(genes); genes.append(gene)
    km = seq_kmers(seq, a.k, a.hp)
    ks.append(km); gs.append(np.full(len(km), gidx[gene], np.int32))
    fs.append(np.full(len(km), 2 if part == 'pt_window' else 1, np.uint8))
k, g, f = np.concatenate(ks), np.concatenate(gs), np.concatenate(fs)
del ks, gs, fs
o = np.lexsort((g, k)); k, g, f = k[o], g[o], f[o]
# OR the flags of identical (kmer, gene) pairs
new = np.ones(len(k), bool); new[1:] = (k[1:] != k[:-1]) | (g[1:] != g[:-1])
grp = np.cumsum(new) - 1
flag = np.zeros(new.sum(), np.uint8)
np.bitwise_or.at(flag, grp, f)
k, g = k[new], g[new]
first = np.ones(len(k), bool); first[1:] = k[1:] != k[:-1]
n_genes = np.diff(np.append(np.flatnonzero(first), len(k)))
uniq = np.repeat(n_genes == 1, n_genes)
k, g, flag = k[uniq], g[uniq], flag[uniq]
np.savez(f'{a.out}/shared_index.npz', kmers=k, gene=g, flag=flag, genes=np.array(genes))
G = len(genes)
nb = np.bincount(g[(flag & 1) > 0], minlength=G)
npt = np.bincount(g[(flag & 2) > 0], minlength=G)
ns = np.bincount(g[flag == 3], minlength=G)
t = pd.DataFrame(dict(gene_id=genes, n_b73=nb, n_pt=npt, n_shared=ns))
t['shared_frac'] = np.where(t.n_b73 > 0, t.n_shared / t.n_b73.clip(lower=1), np.nan)
t.to_csv(f'{a.out}/gene_kmers.tsv', sep='\t', index=False, float_format='%.4g')
print(f'shared index: {G} genes, {len(k):,} gene-specific k-mers ({(flag == 3).sum():,} shared, '
      f'{(flag == 1).sum():,} B73-only, {(flag == 2).sum():,} PT-only); {(n_genes > 1).sum():,} k-mers dropped '
      f'as shared by >1 gene; genes with a PT window: {(npt > 0).sum()}, with < 50 shared k-mers among them: '
      f'{((npt > 0) & (ns < 50)).sum()}')
