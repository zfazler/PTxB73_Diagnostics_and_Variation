"""
build_gene_index.py
-------------------
Step 1b: k-mer -> gene index used to assign reads to genes without alignment. A gene's k-mers are those of its
B73 spliced 3' region, B73 genomic 3' region and projected PT window (gene_windows.fa, from prepare_references.py),
so a read is assigned whether it carries the B73 or the PT allele, and even when it is too divergent for STAR.
k-mers found in more than one gene are dropped (paralogs, overlapping genes), and poly-A / low-complexity k-mers
are dropped.

Output: gene_index.npz with kmers (sorted uint64), gene (int32 index into genes), genes (names), and a log line
        with the number of genes, k-mers kept and k-mers dropped as shared.
Run   : python build_gene_index.py gene_windows.fa gene_index.npz [--k 31 --hp 10]
Date: 2026-12-17
"""
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kmerlib import read_fasta, seq_kmers

ap = argparse.ArgumentParser()
ap.add_argument('fasta'); ap.add_argument('out')
ap.add_argument('--k', type=int, default=31); ap.add_argument('--hp', type=int, default=10)
a = ap.parse_args()

genes, gidx, ks, gs = [], {}, [], []
for name, seq in read_fasta(a.fasta):
    gene, part = name.rsplit('|', 1)
    if part == 'b73_core':
        continue
    if gene not in gidx:
        gidx[gene] = len(genes); genes.append(gene)
    km = seq_kmers(seq, a.k, a.hp)
    ks.append(km); gs.append(np.full(len(km), gidx[gene], np.int32))
k = np.concatenate(ks); g = np.concatenate(gs)
o = np.lexsort((g, k)); k, g = k[o], g[o]
pair_new = np.ones(len(k), bool); pair_new[1:] = (k[1:] != k[:-1]) | (g[1:] != g[:-1])
k, g = k[pair_new], g[pair_new]                                   # unique (kmer, gene) pairs
first = np.ones(len(k), bool); first[1:] = k[1:] != k[:-1]
n_genes_per_kmer = np.diff(np.append(np.flatnonzero(first), len(k)))
uniq = np.repeat(n_genes_per_kmer == 1, n_genes_per_kmer)
np.savez(a.out, kmers=k[uniq], gene=g[uniq], genes=np.array(genes))
per_gene = np.bincount(g[uniq], minlength=len(genes))
print(f'gene index: {len(genes)} genes, {uniq.sum():,} gene-specific k-mers kept, '
      f'{(n_genes_per_kmer > 1).sum():,} k-mers shared by >1 gene dropped; '
      f'genes with < 50 specific k-mers: {(per_gene < 50).sum()}')
