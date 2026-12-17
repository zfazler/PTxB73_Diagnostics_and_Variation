"""
kmc_dump_to_npy.py
------------------
Converts a KMC text dump (`kmc_tools transform DB dump out.txt`: "<kmer>\t<count>" per line) to a sorted array of
canonical uint64 k-mer codes (.npy) that classify_reads.py can search.
Run: python kmc_dump_to_npy.py dump.txt out.npy [--k 31]
Date: 2026-12-17
"""
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kmerlib import strings_to_codes

ap = argparse.ArgumentParser()
ap.add_argument('dump'); ap.add_argument('out'); ap.add_argument('--k', type=int, default=31)
a = ap.parse_args()
parts = []
with open(a.dump, 'rb') as f:
    while True:
        lines = f.readlines(1 << 26)
        if not lines:
            break
        parts.append(strings_to_codes(lines, a.k))
arr = np.unique(np.concatenate(parts)) if parts else np.zeros(0, np.uint64)
np.save(a.out, arr)
print(f'{a.dump}: {len(arr):,} k-mers -> {a.out}')
