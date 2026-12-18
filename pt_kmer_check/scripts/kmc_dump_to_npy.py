"""
kmc_dump_to_npy.py
------------------
Converts a sorted KMC text dump (`kmc_tools transform DB dump -s out.txt`: "<kmer>\t<count>" per line) to a sorted
array of canonical uint64 k-mer codes (.npy) that classify_reads.py searches.

The array is written chunk by chunk into a memory-mapped .npy, so memory stays small even for the ~800 million
k-mers of a maize genome. A sorted dump of canonical k-mers is already in numeric order; this is checked, and the
array is sorted in place (needs RAM for the whole array) only if the check fails.
Run: python kmc_dump_to_npy.py dump.txt out.npy --n N_KMERS [--k 31]
Date: 2026-12-18
"""
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kmerlib import strings_to_codes

ap = argparse.ArgumentParser()
ap.add_argument('dump'); ap.add_argument('out')
ap.add_argument('--n', type=int, required=True, help='number of k-mers in the dump (kmc_tools info: total k-mers)')
ap.add_argument('--k', type=int, default=31)
a = ap.parse_args()
tmp = a.out[:-4] + '.tmp.npy' if a.out.endswith('.npy') else a.out + '.tmp.npy'
arr = np.lib.format.open_memmap(tmp, mode='w+', dtype=np.uint64, shape=(a.n,))
i, last, ordered = 0, None, True
with open(a.dump, 'rb') as f:
    while True:
        lines = f.readlines(1 << 27)
        if not lines:
            break
        c = strings_to_codes(lines, a.k)
        if i + len(c) > a.n:
            sys.exit(f'dump has more than --n {a.n} k-mers')
        arr[i:i + len(c)] = c
        if ordered and len(c):
            ordered = bool(np.all(c[1:] > c[:-1])) and (last is None or c[0] > last)
            last = c[-1]
        i += len(c)
if i != a.n:
    sys.exit(f'dump has {i} k-mers, expected --n {a.n}')
if not ordered:
    print('WARNING: dump not in canonical numeric order; sorting in place', flush=True)
    arr.sort()
arr.flush(); del arr
os.replace(tmp, a.out)
print(f'{a.dump}: {i:,} k-mers -> {a.out} ({"already sorted" if ordered else "sorted"})')
