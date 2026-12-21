"""
chunk_fasta.py
--------------
Cuts every sequence of a FASTA into consecutive pieces of --size bp for step 02 (whole-genome alignment). Each piece
is named <seq>@<offset>@<seq length>, which 02_wga.slurm uses to put the PAF back on chromosome coordinates. Pieces
made only of N are left out.

Run   : python chunk_fasta.py in.fa out.fa [--size 1000000]
Date: 2026-12-21
"""
import argparse, os
import pysam

ap = argparse.ArgumentParser()
ap.add_argument('fasta'); ap.add_argument('out')
ap.add_argument('--size', type=int, default=1_000_000)
a = ap.parse_args()
if not os.path.exists(a.fasta + ".fai"):
    pysam.faidx(a.fasta)
fa = pysam.FastaFile(a.fasta)
n = 0
with open(a.out, 'w') as o:
    for name in fa.references:
        L = fa.get_reference_length(name)
        for off in range(0, L, a.size):
            s = fa.fetch(name, off, min(off + a.size, L))
            if s.upper().count('N') == len(s):
                continue
            o.write(f'>{name}@{off}@{L}\n')
            for j in range(0, len(s), 100):
                o.write(s[j:j + 100] + '\n')
            n += 1
print(f'{n} pieces of <= {a.size} bp from {len(fa.references)} sequences')
