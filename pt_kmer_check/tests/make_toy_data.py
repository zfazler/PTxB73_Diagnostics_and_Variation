"""
make_toy_data.py
----------------
Builds a small synthetic data set with the same file layout as Hazel, to test the whole pt_kmer_check chain:
two 300-kb B73 chromosomes with 60 genes, a "PT HiLo" genome with gene-specific SNP divergence (0-6%), a TRUE PT
parent that differs from HiLo by FRAC x that divergence (the scenario the check is meant to detect), dkHMM-style
export files (units, genes, calls), a projection audit, a sample sheet and per-library FASTQs with UMIs, PCR
duplicates, sequencing errors and poly-A tails.
Run: python make_toy_data.py OUT_DIR [--frac 0.5]
Date: 2026-12-17
"""
import argparse, gzip, os
import numpy as np, pandas as pd

ap = argparse.ArgumentParser(); ap.add_argument('out'); ap.add_argument('--frac', type=float, default=0.5)
ap.add_argument('--seed', type=int, default=7)
a = ap.parse_args()
rng = np.random.default_rng(a.seed)
O = a.out; os.makedirs(f'{O}/export', exist_ok=True); os.makedirs(f'{O}/fastq', exist_ok=True)
NT = np.array(list('ACGT'))
CL, NG = 300_000, 30
DIVS = [0, 0, 0.005, 0.01, 0.02, 0.04, 0.06]


def mutate(seq, lo, hi, rate):
    n = rng.binomial(hi - lo, rate)
    for p in rng.choice(np.arange(lo, hi), n, replace=False):
        seq[p] = rng.choice([c for c in 'ACGT' if c != seq[p]])


def rc(s):
    return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


b73 = {c: NT[rng.choice(4, CL, p=[.28, .22, .22, .28])].astype('<U1') for c in ['chr1', 'chr2']}
genes = []
for c in b73:
    for i in range(NG):
        s = 5000 + i * 9500
        strand = '+' if i % 2 == 0 else '-'
        ex = [(s, s + 299), (s + 900, s + 1199), (s + 1800, s + 2799)]      # last exon 1 kb (3' end on '+')
        genes.append(dict(gene=f'Zm00001eb{c[-1]}{i:04d}0', chrom=c, strand=strand, ex=ex,
                          div=DIVS[rng.integers(len(DIVS))]))
hilo = {c: s.copy() for c, s in b73.items()}
parent = {}
for c in hilo:
    mutate(hilo[c], 0, CL, 0.001)
for gd in genes:
    lo, hi = gd['ex'][0][0] - 1500, gd['ex'][-1][1] + 1500
    mutate(hilo[gd['chrom']], lo - 1, hi, gd['div'])
parent = {c: s.copy() for c, s in hilo.items()}
for gd in genes:
    lo, hi = gd['ex'][0][0] - 1500, gd['ex'][-1][1] + 1500
    mutate(parent[gd['chrom']], lo - 1, hi, a.frac * gd['div'])

for name, g in [('B73.fa', b73), ('PT.fa', hilo)]:
    with open(f'{O}/{name}', 'w') as f:
        for c, s in g.items():
            f.write(f'>{c} toy\n' + '\n'.join(''.join(s[i:i + 80]) for i in range(0, CL, 80)) + '\n')
for name, pre in [('B73.gff3', 'Zm00001eb'), ('PT.gff3', 'Zm00109aa')]:
    with open(f'{O}/{name}', 'w') as f:
        f.write('##gff-version 3\n')
        for gd in genes:
            gid = gd['gene'].replace('Zm00001eb', pre); t = gid + '_T001'
            s0, s1 = gd['ex'][0][0], gd['ex'][-1][1]
            f.write(f"{gd['chrom']}\ttoy\tgene\t{s0}\t{s1}\t.\t{gd['strand']}\t.\tID={gid}\n")
            f.write(f"{gd['chrom']}\ttoy\tmRNA\t{s0}\t{s1}\t.\t{gd['strand']}\t.\tID={t};Parent={gid}\n")
            for x, y in gd['ex']:
                f.write(f"{gd['chrom']}\ttoy\texon\t{x}\t{y}\t.\t{gd['strand']}\t.\tParent={t}\n")


def tx3(g, gd, n):
    s = ''.join(''.join(g[gd['chrom']][x - 1:y]) for x, y in gd['ex'])
    return (s if gd['strand'] == '+' else rc(s))[-n:]


aud = []
for gd in genes:
    x, y = gd['ex'][-1] if gd['strand'] == '+' else gd['ex'][0]
    w0, w1 = (y - 500, y) if gd['strand'] == '+' else (x - 1, x - 1 + 500)
    aud.append(dict(gene_id=gd['gene'], assembly='PT', contig=gd['chrom'], start=w0, end=w1, strand='+',
                    identity=round(1 - gd['div'], 4), query_coverage=1.0, mapq=60))
pd.DataFrame(aud).to_csv(f'{O}/projection_audit.tsv', sep='\t', index=False)
pd.DataFrame([dict(gene_id=g['gene'], chrom=g['chrom'], midpoint=g['ex'][1][0], reliable=1) for g in genes]).to_csv(
    f'{O}/export/genes.tsv', sep='\t', index=False)

units = [(f'PN1_SID{i}', 'parent_a' if i < 3 else 'sample') for i in range(12)]
calls = pd.DataFrame(0, index=[g['gene'] for g in genes], columns=[u for u, _ in units])
for u, role in units:
    if role == 'sample':
        for c in ['chr1', 'chr2']:
            idx = [g['gene'] for g in genes if g['chrom'] == c]
            bp = rng.integers(5, 25)
            first = rng.integers(2) * 2
            calls.loc[idx[:bp], u] = first; calls.loc[idx[bp:], u] = 2 - first
calls.iloc[0, 5] = -1
calls.index.name = 'gene_id'
calls.to_csv(f'{O}/export/individual_call.tsv.gz', sep='\t', compression='gzip')
U, S = [], []
for u, role in units:
    lib = f'{u}__LINE{u[-2:]}'
    U.append(dict(unit_id=u, unit_type='individual', role=role, line='B73' if role == 'parent_a' else f'L{u[-2:]}',
                  source_library=lib, tissue='leaf', informative_molecules=1000))
    fq = f'{O}/fastq/{lib}.fq.gz'
    S.append(dict(sample_id=lib, clean_fastq=os.path.abspath(fq)))
    n = 0
    with gzip.open(fq, 'wt') as f:
        for gd in genes:
            src = parent if calls.at[gd['gene'], u] == 2 else b73
            t = tx3(src, gd, 900)
            for m in range(40):
                umi = ''.join(rng.choice(NT, 10))
                st = rng.integers(0, len(t) - 100)
                r = t[st:st + 100]
                if rng.random() < 0.3:
                    cut = rng.integers(60, 95); r = t[len(t) - cut:] + 'A' * (100 - cut)
                for dup in range(rng.integers(1, 3)):
                    q = list(r)
                    for p in np.flatnonzero(rng.random(len(q)) < 0.003):
                        q[p] = rng.choice(NT)
                    n += 1
                    f.write(f'@read{n}_{umi}\n{"".join(q)}\n+\n{"I" * len(q)}\n')
pd.DataFrame(U).to_csv(f'{O}/export/units.tsv', sep='\t', index=False)
pd.DataFrame(S).to_csv(f'{O}/samples.tsv', sep='\t', index=False)
print(f'toy data in {O}: {len(genes)} genes, {len(units)} units, divergence levels {sorted(set(DIVS))}, frac {a.frac}')
