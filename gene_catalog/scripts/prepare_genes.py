"""
prepare_genes.py
----------------
Step 01 of the gene-content catalog. For each genome (B73 v5, PT HiLo) writes:

  <G>_genes.tsv       one row per gene: gene_id, seq (FASTA name), start, end (1-based), strand, tx (representative
                      transcript), seq_type (cds or exon), seq_len, biotype
  <G>_genes.fa        the representative transcript's spliced coding sequence (exons when it has no CDS), sense
                      strand, named by gene_id. Coding sequence is used for both genomes because the PT annotation has
                      no UTRs, so both sides are compared on the same kind of sequence.
  <G>_gaps.bed        runs of >= --gap-n Ns (assembly gaps), 0-based half-open
  chroms/<G>_<chr>.fa one FASTA per chromosome present in both genomes, for the per-chromosome alignment
  chrom_pairs.tsv     task, chrom, b73_seq, pt_seq (the array index of step 02)

Representative transcript: the one flagged canonical_transcript=1 in the GFF, else the one with the longest CDS
(else the longest spliced exon sequence).

Run   : python prepare_genes.py --b73-fa B73.fa --b73-gff B73.gff3[.gz] --pt-fa PT.fa --pt-gff PT.gff3[.gz] --out DIR
        [--gap-n 100]   (FASTAs uncompressed or bgzipped; a .fai index is made if missing)
Date: 2026-12-21
"""
import argparse, os, re, sys, time
from collections import defaultdict
import numpy as np, pandas as pd
import pysam
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'pt_kmer_check', 'scripts'))
from kmerlib import open_text, revcomp

ap = argparse.ArgumentParser()
ap.add_argument('--b73-fa', required=True); ap.add_argument('--b73-gff', required=True)
ap.add_argument('--pt-fa', required=True); ap.add_argument('--pt-gff', required=True)
ap.add_argument('--out', required=True)
ap.add_argument('--gap-n', type=int, default=100)
a = ap.parse_args()
os.makedirs(f'{a.out}/chroms', exist_ok=True)
t0 = time.time()


def log(msg):
    print(f'[{time.time() - t0:6.0f} s] {msg}', flush=True)


def norm_name(x):
    """chr01 / Chr1 / chr1 -> chr1 (case-insensitive, leading zeros of the number dropped)."""
    return re.sub(r'^(chr)0*(\d+)$', r'\1\2', str(x), flags=re.I).lower()


def parse_gff(path):
    genes, tx = {}, {}
    exons, cds = defaultdict(list), defaultdict(list)
    with open_text(path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 9:
                continue
            attr = dict(kv.split('=', 1) for kv in p[8].split(';') if '=' in kv)
            typ = p[2]
            if (typ == 'gene' or typ.endswith('_gene')) and 'ID' in attr:
                genes[attr['ID']] = (p[0], int(p[3]), int(p[4]), p[6], attr.get('biotype', typ))
            elif (typ in ('mRNA', 'transcript') or typ.endswith('RNA')) and 'ID' in attr:
                tx[attr['ID']] = (attr.get('Parent', attr['ID']).split(',')[0], p[0], p[6],
                                  attr.get('canonical_transcript', '') in ('1', 'true', 'True'))
            elif typ in ('exon', 'CDS'):
                for par in attr.get('Parent', '').split(','):
                    (exons if typ == 'exon' else cds)[par].append((int(p[3]), int(p[4])))
    return genes, tx, exons, cds


def fasta(path):
    if not os.path.exists(path + '.fai'):
        log(f'indexing {path}'); pysam.faidx(path)
    return pysam.FastaFile(path)


def gaps(fa, seq, n):
    s = fa.fetch(seq).upper()
    return [(m.start(), m.end()) for m in re.finditer('N{%d,}' % n, s)]


chrom_of = {}
for G, fa_path, gff in [('B73', a.b73_fa, a.b73_gff), ('PT', a.pt_fa, a.pt_gff)]:
    fa = fasta(fa_path)
    by_norm = {norm_name(r): r for r in fa.references}
    genes, tx, exons, cds = parse_gff(gff)
    log(f'{G}: {len(genes)} genes, {len(tx)} transcripts in the GFF')
    best = {}
    for t, (g, seq, strand, canon) in tx.items():
        c, e = sorted(cds.get(t, [])), sorted(exons.get(t, []))
        parts, kind = (c, 'cds') if c else (e, 'exon')
        if not parts:
            continue
        L = sum(y - x + 1 for x, y in parts)
        key = (canon, kind == 'cds', L)
        if g not in best or key > best[g][0]:
            best[g] = (key, t, seq, strand, parts, kind, L)
    rows, nmiss = [], 0
    with open(f'{a.out}/{G}_genes.fa', 'w') as o:
        for g, (key, t, seq, strand, parts, kind, L) in best.items():
            fseq = seq if seq in fa.references else by_norm.get(norm_name(seq))
            if fseq is None:
                nmiss += 1
                continue
            s = ''.join(fa.fetch(fseq, x - 1, y) for x, y in parts).upper()
            if strand == '-':
                s = revcomp(s.encode()).decode()
            gs, ge = (genes[g][1], genes[g][2]) if g in genes else (parts[0][0], parts[-1][1])
            rows.append((g, fseq, gs, ge, strand, t, kind, L, genes.get(g, ('',) * 5)[4]))
            o.write(f'>{g}\n{s}\n')
    if nmiss:
        log(f'WARNING: {nmiss} {G} genes on sequences missing from the FASTA (skipped)')
    df = pd.DataFrame(rows, columns=['gene_id', 'seq', 'start', 'end', 'strand', 'tx', 'seq_type', 'seq_len',
                                     'biotype']).sort_values(['seq', 'start'])
    df.to_csv(f'{a.out}/{G}_genes.tsv', sep='\t', index=False)
    log(f'{G}: {len(df)} genes written ({(df.seq_type == "cds").sum()} with CDS)')
    with open(f'{a.out}/{G}_gaps.bed', 'w') as o:
        ng = 0
        for r in fa.references:
            for x, y in gaps(fa, r, a.gap_n):
                o.write(f'{r}\t{x}\t{y}\n'); ng += 1
    log(f'{G}: {ng} gaps of >= {a.gap_n} N')
    chrom_of[G] = {norm_name(r): r for r in fa.references if re.match(r'^chr0*\d+$', r, flags=re.I)}

common = sorted(set(chrom_of['B73']) & set(chrom_of['PT']), key=lambda c: int(re.sub(r'\D', '', c)))
pairs = []
for i, c in enumerate(common, 1):
    for G in ('B73', 'PT'):
        dest = f'{a.out}/chroms/{G}_{c}.fa'
        if not os.path.exists(dest):
            fa = pysam.FastaFile(a.b73_fa if G == 'B73' else a.pt_fa)
            s = fa.fetch(chrom_of[G][c])
            with open(dest, 'w') as o:
                o.write(f'>{chrom_of[G][c]}\n')
                for j in range(0, len(s), 100):
                    o.write(s[j:j + 100] + '\n')
    pairs.append((i, c, chrom_of['B73'][c], chrom_of['PT'][c]))
pd.DataFrame(pairs, columns=['task', 'chrom', 'b73_seq', 'pt_seq']).to_csv(f'{a.out}/chrom_pairs.tsv', sep='\t',
                                                                          index=False)
log(f'{len(pairs)} chromosome pairs: {", ".join(c for _, c, _, _ in pairs)}')
