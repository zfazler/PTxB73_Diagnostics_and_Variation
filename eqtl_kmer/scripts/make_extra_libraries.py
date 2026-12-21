"""
make_extra_libraries.py
-----------------------
Lists the libraries that the eQTL needs but the shared k-mer matrix lacks. count_bias counted one library per unit in
the dkHMM export's units.tsv (RILs and B73 checks). The NILs and NIL-DHs are in the VCF and in the original eQTL, but
dkHMM lists them in other_units.tsv, so they were not counted. This writes them in the libraries.tsv format of
pt_kmer_check's make_libraries.py, so count_bias's count_reads.py can count them with the same index and settings.

Kept: other_units.tsv rows with qc_genotype == pass whose unit_id is a VCF plant and not already a column of the
shared matrix. FASTQ paths come from the genotyping sample sheet (samples.tsv clean_fastq).
Output: <out>/extra_libraries.tsv (task, library, unit_id, role, line, fastq)
Run   : python make_extra_libraries.py --export EXPORT --samples samples.tsv --vcf-key share/sample_key.tsv
                                       --matrix counts_shared.tsv.gz --out DIR [--per-task 10]
Date: 2026-12-21
"""
import argparse, gzip, os, sys
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('--export', required=True); ap.add_argument('--samples', required=True)
ap.add_argument('--vcf-key', required=True); ap.add_argument('--matrix', required=True)
ap.add_argument('--out', required=True); ap.add_argument('--per-task', type=int, default=10)
a = ap.parse_args()

with gzip.open(a.matrix, 'rt') as f:
    have = set(f.readline().rstrip('\n').split('\t')[1:])
o = pd.read_csv(f'{a.export}/other_units.tsv', sep='\t', dtype=str)
key = pd.read_csv(a.vcf_key, sep='\t', dtype=str)
s = pd.read_csv(a.samples, sep='\t', dtype=str)
o = o[o.qc_genotype.eq('pass') & o.unit_id.isin(key.unit_id) & ~o.unit_id.isin(have)]
o = o.drop_duplicates('unit_id')
m = o.merge(s[['sample_id', 'clean_fastq']], on='sample_id', how='left')
miss = m.clean_fastq.isna() | ~m.clean_fastq.fillna('').map(os.path.exists)
if miss.any():
    print(f'WARNING: {miss.sum()} libraries have no FASTQ (dropped): {", ".join(m.sample_id[miss].head(5))}')
m = m[~miss].reset_index(drop=True)
if m.empty:
    sys.exit('no extra libraries to count')
m['task'] = m.index // a.per_task + 1
m['role'] = 'other'
os.makedirs(a.out, exist_ok=True)
m.rename(columns={'sample_id': 'library', 'clean_fastq': 'fastq'})[
    ['task', 'library', 'unit_id', 'role', 'line', 'fastq']].to_csv(f'{a.out}/extra_libraries.tsv', sep='\t', index=False)
cls = key.set_index('unit_id')['class'].reindex(m.unit_id).value_counts().to_dict()
print(f'{len(m)} extra libraries ({cls}); shared matrix already has {len(have)} units; {m.task.max()} array tasks')
