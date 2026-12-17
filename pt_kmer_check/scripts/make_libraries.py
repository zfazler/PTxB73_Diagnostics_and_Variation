"""
make_libraries.py
-----------------
Lists the libraries to classify: one per genotyped unit in the dkHMM export (units.tsv: unit_id -> source_library),
with its clean per-library FASTQ from the genotyping sample sheet (samples.tsv: sample_id -> clean_fastq).
These are the demultiplexed, cleaned cDNA reads dkHMM counted, with the UMI at the end of the read name.

Output: libraries.tsv (task, library, unit_id, role, line, fastq) and fastq_list.txt (one path per line, for KMC).
        task = 1-based array task that will process the library (--per-task libraries per task).
Run   : python make_libraries.py EXPORT_DIR SAMPLES_TSV OUT_DIR [--per-task 10]
Date: 2026-12-17
"""
import argparse, os, sys
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('export'); ap.add_argument('samples'); ap.add_argument('out')
ap.add_argument('--per-task', type=int, default=10)
a = ap.parse_args()
u = pd.read_csv(f'{a.export}/units.tsv', sep='\t', dtype=str)
s = pd.read_csv(a.samples, sep='\t', dtype=str)
m = u.merge(s[['sample_id', 'clean_fastq']], left_on='source_library', right_on='sample_id', how='left')
miss = m.clean_fastq.isna()
if miss.any():
    print(f'WARNING: {miss.sum()} units have no clean_fastq in {a.samples} (dropped): '
          f'{", ".join(m.source_library[miss].head(5))}')
m = m[~miss].copy()
gone = ~m.clean_fastq.map(os.path.exists)
if gone.any():
    print(f'WARNING: {gone.sum()} FASTQ files do not exist (dropped), e.g. {m.clean_fastq[gone].iloc[0]}')
    m = m[~gone]
if m.empty:
    sys.exit('no libraries left; check EXPORT_DIR and SAMPLES_TSV in config.sh')
m = m.reset_index(drop=True)
m['task'] = m.index // a.per_task + 1
os.makedirs(a.out, exist_ok=True)
m.rename(columns={'source_library': 'library', 'clean_fastq': 'fastq'})[
    ['task', 'library', 'unit_id', 'role', 'line', 'fastq']].to_csv(f'{a.out}/libraries.tsv', sep='\t', index=False)
with open(f'{a.out}/fastq_list.txt', 'w') as f:
    f.write('\n'.join(m.clean_fastq) + '\n')
print(f'{len(m)} libraries ({m.role.value_counts().to_dict()}), {m.task.max()} array tasks of up to {a.per_task}')
