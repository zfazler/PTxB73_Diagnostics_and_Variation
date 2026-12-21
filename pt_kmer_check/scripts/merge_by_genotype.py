"""
merge_by_genotype.py
--------------------
Step 4: sums the per-library gene counts of classify_reads.py by the plant's dkHMM genotype AT EACH GENE:

  PP    PT/PT call (2) in a population plant      <- reads that should all match PT HiLo if HiLo is the PT parent
  BB    B73/B73 call (0) in a population plant    <- internal control: same genes, same libraries, B73 allele
  ctrl  the 26 B73 check plants (role parent_a)   <- external control
  het   heterozygous call (1)
  (uncertain calls, -1, and genes missing from the export are left out)

Outputs (OUT_DIR):
  gene_summary.tsv.gz   one row per gene: window/divergence columns from gene_windows.tsv, then for each group
                        <group>_n_units, <group>_n_units_neither (units with >= 1 neither UMI), and the summed
                        reads_*, umis_*, kmers_* columns. This is the small table to share back.
  unit_summary.tsv      per unit x group x divergence bin: UMIs by class (to see whether some lines' PT segments
                        differ from HiLo more than others, e.g. residual heterozygosity in the PT parent).
  library_summary.tsv   the per-library read accounting from step 3, concatenated.
Run   : python merge_by_genotype.py --libraries libraries.tsv --classified DIR --export EXPORT_DIR
                                    --windows gene_windows.tsv --out DIR
Date: 2026-12-17
"""
import argparse, os
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('--libraries', required=True); ap.add_argument('--classified', required=True)
ap.add_argument('--export', required=True); ap.add_argument('--windows', required=True); ap.add_argument('--out', required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
GROUPS = ['PP', 'BB', 'ctrl', 'het']

libs = pd.read_csv(a.libraries, sep='\t', dtype=str)
calls = pd.read_csv(f'{a.export}/individual_call.tsv.gz', sep='\t', index_col=0)
win = pd.read_csv(a.windows, sep='\t')
# divergence bins for the unit summary: identical 3' end, then quartiles of kmer_div > 0
kd = win.set_index('gene_id').kmer_div
pos = kd[kd > 0]
edges = np.unique(np.quantile(pos, [0, .25, .5, .75, 1])) if len(pos) else np.array([0, 1])
dbin = pd.Series('no_pt_window', index=kd.index)
dbin[kd == 0] = 'div0'
if len(pos):
    lab = pd.cut(pos, edges, include_lowest=True, labels=[f'q{i + 1}' for i in range(len(edges) - 1)])
    dbin[pos.index] = lab.astype(str)

sums, unit_rows, summ, missing = None, [], [], []
for lib in libs.itertuples():
    f = f'{a.classified}/{lib.library}.genes.tsv.gz'
    if not os.path.exists(f):
        missing.append(lib.library); continue
    d = pd.read_csv(f, sep='\t')
    summ.append(pd.read_csv(f'{a.classified}/{lib.library}.summary.tsv', sep='\t'))
    if lib.role == 'parent_a':
        d['group'] = 'ctrl'
    else:
        if lib.unit_id not in calls.columns:
            missing.append(lib.library + ' (unit not in export)'); continue
        c = d.gene_id.map(calls[lib.unit_id])
        d['group'] = c.map({2: 'PP', 0: 'BB', 1: 'het'})
        d = d[d.group.notna()]
    num = [x for x in d.columns if x.startswith(('reads_', 'umis_', 'kmers_'))]
    d['n_units'] = 1
    d['n_units_neither'] = (d.umis_neither > 0).astype(int)
    g = d.groupby(['gene_id', 'group'])[num + ['n_units', 'n_units_neither']].sum()
    sums = g if sums is None else sums.add(g, fill_value=0)
    u = d.assign(div_bin=d.gene_id.map(dbin).fillna('not_in_windows')).groupby(['group', 'div_bin'])[
        [x for x in num if x.startswith('umis_')]].sum().reset_index()
    u.insert(0, 'unit_id', lib.unit_id); u.insert(1, 'line', lib.line); u.insert(2, 'role', lib.role)
    unit_rows.append(u)
if missing:
    print(f'WARNING: {len(missing)} libraries skipped: {", ".join(missing[:10])}')
if sums is None:
    raise SystemExit('no classified libraries found')

w = sums.astype(np.int64).unstack('group')
w.columns = [f'{g}_{m}' for m, g in w.columns]
order = [f'{g}_{m}' for g in GROUPS for m in sums.columns if f'{g}_{m}' in w.columns]   # grouped by genotype
w = w[order].fillna(0).astype(np.int64)
keep = ['gene_id', 'chrom', 'strand', 'b73_win_start', 'b73_win_end', 'has_pt_window', 'identity', 'query_coverage',
        'kmer_div', 'n_core_kmers']
out = win[keep].merge(w, left_on='gene_id', right_index=True, how='inner')
out.insert(out.columns.get_loc('kmer_div') + 1, 'div_bin', out.gene_id.map(dbin))
out.to_csv(f'{a.out}/gene_summary.tsv.gz', sep='\t', index=False, compression='gzip', float_format='%.5g')
pd.concat(unit_rows).to_csv(f'{a.out}/unit_summary.tsv', sep='\t', index=False)
pd.concat(summ).to_csv(f'{a.out}/library_summary.tsv', sep='\t', index=False)
tot = {g: (w.get(f'{g}_umis_neither', pd.Series(0)).sum(), w.get(f'{g}_umis_total', pd.Series(0)).sum()) for g in GROUPS}
print(f'gene_summary.tsv.gz: {len(out)} genes. Pooled neither share of UMIs: '
      + '; '.join(f'{g} {100 * n / max(t, 1):.2f}% of {t:,}' for g, (n, t) in tot.items()))
