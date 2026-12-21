"""
analyze_pt_kmer_check.py
------------------------
Step 5 (runs anywhere: laptop or Hazel): reads gene_summary.tsv.gz (and unit_summary.tsv if present) from
merge_by_genotype.py and answers: does the share of reads that match NEITHER B73 v5 nor PT HiLo rise with B73-PT
divergence in PT/PT plants, beyond what the same genes show in B73/B73 plants?

  neither share       neither UMIs / all UMIs of a gene in a genotype group
  informative share   neither / (neither + pt + b73 + mixed): among UMIs carrying any parent-specific or novel
                      k-mer, the share that is novel. Less diluted by reads over identical sequence.
  excess              PP neither share - BB neither share, per gene (same genes, same libraries)

Divergence bins: div0 = identical 3' end (kmer_div 0), then --nbins quantile bins of kmer_div > 0 (or of
1 - projection identity with --div identity).

Outputs (OUT_DIR): pt_kmer_check_bins.tsv, pt_kmer_check_tests.tsv, pt_kmer_check.png/.pdf, pt_kmer_check_report.txt
Run   : python analyze_pt_kmer_check.py gene_summary.tsv.gz [--units unit_summary.tsv] --out DIR
                                        [--div kmer_div|identity] [--min-umis 20] [--nbins 5] [--boot 1000]
Date: 2026-12-17
"""
import argparse, os
import numpy as np, pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument('summary'); ap.add_argument('--units'); ap.add_argument('--out', required=True)
ap.add_argument('--div', choices=['kmer_div', 'identity'], default='kmer_div')
ap.add_argument('--min-umis', type=int, default=20, help='minimum UMIs in BOTH PP and BB for a gene to enter')
ap.add_argument('--nbins', type=int, default=5); ap.add_argument('--boot', type=int, default=1000)
ap.add_argument('--seed', type=int, default=1)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
rng = np.random.default_rng(a.seed)
COL = {'PP': '#D55E00', 'BB': '#0072B2', 'ctrl': '#7F7F7F'}
NAME = {'PP': 'PT/PT plants', 'BB': 'B73/B73 plants', 'ctrl': 'B73 check plants'}

g = pd.read_csv(a.summary, sep='\t')
g['div'] = g.kmer_div if a.div == 'kmer_div' else 1 - g.identity
for grp in ['PP', 'BB', 'ctrl']:
    for c in ['umis_total', 'umis_neither', 'umis_pt', 'umis_b73', 'umis_mixed', 'umis_shared', 'umis_neither_any']:
        if f'{grp}_{c}' not in g:
            g[f'{grp}_{c}'] = 0
n_all = len(g)
g = g[(g.has_pt_window == 1) & g['div'].notna() & (g.PP_umis_total >= a.min_umis) & (g.BB_umis_total >= a.min_umis)].copy()
if len(g) < 10:
    raise SystemExit(f'only {len(g)} genes pass the filters; lower --min-umis')
pos = g['div'] > 0
lab = pd.Series('div0', index=g.index)
q = pd.qcut(g.loc[pos, 'div'], a.nbins, duplicates='drop')
lab[pos] = [f'Q{i + 1}' for i in q.cat.codes]
g['bin'] = lab
bins = ['div0'] + sorted(lab[pos].unique()) if (~pos).any() else sorted(lab[pos].unique())
rng_txt = {b: (f'{g.loc[g.bin == b, "div"].min():.3f}-{g.loc[g.bin == b, "div"].max():.3f}') for b in bins}


def share(df, grp, num='umis_neither', den='umis_total'):
    d = df[f'{grp}_{den}'].sum()
    return df[f'{grp}_{num}'].sum() / d if d else np.nan


def informative(df, grp):
    inf = sum(df[f'{grp}_umis_{c}'].sum() for c in ['neither', 'pt', 'b73', 'mixed'])
    return df[f'{grp}_umis_neither'].sum() / inf if inf else np.nan


def boot_ci(df, fn):
    n = len(df)
    if n < 3 or a.boot <= 0:
        return np.nan, np.nan
    vals = [fn(df.iloc[rng.integers(0, n, n)]) for _ in range(a.boot)]
    return tuple(np.nanpercentile(vals, [2.5, 97.5]))


rows = []
for b in bins:
    d = g[g.bin == b]
    r = dict(bin=b, div_range=rng_txt[b], n_genes=len(d))
    for grp in ['PP', 'BB', 'ctrl']:
        r[f'{grp}_umis'] = int(d[f'{grp}_umis_total'].sum())
        r[f'{grp}_neither_share'] = share(d, grp)
        r[f'{grp}_neither_lo'], r[f'{grp}_neither_hi'] = boot_ci(d, lambda x, grp=grp: share(x, grp))
        r[f'{grp}_informative_share'] = informative(d, grp)
        r[f'{grp}_gene_median'] = np.nanmedian(d[f'{grp}_umis_neither'] / d[f'{grp}_umis_total'].replace(0, np.nan))
    r['excess_PP_minus_BB'] = r['PP_neither_share'] - r['BB_neither_share']
    r['excess_lo'], r['excess_hi'] = boot_ci(d, lambda x: share(x, 'PP') - share(x, 'BB'))
    for c in ['pt', 'b73', 'mixed', 'shared', 'neither']:
        r[f'PP_comp_{c}'] = d[f'PP_umis_{c}'].sum() / max(d.PP_umis_total.sum(), 1)
    rows.append(r)
B = pd.DataFrame(rows)
B.to_csv(f'{a.out}/pt_kmer_check_bins.tsv', sep='\t', index=False, float_format='%.5g')

# ---- tests ----
g['PP_rate'] = g.PP_umis_neither / g.PP_umis_total
g['BB_rate'] = g.BB_umis_neither / g.BB_umis_total
g['excess'] = g.PP_rate - g.BB_rate
tests = []
for nm, col in [('PP neither share', 'PP_rate'), ('BB neither share', 'BB_rate'), ('excess PP - BB', 'excess')]:
    rho, p = spearmanr(g['div'], g[col])
    tests.append(dict(test=f'Spearman: {nm} vs divergence', n_genes=len(g), estimate=rho, p_value=p))
try:
    import statsmodels.api as sm, statsmodels.formula.api as smf
    long = pd.concat([pd.DataFrame({'gene_id': g.gene_id, 'div': g['div'], 'grp': grp,
                                    'y': g[f'{grp}_umis_neither'] / g[f'{grp}_umis_total'],
                                    'w': g[f'{grp}_umis_total']}) for grp in ['BB', 'PP']])
    long['div_sd'] = (long['div'] - long['div'].mean()) / long['div'].std()
    m = smf.glm('y ~ C(grp, Treatment("BB")) * div_sd', data=long, family=sm.families.Binomial(),
                var_weights=long.w).fit(scale='X2')       # quasi-binomial: dispersion from Pearson chi2
    for term, nm in [('C(grp, Treatment("BB"))[T.PP]', 'GLM (quasi-binomial): PP vs BB at mean divergence, log-odds'),
                     ('div_sd', 'GLM: BB slope per SD divergence, log-odds'),
                     ('C(grp, Treatment("BB"))[T.PP]:div_sd', 'GLM: extra PP slope per SD divergence (the key test)')]:
        tests.append(dict(test=nm, n_genes=len(g), estimate=m.params[term], p_value=m.pvalues[term]))
    tests.append(dict(test='GLM dispersion (Pearson chi2 / df)', n_genes=len(g), estimate=m.scale, p_value=np.nan))
except ImportError:
    tests.append(dict(test='GLM skipped (statsmodels not installed)', n_genes=len(g), estimate=np.nan, p_value=np.nan))
T = pd.DataFrame(tests)
T.to_csv(f'{a.out}/pt_kmer_check_tests.tsv', sep='\t', index=False, float_format='%.4g')

# ---- figure ----
units = pd.read_csv(a.units, sep='\t') if a.units and os.path.exists(a.units) else None
fig, ax = plt.subplots(2, 2, figsize=(11, 8.5))
x = np.arange(len(B))
xt = [f'{b}\n{rng_txt[b]}' for b in B.bin]
A = ax[0, 0]
for grp in ['PP', 'BB', 'ctrl']:
    if B[f'{grp}_umis'].sum() == 0:
        continue
    y = 100 * B[f'{grp}_neither_share']
    lo, hi = 100 * B[f'{grp}_neither_lo'], 100 * B[f'{grp}_neither_hi']
    A.errorbar(x, y, yerr=[y - lo, hi - y], marker='o', color=COL[grp], label=NAME[grp], capsize=3)
A.set_xticks(x, xt, fontsize=8); A.set_ylabel('UMIs matching neither B73 nor PT HiLo (%)')
A.set_title('A. Neither share by divergence bin (95% CI, genes resampled)', loc='left', fontsize=10)
A.legend(frameon=False, fontsize=8); A.set_ylim(bottom=0)
Bx = ax[0, 1]
bottom = np.zeros(len(B))
for c, colr, nm in [('pt', '#E69F00', 'PT-only k-mers'), ('neither', '#D55E00', 'neither'),
                    ('mixed', '#CC79A7', 'B73- and PT-only'), ('b73', '#0072B2', 'B73-only k-mers')]:
    v = 100 * B[f'PP_comp_{c}']
    Bx.bar(x, v, bottom=bottom, color=colr, label=nm, width=0.7); bottom += v
Bx.set_xticks(x, xt, fontsize=8); Bx.set_ylabel('% of UMIs in PT/PT plants')
Bx.set_title('B. Read classes in PT/PT plants (rest: no informative k-mer)', loc='left', fontsize=10)
Bx.legend(frameon=False, fontsize=8)
C = ax[1, 0]
C.scatter(g['div'], 100 * g.excess, s=4, alpha=0.25, color='#555555', linewidths=0)
med = g.groupby('bin').agg(d=('div', 'median'), e=('excess', 'median')).reindex(B.bin)
C.plot(med.d, 100 * med.e, 'o-', color=COL['PP'], label='bin median')
C.axhline(0, color='k', lw=0.6)
lim = np.nanpercentile(100 * g.excess, [1, 99]); C.set_ylim(min(lim[0], -1), max(lim[1], 1))
C.set_xlabel('divergence (' + ('share of B73 3\' window k-mers absent from PT window' if a.div == 'kmer_div'
                               else '1 - projection identity') + ')')
C.set_ylabel('PT/PT minus B73/B73 neither share (%)')
C.set_title('C. Per-gene excess (1st-99th percentile shown)', loc='left', fontsize=10)
C.legend(frameon=False, fontsize=8)
D = ax[1, 1]
if units is not None and len(units):
    up = units[units.group == 'PP'].groupby(['unit_id', 'div_bin'])[['umis_neither', 'umis_total']].sum().reset_index()
    up['rate'] = 100 * up.umis_neither / up.umis_total.replace(0, np.nan)
    ub = [b for b in ['div0', 'q1', 'q2', 'q3', 'q4'] if b in set(up.div_bin)]
    for i, b in enumerate(ub):
        v = up[(up.div_bin == b) & (up.umis_total >= 200)].rate.dropna()
        D.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=8, alpha=0.5, color=COL['PP'], linewidths=0)
        if len(v):
            D.plot([i - 0.25, i + 0.25], [v.median()] * 2, color='k')
    D.set_xticks(range(len(ub)), ub); D.set_xlabel('divergence bin (merge step: div0, quartiles of kmer_div > 0)')
    D.set_ylabel('neither share per plant, PT/PT genes (%)')
    D.set_title('D. Plants (>= 200 UMIs per bin): PT/PT neither share per plant', loc='left', fontsize=10)
else:
    D.axis('off'); D.text(0.5, 0.5, 'unit_summary.tsv not given', ha='center')
for axx in ax.flat:
    axx.spines[['top', 'right']].set_visible(False)
fig.suptitle(f'PT parent vs PT HiLo: {len(g):,} genes with a PT window and >= {a.min_umis} UMIs in PT/PT and '
             f'B73/B73 plants', fontsize=11)
fig.tight_layout()
fig.savefig(f'{a.out}/pt_kmer_check.png', dpi=200); fig.savefig(f'{a.out}/pt_kmer_check.pdf')

# ---- report ----
lo_b, hi_b = B.iloc[0], B.iloc[-1]
key = T[T.test.str.contains('key test')]
lines = [
    'PT parent vs PT HiLo k-mer check',
    f'genes in table {n_all:,}; analysed {len(g):,} (PT window, >= {a.min_umis} UMIs in both PP and BB); '
    f'divergence = {a.div}',
    '',
    'Neither share of UMIs, lowest vs highest divergence bin:',
    f'  PT/PT    {100 * lo_b.PP_neither_share:.2f}% ({lo_b.bin}) -> {100 * hi_b.PP_neither_share:.2f}% ({hi_b.bin})',
    f'  B73/B73  {100 * lo_b.BB_neither_share:.2f}% ({lo_b.bin}) -> {100 * hi_b.BB_neither_share:.2f}% ({hi_b.bin})',
    f'  excess   {100 * lo_b.excess_PP_minus_BB:.2f} -> {100 * hi_b.excess_PP_minus_BB:.2f} percentage points '
    f'(95% CI in top bin {100 * hi_b.excess_lo:.2f} to {100 * hi_b.excess_hi:.2f})',
    '',
    T.to_string(index=False),
    '',
    'How to read it:',
    '  * PT/PT neither share flat and close to B73/B73 in every bin: the RILs\' PT parent matches HiLo at these',
    '    genes; the PT-lower bias is not a wrong PT reference. Look at mapping/counting (genotype-split counts).',
    '  * PT/PT neither share rising with divergence, B73/B73 flat (positive excess slope, key GLM test): the PT',
    '    parent differs from HiLo most where B73 and HiLo differ most. A HiLo-based reference cannot fully fix the',
    '    bias; use allele-agnostic counting or a reference built from the PT parent\'s own reads.',
    '  * Both groups rising together: a shared technical cause (low-complexity 3\' ends, paralog assignment), not',
    '    the PT parent. Panel D: a few plants far above the rest point to residual heterozygosity in the PT parent.',
    '  * Panel B: a large B73-only share in PT/PT plants means genotype calls or gene assignment are off there.',
]
if len(key):
    lines.insert(8, f'  key GLM test (extra PT/PT slope per SD divergence): {key.estimate.iat[0]:.3f} log-odds, '
                    f'p = {key.p_value.iat[0]:.3g}')
open(f'{a.out}/pt_kmer_check_report.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines[:10]))
print(f'wrote {a.out}/pt_kmer_check_bins.tsv, _tests.tsv, .png/.pdf, _report.txt')
