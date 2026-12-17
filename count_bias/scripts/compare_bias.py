"""
compare_bias.py
---------------
Puts the per-gene tables of genotype_split.py side by side and asks, for each count table: does the PT/PT vs
B73/B73 difference fall as B73-PT divergence rises? And does a recount (allele-agnostic, shared k-mers only)
flatten that trend compared with the original counts?

Genes enter when they have a PT window, a divergence value, a tested log2fc_PP_BB and at least --min-umis mean UMIs
in both PT/PT and B73/B73 plants. With --common (the default) only genes that pass in EVERY table are used, so
tables are compared on the same genes. Bins: div0 (identical 3' end) plus --nbins quantile bins of kmer_div > 0,
with the same edges for every table.

Per table and bin (bias_bins.tsv):
  median log2fc_PP_BB with a bootstrap 95% CI over genes, share of genes with PT lower;
  among genes with a genotype effect (BH FDR < --fdr within the table): their number and the share with PT lower,
  with a Wilson 95% CI (the same quantity as the eQTL "PT-lower share", 50% without bias);
  median log2fc_BB_ctrl (B73/B73 RILs vs B73 checks: a control that should stay near 0).
Tests (bias_tests.tsv): Spearman rho of log2fc_PP_BB with divergence (genes with kmer_div > 0); OLS slope of
  log2fc_PP_BB on divergence with a bootstrap CI; and, for each table against the first (the reference), the
  per-gene change in log2fc_PP_BB and its slope on divergence. A recount that removes a counting bias gives a
  positive change that grows with divergence and a slope near 0 for its own log2fc_PP_BB.
Figure (count_bias.png/.pdf): A median log2fc_PP_BB by bin; B PT-lower share among genes with a genotype effect;
  C median change against the reference table; D the B73/B73 vs B73-check control.

Run   : python compare_bias.py NAME=genes.tsv.gz [NAME2=...] --out DIR [--no-common] [--min-umis 5]
                               [--nbins 5] [--fdr 0.05] [--boot 1000]
        The first table is the reference (normally the original B73-only matrix).
Date: 2026-12-17
"""
import argparse, os
import numpy as np, pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument('tables', nargs='+', help='NAME=path to a genotype_split.py output; the first is the reference')
ap.add_argument('--out', required=True)
ap.add_argument('--no-common', action='store_true', help='use every gene that passes in each table on its own')
ap.add_argument('--min-umis', type=float, default=5, help='mean UMIs per plant needed in both PP and BB')
ap.add_argument('--nbins', type=int, default=5)
ap.add_argument('--fdr', type=float, default=0.05)
ap.add_argument('--boot', type=int, default=1000)
ap.add_argument('--seed', type=int, default=1)
ap.add_argument('--copy-min-id', type=float, default=0.90,
                help='projection identity for a gene to count as having a PT copy in the requant (01b/03/06)')
ap.add_argument('--copy-min-cov', type=float, default=0.50, help='projection coverage for the same')
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
rng = np.random.default_rng(a.seed)

T, RAW = {}, {}
for s in a.tables:
    name, path = s.split('=', 1)
    d = pd.read_csv(path, sep='\t').set_index('gene_id')
    ok = (d.has_pt_window == 1) & d.kmer_div.notna() & d.log2fc_PP_BB.notna() \
         & (d.PP_mean_umis >= a.min_umis) & (d.BB_mean_umis >= a.min_umis)
    T[name] = d[ok].copy()
    RAW[name] = d[d.log2fc_PP_BB.notna() & (d.PP_mean_umis >= a.min_umis) & (d.BB_mean_umis >= a.min_umis)].copy()
    print(f'{name}: {len(d)} genes, {ok.sum()} pass the filters')
names = list(T)
ref = names[0]
if not a.no_common:
    common = set.intersection(*(set(d.index) for d in T.values()))
    T = {n: d.loc[sorted(common)] for n, d in T.items()}
    print(f'common genes across {len(names)} tables: {len(common)}')
allg = pd.concat([d.kmer_div for d in T.values()])
allg = allg[~allg.index.duplicated()]
pos = allg[allg > 0]
if len(pos) < a.nbins * 5:
    raise SystemExit(f'only {len(pos)} genes with kmer_div > 0; nothing to bin')
edges = np.unique(np.quantile(pos, np.linspace(0, 1, a.nbins + 1)))
BINS = ['div0'] + [f'Q{i + 1}' for i in range(len(edges) - 1)]


def binlab(kd):
    lab = pd.Series('div0', index=kd.index, dtype=object)
    p = kd > 0
    lab[p] = [f'Q{i + 1}' for i in np.clip(np.searchsorted(edges, kd[p], side='left') - 1, 0, len(edges) - 2)]
    return lab


def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]; out = np.empty_like(q); out[o] = np.minimum(q, 1); return out


def boot_median(x):
    x = np.asarray(x)
    if len(x) < 3:
        return np.nan, np.nan
    b = np.median(x[rng.integers(0, len(x), (a.boot, len(x)))], axis=1)
    return np.quantile(b, [.025, .975])


def wilson(k, n):
    if n == 0:
        return np.nan, np.nan
    z, p = 1.96, k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


def slope(x, y):
    x, y = np.asarray(x), np.asarray(y)
    return np.polyfit(x, y, 1)[0] if len(x) > 2 else np.nan


def boot_slope(x, y):
    x, y = np.asarray(x), np.asarray(y)
    if len(x) < 10:
        return np.nan, np.nan
    s = [slope(x[i], y[i]) for i in rng.integers(0, len(x), (a.boot, len(x)))]
    return np.quantile(s, [.025, .975])


rows, tests = [], []
for n, d in T.items():
    d['bin'] = binlab(d.kmer_div)
    d['q'] = bh(d.p_PP_BB.fillna(1))
    d['sig'] = d.q < a.fdr
    for b in BINS:
        x = d[d.bin == b]
        if not len(x):
            continue
        lo, hi = boot_median(x.log2fc_PP_BB)
        ns, kl = int(x.sig.sum()), int((x.sig & (x.log2fc_PP_BB < 0)).sum())
        wl, wh = wilson(kl, ns)
        rows.append(dict(count_table=n, bin=b, div_min=x.kmer_div.min(), div_max=x.kmer_div.max(), n_genes=len(x),
                         median_log2fc=x.log2fc_PP_BB.median(), ci_lo=lo, ci_hi=hi,
                         share_pt_lower=np.mean(x.log2fc_PP_BB < 0), n_sig=ns,
                         share_pt_lower_sig=kl / ns if ns else np.nan, sig_ci_lo=wl, sig_ci_hi=wh,
                         median_log2fc_BB_ctrl=x.log2fc_BB_ctrl.median()))
    p = d[d.kmer_div > 0]
    rho, pr = spearmanr(p.kmer_div, p.log2fc_PP_BB) if len(p) > 2 else (np.nan, np.nan)
    sl = slope(p.kmer_div, p.log2fc_PP_BB); slo, shi = boot_slope(p.kmer_div, p.log2fc_PP_BB)
    sig = d[d.sig]
    tests.append(dict(count_table=n, test='log2fc_PP_BB vs kmer_div (kmer_div > 0)', n=len(p), spearman_rho=rho,
                      spearman_p=pr, ols_slope=sl, slope_ci_lo=slo, slope_ci_hi=shi,
                      overall_median_log2fc=d.log2fc_PP_BB.median(),
                      overall_share_pt_lower_sig=np.mean(sig.log2fc_PP_BB < 0) if len(sig) else np.nan,
                      n_sig=len(sig)))
    if n != ref:
        j = d.index.intersection(T[ref].index)
        dd = (d.loc[j, 'log2fc_PP_BB'] - T[ref].loc[j, 'log2fc_PP_BB'])
        kd = d.loc[j, 'kmer_div']
        rho, pr = spearmanr(kd[kd > 0], dd[kd > 0]) if (kd > 0).sum() > 2 else (np.nan, np.nan)
        slo, shi = boot_slope(kd[kd > 0], dd[kd > 0])
        tests.append(dict(count_table=n, test=f'change vs {ref} (per gene) vs kmer_div', n=len(j), spearman_rho=rho,
                          spearman_p=pr, ols_slope=slope(kd[kd > 0], dd[kd > 0]), slope_ci_lo=slo, slope_ci_hi=shi,
                          overall_median_log2fc=dd.median()))
        d['change_vs_ref'] = dd
B = pd.DataFrame(rows)
Tt = pd.DataFrame(tests)
B.to_csv(f'{a.out}/bias_bins.tsv', sep='\t', index=False, float_format='%.4g')
Tt.to_csv(f'{a.out}/bias_tests.tsv', sep='\t', index=False, float_format='%.4g')
pd.concat([d.assign(count_table=n) for n, d in T.items()]).reset_index().to_csv(
    f'{a.out}/bias_genes.tsv.gz', sep='\t', index=False, float_format='%.5g')

# ---- figure ----
def err(m, lo, hi):
    m, lo, hi = (np.asarray(v, float) for v in (m, lo, hi))
    return [np.clip(m - lo, 0, None), np.clip(hi - m, 0, None)]


cols = plt.get_cmap('tab10').colors
xs = np.arange(len(BINS))
off = np.linspace(-0.2, 0.2, len(names)) if len(names) > 1 else [0]
fig, ax = plt.subplots(2, 2, figsize=(12, 8.5))
for i, n in enumerate(names):
    b = B[B.count_table == n].set_index('bin').reindex(BINS)
    kw = dict(color=cols[i % 10], marker='o', capsize=3, label=n)
    ax[0, 0].errorbar(xs + off[i], b.median_log2fc, yerr=err(b.median_log2fc, b.ci_lo, b.ci_hi), **kw)
    ax[0, 1].errorbar(xs + off[i], b.share_pt_lower_sig, yerr=err(b.share_pt_lower_sig, b.sig_ci_lo, b.sig_ci_hi), **kw)
    ax[1, 1].plot(xs + off[i], b.median_log2fc_BB_ctrl, color=cols[i % 10], marker='o', label=n)
    if n != ref and 'change_vs_ref' in T[n]:
        d = T[n]
        med = d.groupby('bin').change_vs_ref.median().reindex(BINS)
        ci = np.array([boot_median(d.loc[d.bin == bb, 'change_vs_ref'].dropna()) for bb in BINS])
        ax[1, 0].errorbar(xs + off[i], med, yerr=err(med, ci[:, 0], ci[:, 1]), **kw)
lab = [f'{bb}\n{B[B.bin == bb].div_min.min():.2f}-{B[B.bin == bb].div_max.max():.2f}' if bb != 'div0' else 'div0\n0'
       for bb in BINS]
titles = ['A. PT/PT vs B73/B73: median log2 fold change', 'B. Genes with a genotype effect: share PT-lower',
          f'C. Change in log2 fold change vs {ref}', 'D. Control: B73/B73 RILs vs B73 checks']
ylab = ['median log2(PT/PT / B73/B73)', f'share PT-lower (FDR < {a.fdr})', 'median per-gene change',
        'median log2(B73/B73 / checks)']
for k, axx in enumerate(ax.flat):
    axx.set_xticks(xs); axx.set_xticklabels(lab, fontsize=8)
    axx.axhline(0.5 if k == 1 else 0, color='0.6', lw=0.8, ls='--')
    axx.set_title(titles[k], fontsize=10, loc='left'); axx.set_ylabel(ylab[k])
    axx.set_xlabel('3\' end divergence bin (kmer_div)')
ax[0, 0].legend(fontsize=8, frameon=False)
if len(names) == 1:
    ax[1, 0].text(0.5, 0.5, 'needs a second count table', ha='center', va='center', transform=ax[1, 0].transAxes)
fig.tight_layout()
for ext in ['png', 'pdf']:
    fig.savefig(f'{a.out}/count_bias.{ext}', dpi=150)

# ---- split by whether the requant gave the gene a PT copy ----
# The requant (b73xpt-ril-genotyping requant/01b, 03, 06) made a PT feature only for genes whose 3' window projected
# with identity >= 0.90 and coverage >= 0.50. Genes below that were counted on the B73 model alone. no_pt_window:
# no usable projection at all (not binnable by divergence; summarized over all of them, each table on its own genes).
def copy_class(d):
    has = (d.identity >= a.copy_min_id) & (d.query_coverage >= a.copy_min_cov)
    return pd.Series(np.where(d.has_pt_window != 1, 'no_pt_window', np.where(has, 'pt_copy', 'no_pt_copy')),
                     index=d.index)


CC = ['pt_copy', 'no_pt_copy']
crow = []
for n, d in T.items():
    d['copy'] = copy_class(d)
    for c in CC:
        for b in BINS + ['all']:
            x = d[(d['copy'] == c) & ((d.bin == b) if b != 'all' else True)]
            if not len(x):
                continue
            lo, hi = boot_median(x.log2fc_PP_BB)
            ns, kl = int(x.sig.sum()), int((x.sig & (x.log2fc_PP_BB < 0)).sum())
            crow.append(dict(count_table=n, copy=c, bin=b, n_genes=len(x), median_log2fc=x.log2fc_PP_BB.median(),
                             ci_lo=lo, ci_hi=hi, share_pt_lower=np.mean(x.log2fc_PP_BB < 0), n_sig=ns,
                             share_pt_lower_sig=kl / ns if ns else np.nan))
    r = RAW[n]
    x = r[copy_class(r) == 'no_pt_window']
    if len(x):
        q = bh(r.p_PP_BB.fillna(1)); sigx = pd.Series(q < a.fdr, index=r.index)[x.index]
        lo, hi = boot_median(x.log2fc_PP_BB)
        crow.append(dict(count_table=n, copy='no_pt_window', bin='all', n_genes=len(x),
                         median_log2fc=x.log2fc_PP_BB.median(), ci_lo=lo, ci_hi=hi,
                         share_pt_lower=np.mean(x.log2fc_PP_BB < 0), n_sig=int(sigx.sum()),
                         share_pt_lower_sig=np.mean(x.log2fc_PP_BB[sigx] < 0) if sigx.any() else np.nan))
CB = pd.DataFrame(crow)
CB.to_csv(f'{a.out}/bias_by_copy.tsv', sep='\t', index=False, float_format='%.4g')
fig, ax = plt.subplots(1, 3, figsize=(15, 4.5), gridspec_kw=dict(width_ratios=[3, 3, 1.4]))
for k, c in enumerate(CC):
    for i, n in enumerate(names):
        b = CB[(CB.count_table == n) & (CB['copy'] == c)].set_index('bin').reindex(BINS)
        ax[k].errorbar(xs + off[i], b.median_log2fc, yerr=err(b.median_log2fc, b.ci_lo, b.ci_hi), color=cols[i % 10],
                       marker='o', capsize=3, label=n)
    ng = CB[(CB['copy'] == c) & (CB.bin == 'all')].n_genes.max() if (CB['copy'] == c).any() else 0
    ax[k].set_title(f'{"ABC"[k]}. {"PT copy in requant" if c == "pt_copy" else "No PT copy (identity < %.2f)" % a.copy_min_id}'
                    f' ({0 if pd.isna(ng) else int(ng)} genes)', fontsize=10, loc='left')
    ax[k].set_xticks(xs); ax[k].set_xticklabels(lab, fontsize=8); ax[k].axhline(0, color='0.6', lw=0.8, ls='--')
    ax[k].set_ylabel('median log2(PT/PT / B73/B73)'); ax[k].set_xlabel("3' end divergence bin (kmer_div)")
w = CB[CB['copy'] == 'no_pt_window'].set_index('count_table').reindex(names)
ax[2].errorbar(np.arange(len(names)), w.median_log2fc, yerr=err(w.median_log2fc, w.ci_lo, w.ci_hi), fmt='o',
               color='0.3', capsize=3)
ax[2].set_xticks(np.arange(len(names))); ax[2].set_xticklabels(names, rotation=45, ha='right', fontsize=8)
ax[2].axhline(0, color='0.6', lw=0.8, ls='--')
ax[2].set_title('C. No PT window at all', fontsize=10, loc='left')
ax[0].legend(fontsize=8, frameon=False)
fig.tight_layout()
for ext in ['png', 'pdf']:
    fig.savefig(f'{a.out}/count_bias_by_copy.{ext}', dpi=150)

# ---- report ----
L = [f'count-bias comparison: {", ".join(names)} (reference: {ref}); '
     f'{"common genes" if not a.no_common else "each table on its own genes"}', '']
for n in names:
    t = Tt[(Tt.count_table == n) & Tt.test.str.startswith('log2fc')].iloc[0]
    L.append(f'{n}: {int(t.n)} divergent genes; median log2fc_PP_BB overall {t.overall_median_log2fc:.3f}; '
             f'PT-lower share among {int(t.n_sig)} genes with a genotype effect {t.overall_share_pt_lower_sig:.3f}; '
             f'slope on kmer_div {t.ols_slope:.3f} [{t.slope_ci_lo:.3f}, {t.slope_ci_hi:.3f}], '
             f'Spearman rho {t.spearman_rho:.3f} (p {t.spearman_p:.2g})')
    b = B[B.count_table == n].set_index('bin')
    L.append('   by bin  ' + '  '.join(f'{bb}: {b.median_log2fc[bb]:+.3f} / {b.share_pt_lower_sig[bb]:.2f}'
                                       for bb in BINS if bb in b.index) + '   (median log2fc / PT-lower share of sig.)')
for _, t in Tt[Tt.test.str.startswith('change')].iterrows():
    L.append(f'{t.count_table} - {ref}: median per-gene change {t.overall_median_log2fc:+.3f}; slope on kmer_div '
             f'{t.ols_slope:.3f} [{t.slope_ci_lo:.3f}, {t.slope_ci_hi:.3f}]')
L += ['', f'By PT copy in the requant (identity >= {a.copy_min_id}, coverage >= {a.copy_min_cov}): '
      'median log2fc_PP_BB [n genes] / PT-lower share of sig.']
for n in names:
    c = CB[(CB.count_table == n) & (CB.bin == 'all')].set_index('copy')
    L.append(f'{n}: ' + '  '.join(f'{k} {c.median_log2fc[k]:+.3f} [{int(c.n_genes[k])}] / {c.share_pt_lower_sig[k]:.2f}'
                                  for k in ['pt_copy', 'no_pt_copy', 'no_pt_window'] if k in c.index))
L += ['', 'Reading: with no counting bias, panel A is flat near 0 and panel B near 0.5 in every bin. A bias that a '
      'recount removes shows as a falling line for the reference and a flat line for the recount, with panel C '
      'rising with divergence. Panel D should stay near 0 in every table.']
open(f'{a.out}/count_bias_report.txt', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
