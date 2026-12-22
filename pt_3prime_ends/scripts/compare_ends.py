"""
compare_ends.py
---------------
Step 07b: do different PT 3' ends explain the PT-lower excess that is left after allele-agnostic counting?

  1. End classes (step 05) by divergence bin, against the B73-check null.
  2. Capture ratio of each counting method, per gene: log2(share of molecules it sees in PT/PT plants / share in B73/B73
     plants), from step 06. This is the bias the method must have at that gene, whatever the gene's real expression.
     Genes need >= --min-mol molecules in both groups.
  3. PT-lower share of the cis-eGenes (eQTL rerun, shared k-mers and B73-only) by end class and by capture ratio. If 3'
     ends cause the excess, it sits in genes that lose PT molecules and is gone (50%) where capture is balanced.
  4. Own-genome counts (each allele on its own genome, up to its own 3' ends) against the k-mer counts: the same genotype
     split on the same genes. If the excess is technical, it is smaller here.
  5. Genes that could not be counted before (no PT window or no shared k-mers): what the own-genome counts say.
Caution: 2 and 3 come from the same reads, so counting noise alone ties a gene's capture ratio to its k-mer effect. The
balanced group is the safer reading, and test 4 does not have this problem.

Output: ends_report.txt, pt_3prime_ends.png/.pdf, gene_table.tsv.gz, class_by_bin.tsv, capture_by_bin.tsv,
        ptlower_by_group.tsv, split_by_bin.tsv, uncounted_genes.tsv
Date: 2026-12-22
"""
import argparse, os
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument('--ends', required=True); ap.add_argument('--capture', required=True)
ap.add_argument('--windows', required=True); ap.add_argument('--gene-kmers', required=True)
ap.add_argument('--eqtl', nargs='*', default=[], help='NAME=cis_eqtl.tsv')
ap.add_argument('--split', nargs='+', required=True, help='NAME=genotype_split table; the first is own_genome')
ap.add_argument('--out', required=True)
ap.add_argument('--nbins', type=int, default=5); ap.add_argument('--fdr', type=float, default=.05)
ap.add_argument('--min-mol', type=int, default=100); ap.add_argument('--min-umis', type=float, default=5)
ap.add_argument('--balanced', type=float, default=.1, help='|log2 capture ratio| below this = balanced')
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
LOG = []


def say(s=''):
    print(s, flush=True); LOG.append(s)


def wilson(k, n):
    if n == 0:
        return np.nan, np.nan
    z, p = 1.96, k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n); h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return min(c - h, p), max(c + h, p)


def bh(p):
    p = p.dropna().sort_values(); return (p * len(p) / np.arange(1, len(p) + 1))[::-1].cummin()[::-1].clip(upper=1)


def share(low):
    k, n = int(low.sum()), len(low); lo, hi = wilson(k, n)
    return dict(n=n, pt_lower=k / n if n else np.nan, ci_lo=lo, ci_hi=hi, p=stats.binomtest(k, n).pvalue if n else np.nan)


T = pd.read_csv(a.ends, sep='\t').set_index('gene_id')
w = pd.read_csv(a.windows, sep='\t').set_index('gene_id'); gk = pd.read_csv(a.gene_kmers, sep='\t').set_index('gene_id')
T['kmer_div'] = w.kmer_div.reindex(T.index); T['n_shared_kmers'] = gk.n_shared.reindex(T.index).fillna(0)
T['has_window'] = w.has_pt_window.reindex(T.index).fillna(0)

# ---------------------------------------------------------------- capture ratios
c = pd.read_csv(a.capture, sep='\t').set_index(['gene_id', 'group'])
METH = ['shared', 'b73', 'window']
X = {g: c.xs(g, level='group').reindex(T.index) for g in ('PP', 'BB', 'ctrl') if g in c.index.get_level_values(1)}
for g in X:
    T[f'mol_{g}'] = X[g].total.fillna(0)
for m in METH:
    for x, tag in (('PP', ''), ('ctrl', 'null_')):
        if x not in X:
            continue
        ok = (T[f'mol_{x}'] >= a.min_mol) & (T.mol_BB >= a.min_mol)
        sx, sy = ((X[g][m] + .5) / (X[g].total + 1) for g in (x, 'BB'))
        T[f'{tag}cap_{m}'] = np.where(ok, np.log2(sx / sy), np.nan)
        if tag == '':
            T[f'seen_{m}_PP'], T[f'seen_{m}_BB'] = sx.where(ok), sy.where(ok)
# methods that need shared k-mers / a window have no ratio where they see neither allele
T.loc[T.n_shared_kmers == 0, ['cap_shared', 'null_cap_shared']] = np.nan
T.loc[T.has_window == 0, ['cap_window', 'null_cap_window']] = np.nan
for n in (s.split('=', 1) for s in a.eqtl):
    if os.path.exists(n[1]):
        e = pd.read_csv(n[1], sep='\t').set_index('gene_id').reindex(T.index)
        T[f'eff_{n[0]}'], T[f'egene_{n[0]}'] = e.effect_per_PT_allele, e.q < a.fdr
    else:
        say(f'{n[1]} not found, skipped')
SPL = []
for s in a.split:
    n, f = s.split('=', 1)
    if not os.path.exists(f):
        say(f'{f} not found, skipped'); continue
    d = pd.read_csv(f, sep='\t').set_index('gene_id').reindex(T.index)
    T[f'lfc_{n}'] = d.log2fc_PP_BB; T[f'pval_{n}'] = d.p_PP_BB; T[f'umi_{n}'] = d[['PP_mean_umis', 'BB_mean_umis']].mean(axis=1); SPL.append(n)
OWN = SPL[0]

pos = T.kmer_div[(T.kmer_div > 0) & (T[f'umi_{OWN}'] >= a.min_umis)]
edges = np.unique(np.quantile(pos, np.linspace(0, 1, a.nbins + 1)))
BINS = ['div0'] + [f'Q{i + 1}' for i in range(len(edges) - 1)]
T['bin'] = np.where(T.kmer_div.isna(), 'no_window', np.where(T.kmer_div == 0, 'div0',
                    ['Q%d' % (i + 1) for i in np.clip(np.searchsorted(edges, T.kmer_div.fillna(0), side='left') - 1, 0, len(edges) - 2)]))

# label check
p = {g: X[g].ptonly.sum() / X[g].total.sum() for g in X}
say('Label check, molecules with PT-only k-mers: ' + ', '.join(f'{g} {v:.1%}' for g, v in p.items()))
if p['PP'] < 3 * max(p['BB'], p.get('ctrl', 0)):
    say('WARNING: PT/PT plants do not stand out. Check that barcodes map to the right plants before using anything below.')

# ---------------------------------------------------------------- 1. classes
CL = ['same_end', 'usage_shift', 'new_site', 'novel_sequence']
say("\n1. 3' ends, PT/PT vs B73/B73 (share of called genes; null = B73 checks vs B73/B73 RILs)")
rows = []
for b in BINS + ['no_window', 'all']:
    d = T if b == 'all' else T[T.bin == b]
    r = dict(bin=b)
    for tag in ('', 'null_'):
        k = d[f'{tag}end_class']; k = k[k != 'not_called']; r[f'{tag}n'] = len(k)
        r.update({f'{tag}{x}': (k == x).mean() if len(k) else np.nan for x in CL})
    rows.append(r)
    say(f"  {b:10s} {r['n']:6d} genes; " + ', '.join(f'{x} {r[x]:.1%}' for x in CL) + f";  null not same_end {1 - r['null_same_end']:.1%} ({r['null_n']})")
K = pd.DataFrame(rows); K.to_csv(f'{a.out}/class_by_bin.tsv', sep='\t', index=False, float_format='%.4g')
sh = T.shift_bp[T.end_class.isin(CL[1:])]
say(f'  changed genes: PT end longer {(sh > 0).sum()}, shorter {(sh < 0).sum()}; |shift| median {sh.abs().median():.0f} bp, > 300 bp in {(sh.abs() > 300).sum()}')

# ---------------------------------------------------------------- 2. capture
say(f'\n2. Median log2 capture ratio (PT/PT over B73/B73; genes with >= {a.min_mol} molecules in both)')
rows = []
for m in METH:
    for b in BINS + ['all']:
        d = T[T.bin.isin(BINS)] if b == 'all' else T[T.bin == b]
        x = d[f'cap_{m}'].dropna()
        rows.append(dict(method=m, bin=b, n=len(x), median=x.median(), q25=x.quantile(.25), q75=x.quantile(.75), lost=(x < -a.balanced).mean(),
                         gained=(x > a.balanced).mean(), null_median=d[f'null_cap_{m}'].median() if f'null_cap_{m}' in d else np.nan))
    y = [r for r in rows if r['method'] == m]
    say(f'  {m:7s} ' + '  '.join(f"{r['bin']} {r['median']:+.3f}" for r in y) + f"   lost {y[-1]['lost']:.1%}, gained {y[-1]['gained']:.1%}")
CB = pd.DataFrame(rows); CB.to_csv(f'{a.out}/capture_by_bin.tsv', sep='\t', index=False, float_format='%.4g')

# ---------------------------------------------------------------- 3. PT-lower share by end class and capture
rows = []
for n, m in (('kmer_shared', 'shared'), ('star_b73', 'b73')):
    if f'eff_{n}' not in T:
        continue
    e = T[T[f'egene_{n}'].eq(True)]
    low, cap = e[f'eff_{n}'] < 0, e[f'cap_{m}']
    grp = [('all', 'all', low.notna())] + [('end class', x, e.end_class == x) for x in CL + ['not_called']] + [
        ('capture', 'PT lost', cap < -a.balanced), ('capture', 'balanced', cap.abs() <= a.balanced), ('capture', 'PT gained', cap > a.balanced),
        ('capture', 'unknown', cap.isna()), ('both', 'same end + balanced', (e.end_class == 'same_end') & (cap.abs() <= a.balanced))]
    say(f"\n3. {n} cis-eGenes: PT-lower share")
    for kind, x, s in grp:
        r = dict(run=n, by=kind, group=x, **share(low[s])); rows.append(r)
        say(f"  {kind:9s} {x:20s} {r['n']:6d}  {r['pt_lower']:6.1%}  ({r['ci_lo']:.1%}-{r['ci_hi']:.1%})  p {r['p']:.2g}")
    z = T[[f'cap_{m}', f'eff_{n}']].dropna()
    if len(z) > 10:
        rho, pv = stats.spearmanr(z.iloc[:, 0], z.iloc[:, 1]); say(f'  effect vs capture ratio, all tested genes: rho {rho:+.3f} (p {pv:.2g}, n {len(z)})')
P = pd.DataFrame(rows); P.to_csv(f'{a.out}/ptlower_by_group.tsv', sep='\t', index=False, float_format='%.4g')

# ---------------------------------------------------------------- 4. own-genome counts vs the others, same genes
com = T[T.bin.isin(BINS)]
for n in SPL:
    com = com[com[f'lfc_{n}'].notna()]
com = com[com[[f'umi_{n}' for n in SPL]].min(axis=1) >= a.min_umis]
say(f'\n4. PT/PT vs B73/B73 on the same {len(com)} genes (>= {a.min_umis:g} mean UMIs in every table)')
rows = []
for n in SPL:
    q = bh(com[f'pval_{n}']).reindex(com.index)
    for b in BINS + ['all']:
        s = com.index if b == 'all' else com.index[com.bin == b]
        f = com.loc[s, f'lfc_{n}']; sg = q[s] < a.fdr
        rows.append(dict(table=n, bin=b, n_genes=len(s), median_log2fc=f.median(), **{f'sig_{k}': v for k, v in share(f[sg] < 0).items()}))
    r = rows[-1]; k = com[com.kmer_div > 0]; rho, pv = stats.spearmanr(k.kmer_div, k[f'lfc_{n}']) if len(k) > 2 else (np.nan, np.nan)
    say(f"  {n:14s} median {r['median_log2fc']:+.3f}; PT-lower {r['sig_pt_lower']:.1%} of {r['sig_n']} significant ({r['sig_ci_lo']:.1%}-{r['sig_ci_hi']:.1%}); vs divergence rho {rho:+.3f} (p {pv:.2g})")
B = pd.DataFrame(rows); B.to_csv(f'{a.out}/split_by_bin.tsv', sep='\t', index=False, float_format='%.4g')

# ---------------------------------------------------------------- 5. genes the k-mer counts could not see
u = T[((T.has_window == 0) | (T.n_shared_kmers == 0)) & (T[f'umi_{OWN}'] >= a.min_umis) & T[f'lfc_{OWN}'].notna()].copy()
u['q'] = bh(u[f'pval_{OWN}']).reindex(u.index)
say('\n5. Genes without a PT window or without shared k-mers, own-genome counts')
for name, d in (('no PT window', u[u.has_window == 0]), ('no shared k-mers', u[u.has_window == 1]), ('both groups', u)):
    r = share(d[f'lfc_{OWN}'][d.q < a.fdr] < 0)
    say(f"  {name:17s} {len(d):5d} countable; {r['n']} significant, PT-lower {r['pt_lower']:.1%} ({r['ci_lo']:.1%}-{r['ci_hi']:.1%}); median log2FC {d[f'lfc_{OWN}'].median():+.2f}"
        + (f"; star_b73 median {d.lfc_star_b73.median():+.2f}" if 'star_b73' in SPL else ''))
u.reset_index().to_csv(f'{a.out}/uncounted_genes.tsv', sep='\t', index=False, float_format='%.4g')
T.reset_index().to_csv(f'{a.out}/gene_table.tsv.gz', sep='\t', index=False, float_format='%.5g')
open(f'{a.out}/ends_report.txt', 'w').write('\n'.join(LOG) + '\n')

# ---------------------------------------------------------------- figure
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9, 'axes.labelsize': 9, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8,
                     'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False, 'axes.titlelocation': 'left', 'pdf.fonttype': 42})
NAME = {'own_genome': 'own genome', 'kmer_shared': 'shared k-mers', 'star_b73': 'B73-only STARsolo', 'star_matched': 'B73+PT, matched windows'}
COL = {'own_genome': '#0072B2', 'kmer_shared': '#D55E00', 'star_b73': '#555555', 'star_matched': '#A0A0A0'}
MK = {'own_genome': 'o', 'kmer_shared': 's', 'star_b73': '^', 'star_matched': 'D'}
fig, ax = plt.subplots(2, 3, figsize=(12, 7.4), constrained_layout=True)
A = ax[0, 0]
bn = np.arange(-1525, 1526, 50); mid = (bn[:-1] + bn[1:]) / 2
for col, cls, lab, cc, ls in (('shift_bp', 'end_class', 'PT/PT vs B73/B73', '#0072B2', '-'), ('null_shift_bp', 'null_end_class', 'B73 checks vs B73/B73 (null)', '#777777', '--')):
    x = T[col][T[cls] != 'not_called']
    if len(x):
        h = np.histogram(x[x != 0].clip(-1500, 1500), bn)[0] / len(x) * 100
        A.step(mid, h, where='mid', color=cc, ls=ls, label=f'{lab}: {(x != 0).mean():.1%} of {len(x)}')
A.set_ylim(0, A.get_ylim()[1] * 1.3); A.legend(loc='upper left'); A.set_xlabel("Shift of the main 3' end (bp; positive = longer in PT)"); A.set_ylabel('Genes (%)')
A.set_title("Genes whose main 3' end differs")
A = ax[0, 1]
k = K[K.bin.isin(BINS + ['no_window']) & (K.n > 0)]; bot = np.zeros(len(k)); xs = np.arange(len(k))
for x, cc, ht, lab in (('usage_shift', '#9ECAE1', '', 'other B73 site preferred'), ('new_site', '#3182BD', '//', 'site not used in B73'), ('novel_sequence', '#08306B', '', 'site in unshared sequence')):
    A.bar(xs, 100 * k[x], bottom=bot, color=cc, hatch=ht, edgecolor='white', label=lab); bot += 100 * k[x].to_numpy()
A.plot(xs, 100 * (1 - k.null_same_end), color='k', marker='_', ms=16, ls='', label='null (all classes)')
A.set_xticks(xs, [f"{b.replace('no_window', 'none')}\n{n}" for b, n in zip(k.bin, k.n)]); A.set_ylim(0, max(bot.max(), 1) * 1.45); A.legend(loc='upper left', ncols=2)
A.set_ylabel('Genes (%)'); A.set_xlabel("3' divergence bin (none = no PT window), genes called"); A.set_title("Changed 3' ends by divergence")
A = ax[0, 2]
for i, (m, lab, cc, mk) in enumerate((('shared', 'shared k-mers', COL['kmer_shared'], 's'), ('b73', 'B73 k-mers', COL['star_b73'], '^'), ('window', "padded 3' window", '#009E73', 'D'))):
    d = CB[(CB.method == m) & (CB.bin != 'all')]; x = np.arange(len(d)) + (i - 1) * .15
    A.errorbar(x, d['median'], yerr=[d['median'] - d.q25, d.q75 - d['median']], color=cc, marker=mk, label=lab, capsize=2, lw=1)
A.axhline(0, color='.6', lw=.8, ls='--'); A.set_xticks(range(len(BINS)), BINS); A.set_ylim(top=A.get_ylim()[1] + .45 * np.ptp(A.get_ylim())); A.legend(loc='upper left')
A.set_ylabel('log2 (PT share seen / B73 share seen)'); A.set_xlabel("3' divergence bin"); A.set_title('PT molecules seen (median, IQR)')
A = ax[1, 0]
lab = ['all', 'same_end', 'usage_shift', 'new_site', 'novel_sequence', 'not_called', 'PT lost', 'balanced', 'PT gained', 'same end + balanced']
for i, n in enumerate(('kmer_shared', 'star_b73')):
    if not len(P) or n not in set(P.run):
        continue
    d = P[P.run == n].drop_duplicates('group').set_index('group').reindex(lab); y = np.arange(len(lab)) + (i - .5) * .25
    A.errorbar(100 * d.pt_lower, y, xerr=[100 * (d.pt_lower - d.ci_lo), 100 * (d.ci_hi - d.pt_lower)], ls='', marker=MK[n], color=COL[n], label=NAME[n], capsize=2)
A.axvline(50, color='.6', lw=.8, ls='--'); A.set_yticks(range(len(lab)), [x.replace('_', ' ') for x in lab]); A.set_ylim(len(lab) + 1.6, -.6); A.legend(loc='lower left', ncols=1)
A.set_xlabel('PT-lower share of cis-eGenes (%)'); A.set_title("cis direction by 3' end and capture")
A = ax[1, 1]; xs = np.arange(len(BINS))
for i, n in enumerate(SPL):
    d = B[(B.table == n) & (B.bin != 'all')]; x = xs + (i - (len(SPL) - 1) / 2) * .1
    A.errorbar(x, 100 * d.sig_pt_lower, yerr=[100 * (d.sig_pt_lower - d.sig_ci_lo), 100 * (d.sig_ci_hi - d.sig_pt_lower)], color=COL.get(n, 'k'), marker=MK.get(n, 'o'), label=NAME.get(n, n), capsize=2, lw=1)
    ax[1, 2].plot(x, d.median_log2fc, color=COL.get(n, 'k'), marker=MK.get(n, 'o'), label=NAME.get(n, n), lw=1)
A.axhline(50, color='.6', lw=.8, ls='--'); A.set_xticks(xs, BINS); A.set_ylabel('PT-lower share of significant genes (%)'); A.set_xlabel("3' divergence bin"); A.set_title(f'PT/PT vs B73/B73, same {len(com)} genes'); A.set_ylim(top=A.get_ylim()[1] + .4 * np.ptp(A.get_ylim())); A.legend(loc='upper left')
A = ax[1, 2]; A.axhline(0, color='.6', lw=.8, ls='--'); A.set_xticks(xs, BINS); A.set_ylabel('Median log2 (PT/PT / B73/B73)'); A.set_xlabel("3' divergence bin"); A.set_title('Median difference, same genes')
A.set_ylim(top=A.get_ylim()[1] + .4 * np.ptp(A.get_ylim())); A.legend(loc='upper left')
for l, x in zip('ABCDEF', ax.flat):
    x.text(-.13, 1.03, l, transform=x.transAxes, fontweight='bold', fontsize=11)
fig.savefig(f'{a.out}/pt_3prime_ends.png', dpi=250); fig.savefig(f'{a.out}/pt_3prime_ends.pdf')
