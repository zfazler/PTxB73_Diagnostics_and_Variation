"""
compare_runs.py
---------------
Compares eQTL scans (08b_eqtl_scan.py output folders) run on different count matrices: the B73-only STARsolo counts
(reference) and the allele-agnostic shared k-mer counts, optionally with earlier eQTL outputs as extra runs (e.g. the
B73+PT requant scans). Extra runs are summarized on whichever of the common genes they tested.

Question: does the PT-lower cis bias, which rose with B73-PT 3' divergence in the earlier scans, go away with the
shared k-mer counts, and what happens to the cis-eGenes, trans peaks and hotspots?

Genes. Each run tests the genes that pass its own expression filter. The divergence comparison uses the genes tested
in every run that have a projected PT window (kmer_div known), binned as in count_bias: div0 (identical 3' end) and
--nbins quantile bins of kmer_div > 0. gene_accounting.tsv says why reference genes are missing from the k-mer run:
  no_kmers          no B73 k-mers left in the index (no 3' window, or all k-mers shared with another gene)
  no_pt_window      no projected PT HiLo window, so no shared k-mers by construction
  no_shared_kmers   a PT window, but no 31-mer identical in both alleles
  low_expression    shared k-mers exist but the shared counts fail filterByExpr
  tested            in both runs
Per run and bin (cis_by_bin.tsv): genes, cis-eGenes (FDR from 08b), PT-lower share among cis-eGenes with a Wilson
95% CI and a two-sided binomial test against 50%, median cis effect over all genes and over cis-eGenes.
Tests (cis_tests.tsv): Spearman of the cis effect on kmer_div (kmer_div > 0), Spearman of PT-lower (0/1) on kmer_div
among cis-eGenes, Fisher test of the PT-lower share in the top bin vs div0.
Agreement (cis_genes_compared.tsv.gz, cis_calls_by_bin.tsv): per-gene effects side by side; cis-eGenes in both runs,
only the reference, only the k-mer run, by bin.
Trans (trans_compared.tsv, hotspots_compared.tsv): significant peaks and hotspots per run, on all genes and on the
common genes only.
Output: eqtl_compare.png/.pdf, comparison_report.txt and the tables above in --out.
Run   : python compare_runs.py star_b73=DIR kmer_shared=DIR [other=DIR ...] --windows gene_windows.tsv
                               --gene-info gene_info.tsv --kmer-filter DIR/gene_filter.tsv --out DIR
                               [--ref star_b73] [--new kmer_shared] [--nbins 5] [--fdr 0.05]
Date: 2026-12-21
"""
import argparse, os
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument('runs', nargs='+', help='NAME=dir with cis_eqtl.tsv, trans_eqtl.tsv, hotspots.tsv')
ap.add_argument('--windows', required=True); ap.add_argument('--gene-info', required=True)
ap.add_argument('--kmer-filter', required=True, help='gene_filter.tsv of the k-mer run (build_inputs.py)')
ap.add_argument('--markers', default='', help='markers.tsv of a run (for the genome axis); default: the ref run dir')
ap.add_argument('--ref', default='star_b73'); ap.add_argument('--new', default='kmer_shared')
ap.add_argument('--nbins', type=int, default=5); ap.add_argument('--fdr', type=float, default=0.05)
ap.add_argument('--out', required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
LOG = []


def say(s=''):
    print(s, flush=True); LOG.append(s)


def wilson(k, n):
    if n == 0:
        return np.nan, np.nan
    z, p = 1.96, k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


R = {}
for s in a.runs:
    name, d = s.split('=', 1)
    f = f'{d}/cis_eqtl.tsv'
    if not os.path.exists(f):
        say(f'{name}: {f} not found, skipped'); continue
    cis = pd.read_csv(f, sep='\t').set_index('gene_id')
    cis['cis_egene'] = cis.q < a.fdr
    tr = pd.read_csv(f'{d}/trans_eqtl.tsv', sep='\t') if os.path.exists(f'{d}/trans_eqtl.tsv') else None
    hs = pd.read_csv(f'{d}/hotspots.tsv', sep='\t') if os.path.exists(f'{d}/hotspots.tsv') else None
    R[name] = dict(cis=cis, trans=tr, hot=hs, dir=d)
assert a.ref in R and a.new in R, f'need runs {a.ref} and {a.new}; have {list(R)}'
names = list(R)
w = pd.read_csv(a.windows, sep='\t').set_index('gene_id')
gi = pd.read_csv(a.gene_info, sep='\t').set_index('gene_id')
kf = pd.read_csv(a.kmer_filter, sep='\t').set_index('gene_id')

# ---------------------------------------------------------------- gene accounting (reference genes)
ref_g = R[a.ref]['cis'].index
new_g = set(R[a.new]['cis'].index)


def reason(g):
    if g in new_g:
        return 'tested'
    if g not in gi.index or gi.n_b73.get(g, 0) == 0:
        return 'no_kmers'
    if gi.n_pt.get(g, 0) == 0:
        return 'no_pt_window'
    if gi.n_shared.get(g, 0) == 0:
        return 'no_shared_kmers'
    if g in kf.index and kf.kept.get(g, 0) == 0:
        return 'low_expression'
    return 'other'


acc = pd.DataFrame({'gene_id': ref_g, 'reason': [reason(g) for g in ref_g]}).set_index('gene_id')
acc['ref_cis_egene'] = R[a.ref]['cis'].cis_egene.reindex(acc.index)
acc['ref_pt_lower'] = R[a.ref]['cis'].pt_lower.reindex(acc.index)
acc['ref_effect'] = R[a.ref]['cis'].effect_per_PT_allele.reindex(acc.index)
acc['kmer_div'] = w.kmer_div.reindex(acc.index)
acc['shared_frac'] = gi.shared_frac.reindex(acc.index)
acc.reset_index().to_csv(f'{a.out}/gene_accounting.tsv', sep='\t', index=False, float_format='%.4g')
A = acc.groupby('reason').agg(genes=('ref_effect', 'size'), ref_cis_egenes=('ref_cis_egene', 'sum'),
                              ref_pt_lower_share_of_egenes=('ref_pt_lower', lambda x: np.nan),
                              median_ref_effect=('ref_effect', 'median'))
for r_ in A.index:
    e = acc[(acc.reason == r_) & acc.ref_cis_egene]
    A.loc[r_, 'ref_pt_lower_share_of_egenes'] = e.ref_pt_lower.mean() if len(e) else np.nan
gained = sorted(new_g - set(ref_g))
say(f'cis genes tested: ' + ', '.join(f'{n} {len(R[n]["cis"])}' for n in names))
say(f'{a.ref} genes and why they are or are not in {a.new}:')
for r_, x in A.iterrows():
    say(f'  {r_:16s} {int(x.genes):6d} genes ({x.genes / len(acc):.1%}); {a.ref} cis-eGenes {int(x.ref_cis_egenes)}, '
        f'PT-lower among them {x.ref_pt_lower_share_of_egenes:.1%}, median {a.ref} effect {x.median_ref_effect:+.3f}')
say(f'  genes tested only in {a.new}: {len(gained)}')

# ---------------------------------------------------------------- common genes, divergence bins
common = sorted(set(R[a.ref]['cis'].index) & set(R[a.new]['cis'].index))   # other runs: whichever of these they tested
kd = w.kmer_div.reindex(common)
common = [g for g in common if pd.notna(kd[g])]
kd = kd.reindex(common)
pos = kd[kd > 0]
edges = np.unique(np.quantile(pos, np.linspace(0, 1, a.nbins + 1)))
BINS = ['div0'] + [f'Q{i + 1}' for i in range(len(edges) - 1)]
lab = pd.Series('div0', index=kd.index, dtype=object)
lab[kd > 0] = [f'Q{i + 1}' for i in np.clip(np.searchsorted(edges, kd[kd > 0], side='left') - 1, 0, len(edges) - 2)]
say(f'\ncommon genes (tested in {a.ref} and {a.new}, with a PT window): {len(common)}; bins: ' +
    ', '.join(f'{b} {int((lab == b).sum())}' for b in BINS))

rows, tests = [], []
for n in names:
    c = R[n]['cis'].reindex(common).assign(bin=lab, kmer_div=kd)
    c = c[c.effect_per_PT_allele.notna()]
    c['cis_egene'] = c.cis_egene.astype(bool); c['pt_lower'] = c.pt_lower.astype(bool)
    for b in BINS + ['all']:
        x = c if b == 'all' else c[c.bin == b]
        e = x[x.cis_egene]; k = int(e.pt_lower.sum()); lo, hi = wilson(k, len(e))
        rows.append(dict(run=n, bin=b, div_min=x.kmer_div.min(), div_max=x.kmer_div.max(), n_genes=len(x),
                         n_cis_egenes=len(e), frac_egenes=len(e) / max(len(x), 1),
                         pt_lower_share_egenes=k / len(e) if len(e) else np.nan, ci_lo=lo, ci_hi=hi,
                         binom_p=stats.binomtest(k, len(e)).pvalue if len(e) else np.nan,
                         median_effect_all=x.effect_per_PT_allele.median(),
                         median_effect_egenes=e.effect_per_PT_allele.median() if len(e) else np.nan,
                         share_pt_lower_all=(x.effect_per_PT_allele < 0).mean()))
    p = c[c.kmer_div > 0]
    rho, pr = stats.spearmanr(p.kmer_div, p.effect_per_PT_allele)
    e = c[c.cis_egene & (c.kmer_div > 0)]
    rho2, pr2 = stats.spearmanr(e.kmer_div, e.pt_lower.astype(int)) if len(e) > 2 else (np.nan, np.nan)
    top, d0 = c[(c.bin == BINS[-1]) & c.cis_egene], c[(c.bin == 'div0') & c.cis_egene]
    ft = stats.fisher_exact([[top.pt_lower.sum(), (~top.pt_lower).sum()], [d0.pt_lower.sum(), (~d0.pt_lower).sum()]])
    tests.append(dict(run=n, spearman_effect_vs_div=rho, p_effect_vs_div=pr, n_genes=len(p),
                      spearman_ptlower_vs_div_egenes=rho2, p_ptlower_vs_div=pr2, n_egenes=len(e),
                      ptlower_top_bin=top.pt_lower.mean() if len(top) else np.nan,
                      ptlower_div0=d0.pt_lower.mean() if len(d0) else np.nan, fisher_odds=ft[0], fisher_p=ft[1]))
B = pd.DataFrame(rows); T = pd.DataFrame(tests)
B.to_csv(f'{a.out}/cis_by_bin.tsv', sep='\t', index=False, float_format='%.4g')
T.to_csv(f'{a.out}/cis_tests.tsv', sep='\t', index=False, float_format='%.4g')
say('\ncis on common genes, by divergence bin (PT-lower share of cis-eGenes; 50% expected without bias):')
say(f'  {"run":12s} {"bin":5s} {"genes":>6s} {"eGenes":>7s} {"PT-lower":>9s} {"95% CI":>13s} {"median eff":>10s}')
for r_ in B.itertuples():
    say(f'  {r_.run:12s} {r_.bin:5s} {r_.n_genes:6d} {r_.n_cis_egenes:7d} {r_.pt_lower_share_egenes:9.1%} '
        f'{r_.ci_lo:6.1%}-{r_.ci_hi:5.1%} {r_.median_effect_all:+10.3f}')
say('\ntests (kmer_div > 0 for the Spearman tests):')
for t in T.itertuples():
    say(f'  {t.run:12s} effect vs div rho {t.spearman_effect_vs_div:+.3f} (p {t.p_effect_vs_div:.2g}); '
        f'PT-lower vs div among eGenes rho {t.spearman_ptlower_vs_div_egenes:+.3f} (p {t.p_ptlower_vs_div:.2g}); '
        f'PT-lower top bin {t.ptlower_top_bin:.1%} vs div0 {t.ptlower_div0:.1%} (Fisher p {t.fisher_p:.2g})')

# overall, each run on all its own genes
say('\neach run on all the genes it tested:')
for n in names:
    c = R[n]['cis']; e = c[c.cis_egene]; k = int(e.pt_lower.sum())
    lo, hi = wilson(k, len(e))
    say(f'  {n:12s} {len(c)} genes, {len(e)} cis-eGenes ({len(e) / len(c):.1%}); PT-lower {k / max(len(e), 1):.1%} '
        f'({lo:.1%}-{hi:.1%}), binomial p {stats.binomtest(k, len(e)).pvalue if len(e) else np.nan:.2g}')

# ---------------------------------------------------------------- agreement per gene
G = pd.DataFrame({'kmer_div': kd, 'bin': lab, 'shared_frac': gi.shared_frac.reindex(common)})
for n in names:
    c = R[n]['cis'].reindex(common)
    G[f'effect_{n}'] = c.effect_per_PT_allele; G[f'q_{n}'] = c.q; G[f'egene_{n}'] = c.cis_egene.fillna(False).astype(bool)
G.reset_index().to_csv(f'{a.out}/cis_genes_compared.tsv.gz', sep='\t', index=False, float_format='%.4g',
                       compression='gzip')
er, en = f'egene_{a.ref}', f'egene_{a.new}'
cls = np.select([G[er] & G[en], G[er] & ~G[en], ~G[er] & G[en]], ['both', f'only_{a.ref}', f'only_{a.new}'], 'neither')
CB = pd.crosstab(G.bin, cls).reindex(BINS)
lost = G[G[er] & ~G[en]]
CB['ptlower_share_only_ref'] = lost.groupby('bin')[f'effect_{a.ref}'].apply(lambda x: (x < 0).mean()).reindex(BINS)
gain = G[~G[er] & G[en]]
CB['ptlower_share_only_new'] = gain.groupby('bin')[f'effect_{a.new}'].apply(lambda x: (x < 0).mean()).reindex(BINS)
CB.to_csv(f'{a.out}/cis_calls_by_bin.tsv', sep='\t', float_format='%.4g')
r_all = np.corrcoef(G[f'effect_{a.ref}'], G[f'effect_{a.new}'])[0, 1]
both = G[G[er] | G[en]]
r_eg = np.corrcoef(both[f'effect_{a.ref}'], both[f'effect_{a.new}'])[0, 1]
d = G[f'effect_{a.new}'] - G[f'effect_{a.ref}']
say(f'\nper-gene cis effect, {a.new} vs {a.ref} (common genes): r {r_all:.3f} (all), {r_eg:.3f} (eGene in either); '
    f'median change {d.median():+.3f}; change by bin: ' +
    ', '.join(f'{b} {d[G.bin == b].median():+.3f}' for b in BINS))
say(f'cis-eGene calls: both {int((cls == "both").sum())}, only {a.ref} {len(lost)} '
    f'({(lost[f"effect_{a.ref}"] < 0).mean():.1%} PT-lower), only {a.new} {len(gain)} '
    f'({(gain[f"effect_{a.new}"] < 0).mean():.1%} PT-lower)')
for n in names:
    if n not in (a.ref, a.new):
        r2 = G[f'effect_{n}'].corr(G[f'effect_{a.ref}'])
        say(f'{n} vs {a.ref}: per-gene cis effect r {r2:.3f} on {G[f"effect_{n}"].notna().sum()} common genes')

# ---------------------------------------------------------------- trans and hotspots
trows, hrows = [], []
for n in names:
    tr, hs = R[n]['trans'], R[n]['hot']
    if tr is None:
        continue
    tc = tr[tr.gene_id.isin(common)]
    trows.append(dict(run=n, peaks=len(tr), genes=tr.gene_id.nunique(), distal_same_chrom=int(tr.same_chrom.sum()),
                      pt_up_share=(tr.effect_per_PT_allele > 0).mean(), peaks_common_genes=len(tc),
                      genes_common=tc.gene_id.nunique(),
                      hotspots=int(hs.hotspot.sum()) if hs is not None else np.nan))
    if hs is not None:
        for h in hs[hs.hotspot].itertuples():
            hrows.append(dict(run=n, marker=h.peak_marker, chrom=h.chrom, pos_mb=h.pos_mb, n_trans_genes=h.n_trans_genes,
                              frac_pt_up=h.frac_pt_up))
TR = pd.DataFrame(trows); HS = pd.DataFrame(hrows)
TR.to_csv(f'{a.out}/trans_compared.tsv', sep='\t', index=False, float_format='%.4g')
HS.to_csv(f'{a.out}/hotspots_compared.tsv', sep='\t', index=False, float_format='%.4g')
say('\ntrans (FDR peaks per gene x chromosome):')
for t in TR.itertuples():
    say(f'  {t.run:12s} {t.peaks} peaks in {t.genes} genes ({t.distal_same_chrom} distal same-chromosome), '
        f'{t.pt_up_share:.1%} PT-up; on common genes {t.peaks_common_genes} peaks in {t.genes_common} genes; '
        f'hotspots {t.hotspots}')
if len(HS):
    def near(h, other):
        o = HS[HS.run == other]
        return ((o.chrom == h.chrom) & ((o.pos_mb - h.pos_mb).abs() <= 2)).any()
    for n in names:
        hn = HS[HS.run == n]
        if not len(hn) or n == a.ref:
            continue
        kept = sum(near(h, a.ref) for h in hn.itertuples())
        say(f'  {n}: {kept} of {len(hn)} hotspots within 2 Mb of a {a.ref} hotspot')
    for h in HS.sort_values(['run', 'n_trans_genes'], ascending=[True, False]).groupby('run').head(8).itertuples():
        say(f'    {h.run:12s} {h.marker:10s} {h.n_trans_genes:4d} genes, {h.frac_pt_up:.0%} PT-up')

# ---------------------------------------------------------------- figure
COL = {a.ref: '#7a7a7a', a.new: '#1f6fb4'}
other_cols = ['#d08c2b', '#5aa05a']
for n in names:
    if n not in COL:
        COL[n] = other_cols.pop(0) if other_cols else '#999999'
fig, ax = plt.subplots(2, 3, figsize=(15, 9))
xl = [f'{b}\n{edges[i - 1]:.2f}-{edges[i]:.2f}' if b != 'div0' else 'div0\n0' for i, b in enumerate(BINS)]
xs = np.arange(len(BINS))
off = np.linspace(-0.15, 0.15, len(names))
for i, n in enumerate(names):
    b = B[(B.run == n) & (B.bin != 'all')].set_index('bin').reindex(BINS)
    ax[0, 0].errorbar(xs + off[i], b.pt_lower_share_egenes, yerr=[(b.pt_lower_share_egenes - b.ci_lo).clip(lower=0),
                      (b.ci_hi - b.pt_lower_share_egenes).clip(lower=0)], marker='o', color=COL[n], label=n, capsize=3)
    ax[0, 1].plot(xs + off[i], b.median_effect_all, marker='o', color=COL[n], label=n)
    ax[0, 2].bar(xs + off[i] * 1.6, b.n_cis_egenes, width=0.8 / len(names), color=COL[n], label=n)
ax[0, 0].axhline(0.5, ls='--', c='k', lw=0.8)
ax[0, 0].set(ylabel='PT-lower share of cis-eGenes', title='A. Direction of cis-eGenes by 3\' divergence', ylim=(0, 1))
ax[0, 1].axhline(0, ls='--', c='k', lw=0.8)
ax[0, 1].set(ylabel='median cis effect (SD per PT allele)', title='B. Median cis effect, all common genes')
ax[0, 2].set(ylabel='cis-eGenes (FDR < %.2g)' % a.fdr, title='C. cis-eGenes per bin')
for k in range(3):
    ax[0, k].set_xticks(xs); ax[0, k].set_xticklabels(xl, fontsize=8); ax[0, k].set_xlabel('kmer_div bin')
    ax[0, k].legend(fontsize=8, frameon=False)
cmap = plt.get_cmap('viridis', len(BINS))
for i, b in enumerate(BINS):
    g = G[G.bin == b]
    ax[1, 0].scatter(g[f'effect_{a.ref}'], g[f'effect_{a.new}'], s=3, alpha=0.4, color=cmap(i), label=b)
lim = np.nanpercentile(np.abs(G[[f'effect_{a.ref}', f'effect_{a.new}']].to_numpy()), 99.8)
ax[1, 0].plot([-lim, lim], [-lim, lim], c='k', lw=0.8); ax[1, 0].axhline(0, c='k', lw=0.4); ax[1, 0].axvline(0, c='k', lw=0.4)
ax[1, 0].set(xlim=(-lim, lim), ylim=(-lim, lim), xlabel=f'cis effect, {a.ref}', ylabel=f'cis effect, {a.new}',
             title=f'D. Per-gene cis effect (r = {r_all:.2f})')
ax[1, 0].legend(fontsize=7, markerscale=4, frameon=False, title='bin', title_fontsize=7)
mkf = a.markers or f'{R[a.ref]["dir"]}/markers.tsv'
if os.path.exists(mkf) and len(TR):
    mk = pd.read_csv(mkf, sep='\t')
    chs = [f'chr{i}' for i in range(1, 11)]
    L = mk.groupby('chrom').pos_mb.max().reindex(chs).fillna(0) + 1
    start = pd.Series(np.concatenate([[0], np.cumsum(L.values)[:-1]]), index=chs)
    for i, n in enumerate([a.ref, a.new]):
        tr = R[n]['trans']
        if tr is None:
            continue
        cnt = tr.groupby('peak_marker').size()
        x = mk.chrom.map(start) + mk.pos_mb
        y = cnt.reindex(mk.marker).fillna(0).to_numpy()
        ax[1, 1].plot(x, y if i == 0 else -y, color=COL[n], lw=0.8, label=n)
    for c in chs:
        ax[1, 1].axvline(start[c], c='k', lw=0.3)
    ax[1, 1].set_xticks(start + L / 2); ax[1, 1].set_xticklabels([c[3:] for c in chs])
    ax[1, 1].set(xlabel='chromosome', ylabel=f'trans peaks per marker ({a.ref} up, {a.new} down)',
                 title='E. Trans peaks along the genome')
    ax[1, 1].axhline(0, c='k', lw=0.6); ax[1, 1].legend(fontsize=8, frameon=False)
order = ['tested', 'low_expression', 'no_shared_kmers', 'no_pt_window', 'no_kmers', 'other']
A2 = A.reindex([o for o in order if o in A.index])
ax[1, 2].barh(range(len(A2)), A2.genes, color=['#1f6fb4'] + ['#c9c9c9'] * (len(A2) - 1))
ax[1, 2].barh(range(len(A2)), A2.ref_cis_egenes, color='#333333', height=0.4, label=f'{a.ref} cis-eGenes')
for i, (r_, x) in enumerate(A2.iterrows()):
    ax[1, 2].text(x.genes, i, f' {int(x.genes)}', va='center', fontsize=8)
ax[1, 2].set_yticks(range(len(A2))); ax[1, 2].set_yticklabels(A2.index); ax[1, 2].invert_yaxis()
ax[1, 2].set(xlabel=f'{a.ref} genes', title=f'F. {a.ref} genes in the {a.new} run')
ax[1, 2].legend(fontsize=8, frameon=False, loc='lower right')
fig.tight_layout()
fig.savefig(f'{a.out}/eqtl_compare.png', dpi=200); fig.savefig(f'{a.out}/eqtl_compare.pdf')
open(f'{a.out}/comparison_report.txt', 'w').write('\n'.join(LOG) + '\n')
say(f'\nwrote {a.out}/comparison_report.txt, eqtl_compare.png/.pdf and tables')
