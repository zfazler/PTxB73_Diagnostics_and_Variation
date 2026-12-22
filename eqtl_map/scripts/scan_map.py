"""
scan_map.py
-----------
cis/trans eQTL scan on the B73 x PT genetic map. Same expression matrix, plants, covariates and mixed model as the
physical-position scan (PTxB73xBRBseq 08b_eqtl_scan.py); positions, windows, intervals and hotspots are in cM.

Model (per gene, per position):  y = C b + x g + u + e,   u ~ N(0, s2_g K_loco),  e ~ N(0, s2_e I)
  x      : expected PT dosage (0-2) at positions spaced evenly in cM (genoprob.R, interval mapping between markers)
  K_loco : kinship from the positions on the other chromosomes, so every cM weighs the same
  variance ratio per gene and chromosome by REML on a 41-value grid, then a 1-df F test per position (as in 08b)
  LOD = n/2 log10(1 + F / df)
cis   : positions within --cis-cm of the gene (its midpoint converted to cM). Gene-level p = min p x positions tested;
        BH FDR across genes.
trans : best position per chromosome.
        Other chromosomes: as in 08b.
        Same chromosome: at least --distal-cm from the gene AND r2 < 0.1 with the gene's own position, tested with the
        dosage at the gene's own position as a covariate, so that a strong cis effect seen through the remaining linkage
        is not counted as trans. p_no_cis_cov gives the test without that covariate (the rule used in 08b).
        Gene-level p from a Beta fit to 10,000 null phenotypes; BH FDR across gene x chromosome peaks.
Intervals: 1.5-LOD support interval (out to the first position below the drop, as R/qtl lodint) and 95% Bayes interval,
        in cM, with the physical span they cover (Mb).
Hotspots: number of trans peaks within a sliding --hot-cm window. Called when the count is
        (1) above the Poisson expectation for equal density per cM (Bonferroni over non-overlapping windows), and
        (2) above the 95th percentile of the largest window in permutations that shuffle plants within session, keeping
            every plant's expression profile whole (co-expressed genes stay correlated).
        Overlapping windows are merged to their local maximum.
Writes <out>/: cis_eqtl.tsv (one row per gene), trans_eqtl.tsv, distal_dropped.tsv (same-chromosome peaks that pass the
        08b rule but not the conditional test), hotspots.tsv, hotspot_windows.tsv, summary.txt,
        scan_neglog10p.npy, scan_effect.npy (genes x positions), genes.tsv, positions.tsv
"""
import argparse, os
import numpy as np, pandas as pd
from scipy import stats
from mapcoord import GeneticMap

ap = argparse.ArgumentParser()
for x in ('--inputs', '--geno', '--genes', '--map', '--out'):
    ap.add_argument(x, required=True)
ap.add_argument('--fdr', type=float, default=0.05); ap.add_argument('--cis-cm', type=float, default=2)
ap.add_argument('--distal-cm', type=float, default=20); ap.add_argument('--hot-cm', type=float, default=2)
ap.add_argument('--n-perm', type=int, default=200)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
rng = np.random.default_rng(1)
gm = GeneticMap(a.map)
CH = [f'chr{i}' for i in range(1, 11)]
H2 = np.linspace(0, 0.98, 41)

d = np.load(a.inputs, allow_pickle=True)
Y, C, genes, ids = d['Y'].astype(float), d['C'].astype(float), d['genes'].astype(str), d['geno_ids'].astype(str)
x = pd.read_csv(f'{a.geno}/dosage.tsv.gz', sep='\t', index_col=0)
assert list(x.index.astype(str)) == list(ids), 'dosage.tsv.gz and eqtl_inputs.npz have different plants: rerun step 01'
X = x.to_numpy(float)
pos = pd.read_csv(f'{a.geno}/grid.tsv', sep='\t')
pos['position'] = x.columns; pos['chrom'] = 'chr' + pos.chr.astype(str)
keep = X.std(0) > 0.05
X, pos = X[:, keep], pos[keep].reset_index(drop=True)
step = float(np.median(pos.groupby('chrom').cM.diff().dropna()))
span = [gm.bp_range(c, m - step / 2, m + step / 2) for c, m in zip(pos.chrom, pos.cM)]
pos['mb_lo'] = [s[0] / 1e6 for s in span]; pos['mb_hi'] = [s[1] / 1e6 for s in span]
n, G = Y.shape; M = X.shape[1]; df = n - C.shape[1] - 1
pch, pcm = pos.chrom.to_numpy(), pos.cM.to_numpy()

gt = pd.read_csv(a.genes, sep='\t').set_index('gene_id')
ge = pd.DataFrame({'gene_id': genes})
ge['chrom'] = ge.gene_id.map(gt.chrom); ge['mid_mb'] = ge.gene_id.map(gt.midpoint) / 1e6
ge['masked'] = ge.gene_id.map(gt.reliable).eq(0)
ge.loc[~ge.chrom.isin(CH), ['chrom', 'mid_mb']] = np.nan
ge['cM'] = [float(gm.cm(c, m * 1e6)) if isinstance(c, str) else np.nan for c, m in zip(ge.chrom, ge.mid_mb)]
own = np.full(G, -1)
for ch in CH:
    p_ = np.where(pch == ch)[0]; g_ = np.where(ge.chrom == ch)[0]
    own[g_] = p_[np.abs(pcm[p_][None] - ge.cM.to_numpy()[g_][:, None]).argmin(1)]
print(f'{G} genes x {M} positions ({step:g} cM apart) x {n} plants; {(own < 0).sum()} genes without a position', flush=True)

Z = (X - X.mean(0)) / X.std(0)
R2 = np.corrcoef(X.T) ** 2


def bh(p):
    p = np.asarray(p); o = np.argsort(p); q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]; r = np.empty_like(q); r[o] = np.minimum(q, 1); return r


def reml(s, Yr, Cr):
    best = np.full(Yr.shape[1], -np.inf); arg = np.zeros(Yr.shape[1], int)
    for i, h in enumerate(H2):
        v = h * s + 1 - h; w = 1 / v
        A = (Cr * w[:, None]).T @ Cr
        R = Yr - Cr @ np.linalg.solve(A, (Cr * w[:, None]).T @ Yr)
        ll = -0.5 * ((n - C.shape[1]) * np.log((w[:, None] * R ** 2).sum(0)) + np.log(v).sum() + np.linalg.slogdet(A)[1])
        up = ll > best; best[up] = ll[up]; arg[up] = i
    return arg


def fstat(xy, xx, yy, dof):
    r2 = np.clip(xy ** 2 / (xx * yy), 0, 0.999999)
    return -stats.f.logsf(r2 * dof / (1 - r2), 1, dof) / np.log(10), -n / 2 * np.log10(1 - r2)


NLP = np.zeros((G, M), np.float32); EFF = np.zeros((G, M), np.float32); LOD = np.zeros((G, M), np.float32)
H2G = np.zeros((G, 10), np.float32)
CNL = {}                                               # gene -> (-log10 p, effect, LOD) on its own chromosome given cis
for ci, ch in enumerate(CH):
    k = pch != ch
    s, U = np.linalg.eigh(Z[:, k] @ Z[:, k].T / k.sum()); s = np.clip(s, 0, None)
    Yr, Cr = U.T @ Y, U.T @ C
    cols = np.where(pch == ch)[0]; Xr = U.T @ X[:, cols]
    arg = reml(s, Yr, Cr); H2G[:, ci] = H2[arg]
    for i in np.unique(arg):
        gi = np.where(arg == i)[0]; sw = 1 / np.sqrt(H2[i] * s + 1 - H2[i])[:, None]
        Q, _ = np.linalg.qr(Cr * sw)
        Yp = Yr[:, gi] * sw; Yp -= Q @ (Q.T @ Yp); Xp = Xr * sw; Xp -= Q @ (Q.T @ Xp)
        XX = Xp.T @ Xp; xx = np.diag(XX); yy = (Yp ** 2).sum(0); xy = Xp.T @ Yp
        nl, lod = fstat(xy, xx[:, None], yy[None], df)
        ix = np.ix_(gi, cols); NLP[ix] = nl.T; LOD[ix] = lod.T; EFF[ix] = (xy / xx[:, None]).T
        here = np.where((ge.chrom.to_numpy()[gi] == ch))[0]          # genes on this chromosome: condition on cis
        if len(here):
            o = own[gi[here]] - cols[0]
            xo = XX[:, o]; oo = xx[o][None]; oy = xy[o, here][None]
            cxx = xx[:, None] - xo ** 2 / oo; ok = cxx > 1e-6 * xx[:, None]
            cxx = np.where(ok, cxx, np.inf); cxy = np.where(ok, xy[:, here] - xo * oy / oo, 0); cyy = yy[here][None] - oy ** 2 / oo
            cn, cl = fstat(cxy, cxx, cyy, df - 1); ce = cxy / cxx
            for jj, g in enumerate(gi[here]):
                CNL[g] = (cn[:, jj], ce[:, jj], cl[:, jj])
    print(f'{ch}: {len(cols)} positions; median h2 (LOCO) {np.median(H2[arg]):.2f}', flush=True)
np.save(f'{a.out}/scan_neglog10p.npy', NLP); np.save(f'{a.out}/scan_effect.npy', EFF)


def intervals(lod, cm, ch, k):
    """1.5-LOD and 95% Bayes intervals around index k of one chromosome's LOD curve."""
    below = np.where(lod < lod[k] - 1.5)[0]
    l, r = below[below < k], below[below > k]
    lo, hi = cm[l[-1]] if len(l) else cm[0], cm[r[0]] if len(r) else cm[-1]
    w = 10 ** (lod - lod.max()); o = np.argsort(-w); nb = np.searchsorted(np.cumsum(w[o]) / w.sum(), 0.95) + 1
    s = o[:nb]; b0, b1 = min(cm[s].min(), cm[k]), max(cm[s].max(), cm[k])
    p0, p1 = gm.bp_range(ch, lo, hi)
    return lo, hi, p0 / 1e6, p1 / 1e6, b0, b1


ICOL = ['ci_lo_cM', 'ci_hi_cM', 'ci_lo_mb', 'ci_hi_mb', 'bayes_lo_cM', 'bayes_hi_cM']
chcols = {ch: np.where(pch == ch)[0] for ch in CH}

# ---------------------------------------------------------------- cis
rows = []
for j, g in enumerate(ge.itertuples()):
    if own[j] < 0:
        continue
    cc = chcols[g.chrom]; c = cc[np.abs(pcm[cc] - g.cM) <= a.cis_cm]
    if not len(c):
        c = own[j:j + 1]
    k = c[np.argmax(NLP[j, c])]
    # interval of the local peak: the strongest position of the whole chromosome may be another QTL
    rows.append((g.gene_id, g.chrom, g.mid_mb, g.cM, g.masked, len(c), pos.position[k], pcm[k], NLP[j, k], LOD[j, k],
                 EFF[j, k], H2G[j, CH.index(g.chrom)]) + intervals(LOD[j, cc], pcm[cc], g.chrom, k - cc[0])[:4])
cis = pd.DataFrame(rows, columns=['gene_id', 'chrom', 'gene_mb', 'gene_cM', 'masked_gene', 'n_cis_positions', 'top_position',
                                  'top_cM', 'neglog10p', 'lod', 'effect_per_PT_allele', 'h2'] + ICOL[:4])
cis['p_gene'] = np.minimum(10 ** -cis.neglog10p.astype(float) * cis.n_cis_positions, 1)
cis['q'] = bh(cis.p_gene); cis['cis_egene'] = cis.q < a.fdr; cis['pt_lower'] = cis.effect_per_PT_allele < 0
cis.sort_values('q').to_csv(f'{a.out}/cis_eqtl.tsv', sep='\t', index=False, float_format='%.5g')

# ---------------------------------------------------------------- trans
Q, _ = np.linalg.qr(C); X0 = X - Q @ (Q.T @ X); xx0 = (X0 ** 2).sum(0); Xs = X0 / np.sqrt(xx0)
mins = []
for _ in range(10):
    E = rng.standard_normal((n, 1000)); E -= Q @ (Q.T @ E)
    r2 = np.clip((Xs.T @ E) ** 2 / (E ** 2).sum(0), 0, 0.999999).max(0)
    mins.append(stats.f.sf(r2 * df / (1 - r2), 1, df))
ba, bb, _, _ = stats.beta.fit(np.clip(np.concatenate(mins), 1e-300, 1), floc=0, fscale=1)
thr05 = -np.log10(stats.beta.ppf(0.05, ba, bb))
print(f'genome-wide null: Beta({ba:.3f}, {bb:.1f}); 5% genome-wide per gene: -log10 p {thr05:.2f}', flush=True)

rows = []
for j, g in enumerate(ge.itertuples()):
    for ch in CH:
        c = chcols[ch]
        if own[j] >= 0 and g.chrom == ch:
            c0 = c[0]; ok = c[(np.abs(pcm[c] - g.cM) >= a.distal_cm) & (R2[own[j], c] < 0.1)]
            if not len(ok):
                continue
            cn, ce, cl = CNL[j]
            k = ok[np.argmax(cn[ok - c0])]; ku = ok[np.argmax(NLP[j, ok])]
            rows.append((j, ch, k, cn[k - c0], ce[k - c0], cl[k - c0], True, NLP[j, ku], ku))
        else:
            k = c[np.argmax(NLP[j, c])]
            rows.append((j, ch, k, NLP[j, k], EFF[j, k], LOD[j, k], False, NLP[j, k], k))
t = pd.DataFrame(rows, columns=['j', 'peak_chrom', 'k', 'neglog10p', 'effect_per_PT_allele', 'lod', 'same_chrom', 'nlp_no_cis_cov', 'ku'])
beta_p = lambda nl: stats.beta.cdf(10.0 ** -nl.astype(float), ba, bb)
t['p_gene'] = beta_p(t.neglog10p); t['q'] = bh(t.p_gene)
t['q_no_cis_cov'] = bh(beta_p(t.nlp_no_cis_cov))
t['gene_id'] = genes[t.j]
for c_, s_ in (('gene_chrom', 'chrom'), ('gene_mb', 'mid_mb'), ('gene_cM', 'cM')):
    t[c_] = ge[s_].to_numpy()[t.j]
t['peak_position'] = pos.position.to_numpy()[t.k]; t['peak_cM'] = pcm[t.k]
t['peak_mb_lo'] = pos.mb_lo.to_numpy()[t.k]; t['peak_mb_hi'] = pos.mb_hi.to_numpy()[t.k]
tr = t[t.q < a.fdr].sort_values('q').reset_index(drop=True)
iv = []
for r in tr.itertuples():
    cc = chcols[r.peak_chrom]; lod = CNL[r.j][2] if r.same_chrom else LOD[r.j, cc]
    iv.append(intervals(lod, pcm[cc], r.peak_chrom, r.k - cc[0]))
tr[ICOL] = pd.DataFrame(iv, columns=ICOL, index=tr.index)
out = ['gene_id', 'gene_chrom', 'gene_mb', 'gene_cM', 'peak_chrom', 'peak_position', 'peak_cM', 'peak_mb_lo', 'peak_mb_hi',
       'neglog10p', 'lod', 'effect_per_PT_allele', 'p_gene', 'q', 'same_chrom'] + ICOL
tr[out].to_csv(f'{a.out}/trans_eqtl.tsv', sep='\t', index=False, float_format='%.5g')
drop = t[t.same_chrom & (t.q_no_cis_cov < a.fdr) & (t.q >= a.fdr)].copy()
drop['peak_cM_no_cis_cov'] = pcm[drop.ku]
drop[['gene_id', 'gene_chrom', 'gene_mb', 'gene_cM', 'peak_cM_no_cis_cov', 'nlp_no_cis_cov', 'q_no_cis_cov', 'neglog10p', 'q']].to_csv(
    f'{a.out}/distal_dropped.tsv', sep='\t', index=False, float_format='%.5g')

# ---------------------------------------------------------------- hotspots
half = a.hot_cm / 2 + 1e-6
W = (pch[:, None] == pch[None]) & (np.abs(pcm[:, None] - pcm[None]) <= half)      # window centre x position
cnt = W @ np.bincount(tr.k, minlength=M)
lam = len(tr) * W.sum(1) / M                              # equal density per cM; windows at chromosome ends are smaller
pois = stats.poisson.sf(cnt - 1, lam)
n_win = M / W.sum(1).max()
# permutation: peaks reaching the same per-gene threshold as the FDR-significant ones
cut = tr.neglog10p.min() if len(tr) else np.inf
f_ = stats.f.isf(10.0 ** -float(cut), 1, df) if len(tr) else np.inf; r2cut = f_ / (f_ + df)
sess = pd.factorize(pd.Series([tuple(r) for r in C]))[0]
Yc = Y - Q @ (Q.T @ Y); Yc /= np.sqrt((Yc ** 2).sum(0)); Yc = Yc.astype(np.float32); Xf = Xs.astype(np.float32)
mx, npk = [], []
for _ in range(a.n_perm if len(tr) else 0):
    pm = np.arange(n)
    for s in np.unique(sess):
        i = np.where(sess == s)[0]; pm[i] = rng.permutation(i)
    r2 = (Xf.T @ Yc[pm]) ** 2; c = np.zeros(M)
    for ch in CH:
        cc = chcols[ch]; b = r2[cc].argmax(0); hit = r2[cc][b, np.arange(G)] >= r2cut
        c += np.bincount(cc[b[hit]], minlength=M)
    mx.append((W @ c).max()); npk.append(c.sum())
pthr = float(np.quantile(mx, 0.95)) if mx else np.nan
pos_h = pos[['chrom', 'position', 'cM', 'mb_lo', 'mb_hi']].assign(n_trans=cnt.astype(int), expected=lam, poisson_p=pois)
pos_h['hotspot_window'] = (pois < 0.05 / n_win) & ((cnt > pthr) if mx else False)
pos_h.to_csv(f'{a.out}/hotspot_windows.tsv', sep='\t', index=False, float_format='%.5g')
hs, left = [], pos_h[pos_h.hotspot_window].sort_values(['n_trans', 'poisson_p'], ascending=[False, True])
used = np.zeros(M, bool)
for r in left.itertuples():
    if used[W[r.Index]].any():
        continue
    used |= W[r.Index]
    m_ = tr[W[r.Index][tr.k]]
    lo, hi = gm.bp_range(r.chrom, r.cM - a.hot_cm / 2, r.cM + a.hot_cm / 2)
    hs.append((r.chrom, r.cM, lo / 1e6, hi / 1e6, (hi - lo) / 1e6, len(m_), r.expected, r.poisson_p, (m_.effect_per_PT_allele > 0).mean(),
               m_.same_chrom.sum(), (m_.ci_hi_cM - m_.ci_lo_cM).median(), (m_.ci_hi_mb - m_.ci_lo_mb).median(),
               ','.join(m_.gene_id)))
HC = ['chrom', 'cM', 'window_mb_lo', 'window_mb_hi', 'window_mb_width', 'n_trans_genes', 'expected', 'poisson_p', 'frac_pt_up',
      'n_same_chrom', 'median_ci_cM', 'median_ci_mb', 'genes']
hs = pd.DataFrame(hs, columns=HC)
hs.to_csv(f'{a.out}/hotspots.tsv', sep='\t', index=False, float_format='%.4g')
ge.to_csv(f'{a.out}/genes.tsv', sep='\t', index=False, float_format='%.5g'); pos.to_csv(f'{a.out}/positions.tsv', sep='\t', index=False, float_format='%.5g')

ce = cis[cis.cis_egene]
L = [f'plants {n}, genes {G}, positions {M} every {step:g} cM; FDR {a.fdr}; cis within {a.cis_cm:g} cM; '
     f'same-chromosome trans at least {a.distal_cm:g} cM away, r2 < 0.1, tested given the cis genotype',
     f'cis: {len(cis)} genes tested; {len(ce)} cis-eGenes ({len(ce) / len(cis):.1%}); PT-lower {ce.pt_lower.mean():.1%}; '
     f'median 1.5-LOD interval {(ce.ci_hi_cM - ce.ci_lo_cM).median():.1f} cM = {(ce.ci_hi_mb - ce.ci_lo_mb).median():.1f} Mb',
     f'trans: {len(tr)} gene x chromosome peaks in {tr.gene_id.nunique()} genes ({int(tr.same_chrom.sum())} same-chromosome); '
     f'per-gene 5% genome-wide threshold -log10 p {thr05:.2f}',
     f'  same-chromosome peaks lost when the cis genotype is a covariate: {len(drop)}']
if len(tr):
    L.append(f'  median 1.5-LOD interval {(tr.ci_hi_cM - tr.ci_lo_cM).median():.1f} cM = {(tr.ci_hi_mb - tr.ci_lo_mb).median():.1f} Mb')
    L.append(f'hotspots ({a.hot_cm:g}-cM windows, {lam.max():.2f} peaks expected; permutation 95% limit '
             f'{pthr:.0f} genes, median {np.median(npk) if npk else 0:.0f} peaks per permutation): {len(hs)}')
    L += [f'  {r.chrom} {r.cM:.1f} cM ({r.window_mb_lo:.1f}-{r.window_mb_hi:.1f} Mb): {r.n_trans_genes} genes, '
          f'{r.frac_pt_up:.0%} PT-up; median interval {r.median_ci_cM:.1f} cM / {r.median_ci_mb:.1f} Mb' for r in hs.head(20).itertuples()]
open(f'{a.out}/summary.txt', 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))
