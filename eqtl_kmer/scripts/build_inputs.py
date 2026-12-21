"""
build_inputs.py
---------------
Builds the eQTL inputs for one or more count matrices on the SAME plants, with the original pipeline's expression
processing, so the scans differ only in how reads were counted.

Original pipeline (PTxB73xBRBseq 06_export_plant_matrices.R + 08a_eqtl_build_inputs.py), redone in Python because
edgeR is not available in the Hazel env:
  1. Normalization plants: every QC-passed plant in the sample key (plant_metadata_corrected.csv, all classes), here
     restricted to plants present in every matrix so all runs normalize the same samples.
  2. Gene filter: edgeR filterByExpr(design = ~ 0 + class, min.count = 10, min.total.count = 15).
  3. TMM (edgeR calcNormFactors / normLibSizes, default reference sample: upper quartile closest to the mean), then
     log2-CPM with prior.count = 2 (edgeR cpm, log = TRUE).
  4. M5 nuisance removed as limma removeBatchEffect(covariates = session + plate + row + ns(column, 3),
     design = ~ 0 + class): class is kept, nuisance fitted jointly and subtracted.
  5. Scan plants: eqtl_include == 1 (genotyped RILs and NIL/NIL-DHs minus B73 checks, low-UMI and SNP-capture
     mismatch lines), present in every matrix. Rank inverse-normal transform per gene across them.
  6. Genotypes: VCF DS (expected PT dosage) averaged in 1-Mb bins, bins with SD <= 0.05 dropped; kinship = VanRaden
     GRM of the standardized bins; covariates = intercept + session dummies. Identical to 08a.
Plants are matched to count columns by geno_plant_id (dkHMM unit_id) for genes x units matrices and by sample_id for
genes x samples matrices (PTxB73xBRBseq data/processed/Zea_mays_counts.txt). Never by sample_id across the two:
plate 3 sample_ids run in reverse relative to the genotype IDs.

Output per matrix: <out>/<name>/eqtl_inputs.npz (Y, X, K, C, plants, geno_ids, lines, genes, markers: the format
08b_eqtl_scan.py reads), markers.tsv, genes_expr.tsv, gene_filter.tsv (every input gene, mean CPM, kept),
plant_log2CPM_M5_adjusted.tsv.gz (genes x plants, before the rank transform); <out>/plants_used.tsv;
<out>/build_report.txt. With --orig-ml, the matrix named by --check is compared with the original R output.
Run   : python build_inputs.py --meta plant_metadata_corrected.csv --vcf-dir share --out DIR
                               kmer_shared=counts_shared_plus.tsv.gz star_b73=Zea_mays_counts.txt
                               [--orig-ml results/ML_export --check star_b73] [--min-count 10]
Date: 2026-12-21
"""
import argparse, gzip, os
import numpy as np, pandas as pd
from scipy.stats import norm, rankdata

ap = argparse.ArgumentParser()
ap.add_argument('matrices', nargs='+', help='NAME=path; .txt = genes x expression sample_id, else genes x unit_id')
ap.add_argument('--meta', required=True); ap.add_argument('--vcf-dir', required=True)
ap.add_argument('--out', required=True)
ap.add_argument('--min-count', type=float, default=10); ap.add_argument('--min-total-count', type=float, default=15)
ap.add_argument('--orig-ml', default=''); ap.add_argument('--check', default='star_b73')
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
LOG = []


def say(s=''):
    print(s, flush=True); LOG.append(s)


# ---------------------------------------------------------------- edgeR / limma equivalents
def filter_by_expr(x, cls, min_count, min_total, large_n=10, min_prop=0.7):
    lib = x.sum(0)
    n_min = pd.Series(cls).value_counts().min()            # 1 / max(hat) for ~ 0 + class
    if n_min > large_n:
        n_min = large_n + (n_min - large_n) * min_prop
    cutoff = min_count / np.median(lib) * 1e6
    cpm = x / lib * 1e6
    return ((cpm >= cutoff).sum(1) >= n_min - 1e-14) & (x.sum(1) >= min_total - 1e-14)


def tmm_one(obs, ref, n_o, n_r, trim=0.3, sum_trim=0.05):
    with np.errstate(divide='ignore', invalid='ignore'):
        lr = np.log2((obs / n_o) / (ref / n_r))
        ae = (np.log2(obs / n_o) + np.log2(ref / n_r)) / 2
        v = (n_o - obs) / n_o / obs + (n_r - ref) / n_r / ref
    f = np.isfinite(lr) & np.isfinite(ae)
    lr, ae, v = lr[f], ae[f], v[f]
    if len(lr) == 0 or np.max(np.abs(lr)) < 1e-6:
        return 1.0
    n = len(lr)
    lo_l = np.floor(n * trim) + 1; hi_l = n + 1 - lo_l
    lo_s = np.floor(n * sum_trim) + 1; hi_s = n + 1 - lo_s
    rl, ra = rankdata(lr), rankdata(ae)
    k = (rl >= lo_l) & (rl <= hi_l) & (ra >= lo_s) & (ra <= hi_s)
    fac = np.sum(lr[k] / v[k]) / np.sum(1 / v[k])
    return 2 ** (0 if np.isnan(fac) else fac)


def tmm(x):
    lib = x.sum(0)
    x = x[(x > 0).any(1)]
    f75 = np.quantile(x, 0.75, axis=0) / lib
    ref = int(np.argmax(np.sqrt(x).sum(0))) if np.median(f75) < 1e-20 else int(np.argmin(np.abs(f75 - f75.mean())))
    f = np.array([tmm_one(x[:, j], x[:, ref], lib[j], lib[ref]) for j in range(x.shape[1])])
    return f / np.exp(np.mean(np.log(f)))


def log_cpm(x, nf, prior=2.0):
    lib = x.sum(0) * nf
    pc = prior * lib / lib.mean()
    return np.log2((x + pc) / (lib + 2 * pc) * 1e6)


def ns_basis(v, df=3):
    """Natural cubic spline basis with R ns() knots (interior at quantiles, boundary at the range); no intercept.
    Same column space as splines::ns(v, df), which is all removeBatchEffect needs."""
    v = np.asarray(v, float)
    inner = np.quantile(v, np.linspace(0, 1, df + 1)[1:-1])   # df - 1 interior knots
    kn = np.concatenate([[v.min()], inner, [v.max()]])
    K = len(kn)
    d = lambda k: (np.clip(v - kn[k], 0, None) ** 3 - np.clip(v - kn[K - 1], 0, None) ** 3) / (kn[K - 1] - kn[k])
    cols = [v] + [d(k) - d(K - 2) for k in range(K - 2)]
    return np.column_stack(cols)


def remove_batch(y, design, cov):
    """limma removeBatchEffect: fit y ~ design + covariates per gene, subtract the covariate part. y genes x samples."""
    cov = cov - cov.mean(0)                            # limma centers the covariates
    X = np.column_stack([design, cov])
    beta, *_ = np.linalg.lstsq(X, y.T, rcond=None)
    return y - (cov @ beta[design.shape[1]:]).T


def dummies(s):
    return pd.get_dummies(pd.Series(s).astype(str), drop_first=True, dtype=float).to_numpy()


# ---------------------------------------------------------------- sample key and matrices
m = pd.read_csv(a.meta, dtype=str)
need = ['plant_id', 'sample_id', 'geno_plant_id', 'class', 'session', 'plate', 'chamber_row', 'chamber_column',
        'eqtl_include', 'line_corrected']
miss = [c for c in need if c not in m]
if miss:
    raise SystemExit(f'{a.meta} lacks columns {miss}')
assert not m.plant_id.duplicated().any()
say(f'sample key: {len(m)} plants ({m["class"].value_counts().to_dict()}); eqtl_include = 1: {(m.eqtl_include == "1").sum()}')

C = {}
for spec in a.matrices:
    name, path = spec.split('=', 1)
    d = pd.read_csv(path, sep='\t', index_col=0)
    d = d.loc[:, ~d.columns.duplicated()]
    if path.lower().endswith(('.txt', '.txt.gz')):
        key, how = m.set_index('sample_id').plant_id, 'expression sample_id'
    else:
        dup = m.geno_plant_id[m.geno_plant_id.duplicated(keep=False)]
        if len(dup):
            say(f'note: geno_plant_id shared by several plants: {sorted(set(dup))}; each plant gets that unit\'s counts')
        key, how = None, 'geno_plant_id (dkHMM unit_id)'
    if key is not None:
        cols = d.columns[d.columns.isin(key.index)]
        d = d[cols]; d.columns = key.reindex(cols).values
    else:
        g = m[m.geno_plant_id.isin(d.columns)]
        d = pd.DataFrame(d[g.geno_plant_id].to_numpy(), index=d.index, columns=g.plant_id.values)
    d = d.fillna(0)
    C[name] = d
    say(f'{name}: {path}\n  {d.shape[0]} genes; {d.shape[1]} of {len(m)} key plants matched by {how}; '
        f'median UMIs per plant {int(d.sum(axis=0).median()):,}')

norm_plants = [p for p in m.plant_id if all(p in d.columns for d in C.values())]
mm = m.set_index('plant_id').loc[norm_plants].reset_index()
scan = mm[mm.eqtl_include == '1'].reset_index(drop=True)
for name, d in C.items():
    lost = m[(m.eqtl_include == '1') & ~m.plant_id.isin(d.columns)]
    if len(lost):
        say(f'  {name} lacks {len(lost)} eqtl_include plants: {", ".join(lost.geno_plant_id.head(8))}'
            + (' ...' if len(lost) > 8 else ''))
say(f'normalization plants (in every matrix): {len(mm)} ({mm["class"].value_counts().to_dict()})')
say(f'scan plants (eqtl_include = 1, in every matrix): {len(scan)} ({scan.class_corrected.value_counts().to_dict() if "class_corrected" in scan else ""}); '
    f'{scan.line_corrected.nunique()} lines')
mm[['plant_id', 'sample_id', 'geno_plant_id', 'line_corrected', 'class', 'session', 'eqtl_include']].assign(
    scanned=mm.plant_id.isin(scan.plant_id).astype(int)).to_csv(f'{a.out}/plants_used.tsv', sep='\t', index=False)

# ---------------------------------------------------------------- genotypes (shared by every run)
rows, vs = [], None
with gzip.open(f'{a.vcf_dir}/b73_x_pt_rils_nils_dh.vcf.gz', 'rt') as f:
    for l in f:
        if l.startswith('##'):
            continue
        if l.startswith('#'):
            vs = l.rstrip('\n').split('\t')[9:]; continue
        t = l.rstrip('\n').split('\t'); k = t[8].split(':').index('DS')
        rows.append((t[0], int(t[1]), [float(x.split(':')[k]) if x.split(':')[k] != '.' else np.nan for x in t[9:]]))
chrom = np.array([r[0] for r in rows]); pos = np.array([r[1] for r in rows]); D = np.array([r[2] for r in rows])
notin = set(scan.geno_plant_id) - set(vs)
assert not notin, f'scan plants missing from the VCF: {sorted(notin)[:5]}'
bins = pd.Series([f'{c}:{p // 1_000_000}' for c, p in zip(chrom, pos)])
Dg = pd.DataFrame(D[:, [vs.index(u) for u in scan.geno_plant_id]]).groupby(bins.values, sort=False).mean()
mk = pd.DataFrame({'marker': Dg.index}); mk[['chrom', 'bin']] = mk.marker.str.split(':', expand=True)
mk['bin'] = mk.bin.astype(int); mk['pos_mb'] = mk.bin + 0.5
mk['n_genes'] = bins.value_counts().reindex(mk.marker).values
X = Dg.to_numpy().T
X = np.where(np.isnan(X), np.nanmean(X, 0), X)
keep = X.std(0) > 0.05
X, mk = X[:, keep], mk[keep].reset_index(drop=True)
Z = (X - X.mean(0)) / X.std(0); Kmat = Z @ Z.T / Z.shape[1]
S = pd.get_dummies(scan.session, drop_first=True, dtype=float)
Cv = np.column_stack([np.ones(len(scan)), S.to_numpy()])
say(f'genotypes: {X.shape[1]} 1-Mb markers x {X.shape[0]} plants; mean PT dosage {X.mean() / 2:.3f}; '
    f'kinship diag mean {np.diag(Kmat).mean():.2f}; sessions {scan.session.value_counts().to_dict()}')

# ---------------------------------------------------------------- expression per matrix
cls = mm['class'].astype(str).str.lower().to_numpy()
design = pd.get_dummies(pd.Series(cls), dtype=float).to_numpy()
nuis = np.column_stack([dummies(mm.session), dummies(mm.plate), dummies(mm.chamber_row),
                        ns_basis(mm.chamber_column.astype(float), 3)])
si = mm.plant_id.isin(scan.plant_id).to_numpy()
assert (mm.plant_id[si].to_numpy() == scan.plant_id.to_numpy()).all()
ADJ = {}
for name, d in C.items():
    o = f'{a.out}/{name}'; os.makedirs(o, exist_ok=True)
    x = d[mm.plant_id].to_numpy(float)
    kg = filter_by_expr(x, cls, a.min_count, a.min_total_count)
    xk = x[kg]
    nf = tmm(xk)
    lc = log_cpm(xk, nf)
    adj = remove_batch(lc, design, nuis)
    genes = d.index[kg].to_numpy()
    ADJ[name] = pd.DataFrame(adj, index=genes, columns=mm.plant_id)
    pd.DataFrame({'gene_id': d.index, 'mean_cpm': (x / x.sum(0) * 1e6).mean(1), 'total_umis': x.sum(1),
                  'kept': kg.astype(int)}).to_csv(f'{o}/gene_filter.tsv', sep='\t', index=False, float_format='%.4g')
    ADJ[name].round(4).to_csv(f'{o}/plant_log2CPM_M5_adjusted.tsv.gz', sep='\t', compression='gzip')
    Y = adj[:, si].T
    Y = norm.ppf((np.apply_along_axis(rankdata, 0, Y) - 0.5) / Y.shape[0])
    mk.to_csv(f'{o}/markers.tsv', sep='\t', index=False)
    pd.DataFrame({'gene_id': genes}).to_csv(f'{o}/genes_expr.tsv', sep='\t', index=False)
    np.savez_compressed(f'{o}/eqtl_inputs.npz', Y=Y.astype(np.float32), X=X.astype(np.float32), K=Kmat, C=Cv,
                        plants=scan.plant_id.to_numpy(), geno_ids=scan.geno_plant_id.to_numpy(),
                        lines=scan.line_corrected.to_numpy(), genes=genes, markers=mk.marker.to_numpy())
    say(f'{name}: filterByExpr keeps {kg.sum()} of {len(kg)} genes; TMM factors {nf.min():.3f}-{nf.max():.3f}; '
        f'scan matrix {Y.shape[1]} genes x {Y.shape[0]} plants -> {o}/eqtl_inputs.npz')

# ---------------------------------------------------------------- check against the original R output
f = f'{a.orig_ml}/plant_log2CPM_M5_adjusted.csv.gz' if a.orig_ml else ''
if f and os.path.exists(f) and a.check in ADJ:
    e = pd.read_csv(f).set_index('plant_id')
    mine = ADJ[a.check]
    pl = [p for p in mine.columns if p in e.index]
    gs = [g for g in mine.index if g in e.columns]
    A = mine.loc[gs, pl].to_numpy(); B = e.loc[pl, gs].to_numpy().T
    A = A - A.mean(1, keepdims=True); B = B - B.mean(1, keepdims=True)
    r = (A * B).sum(1) / np.sqrt((A ** 2).sum(1) * (B ** 2).sum(1))
    say(f'check vs original R output ({f}): {len(pl)} common plants, genes kept here {len(mine)}, there {e.shape[1]}, '
        f'common {len(gs)}; per-gene r median {np.nanmedian(r):.4f}, 1st percentile {np.nanpercentile(r, 1):.4f}, '
        f'r > 0.99 for {np.mean(r > 0.99):.1%}')
elif a.orig_ml:
    say(f'check vs original R output skipped ({f or a.orig_ml} not found or no matrix named {a.check})')
open(f'{a.out}/build_report.txt', 'w').write('\n'.join(LOG) + '\n')
