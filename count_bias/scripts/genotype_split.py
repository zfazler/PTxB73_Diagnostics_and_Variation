"""
genotype_split.py
-----------------
Step 1 of the count-bias check: per gene, compares expression in plants that dkHMM calls PT/PT at that gene with
plants it calls B73/B73, from any UMI count matrix. Each plant's genotype is taken AT THE GENE, so every RIL
contributes to both groups across the genome, and the comparison uses the same libraries on both sides.

  log2fc_PP_BB    mean log2 expression in PT/PT plants - mean in B73/B73 plants. With no counting bias, its median
                  over many genes is about 0 at every level of divergence (cis effects go both ways). A PT-lower
                  counting bias shows as a median that drops as B73-PT divergence rises.
  log2fc_BB_ctrl  B73/B73 RIL plants - the B73 check plants. Both carry the B73 allele, so this stays near 0 at
                  every divergence unless something other than the allele (e.g. trans background) is involved.

Normalization: size factors by median of ratios over genes whose 3' end is identical in B73 and PT HiLo
(kmer_div = 0, from gene_windows.tsv), so a loss of PT reads at divergent genes can't shift the size factors.
--norm total uses all genes instead. Expression = log2((UMIs + 0.5) / size factor).

Input layouts:
  plants_x_genes  ML_export style CSV (plant_id + one column per gene), e.g. plant_counts_raw_UMI.csv.gz.
                  Plants are joined to dkHMM units through plant_metadata.csv (default: the file next to the counts):
                  geno_plant_id when present, otherwise the sample_id with the plate-3 rule from eqtl_01
                  (expression PN3_SID n = genotype PN3_SID 481-n). class == b73 marks the check plants.
  genes_x_units   TSV with gene_id + one column per dkHMM unit_id (merge_counts.py output). units.tsv role
                  parent_a marks the check plants.
  genes_x_samples PTxB73xBRBseq 04_merge_pools.R output (data/processed/Zea_mays_counts.txt): genes x expression
                  sample_id (PN<plate>_SID<n>), all genes and wells, no edgeR needed. Sample IDs go to dkHMM units by
                  the plate-3 rule; units.tsv role parent_a marks the check plants.
  auto (default)  .csv / .csv.gz -> plants_x_genes, .txt -> genes_x_samples, other .tsv -> genes_x_units.

Output: one row per gene: divergence columns, n and mean log2 expression per group (PP, BB, het, ctrl), mean UMIs per
        group, log2fc_PP_BB with its SE and Welch t-test p, log2fc_BB_ctrl with its p.
Run   : python genotype_split.py --counts FILE [--layout auto|plants_x_genes|genes_x_units|genes_x_samples] --export EXPORT_DIR
                                 --windows gene_windows.tsv --out genes.tsv.gz [--metadata plant_metadata.csv]
                                 [--norm div0|total] [--name LABEL]
Date: 2026-12-17
"""
import argparse, os, sys
import numpy as np, pandas as pd
from scipy import stats

ap = argparse.ArgumentParser()
ap.add_argument('--counts', required=True)
ap.add_argument('--layout', choices=['auto', 'plants_x_genes', 'genes_x_units', 'genes_x_samples'], default='auto')
ap.add_argument('--export', required=True, help='dkHMM export dir (individual_call.tsv.gz, units.tsv)')
ap.add_argument('--windows', required=True, help='gene_windows.tsv (kmer_div, identity) from prepare_references.py')
ap.add_argument('--metadata', help='plant_metadata.csv for plants_x_genes (default: next to the counts)')
ap.add_argument('--norm', choices=['div0', 'total'], default='div0')
ap.add_argument('--min-plants', type=int, default=5, help='plants needed in each of PP and BB to test a gene')
ap.add_argument('--name', default='')
ap.add_argument('--out', required=True)
a = ap.parse_args()

calls = pd.read_csv(f'{a.export}/individual_call.tsv.gz', sep='\t', index_col=0)
units = pd.read_csv(f'{a.export}/units.tsv', sep='\t', dtype=str).set_index('unit_id')
if a.layout == 'auto':
    f = a.counts.lower()
    a.layout = ('plants_x_genes' if f.endswith(('.csv', '.csv.gz')) else
                'genes_x_samples' if f.endswith(('.txt', '.txt.gz')) else 'genes_x_units')
    print(f'layout: {a.layout}')


def geno_id(sample_ids):
    """Expression sample_id -> dkHMM unit_id: plate 3 numbers plants in reverse (SID n -> 481 - n), as in eqtl_01."""
    s = pd.Series(sample_ids, index=sample_ids).astype(str)
    n = s.str.extract(r'^PN(\d)_SID(\d+)$')
    sid = n[1].astype(float)
    sid = sid.where(n[0] != '3', 481 - sid)
    out = 'PN' + n[0] + '_SID' + sid.astype('Int64').astype(str)
    return out.where(n[0].notna(), s)


# ---- counts -> genes x units, plus which units are B73 checks ----
if a.layout == 'plants_x_genes':
    c = pd.read_csv(a.counts)
    pid = c.columns[0]
    c = c.set_index(pid)
    md = pd.read_csv(a.metadata or os.path.join(os.path.dirname(a.counts), 'plant_metadata.csv'), dtype=str)
    md = md.set_index('plant_id' if 'plant_id' in md else md.columns[0])
    if 'geno_plant_id' not in md:
        md['geno_plant_id'] = geno_id(md.sample_id.tolist()).values
    md = md.reindex(c.index)
    ctrl_ids = set(md.index[md.get('class', pd.Series(dtype=str)).astype(str).str.lower().eq('b73')])
    unit_of = md.geno_plant_id
    keep = unit_of.notna() & (unit_of.isin(calls.columns) | unit_of.index.isin(ctrl_ids))
    dup = unit_of[keep].duplicated(keep=False)
    if dup.any():
        print(f'note: {dup.sum()} plants share a genotype unit with another plant; each is kept as its own sample')
    c = c[keep.values]
    is_ctrl = pd.Series(c.index.isin(ctrl_ids), index=c.index)
    unit_of = unit_of[keep]
    counts = c.T                                                      # genes x plants
    print(f'{len(c)} plants joined to dkHMM units ({int(is_ctrl.sum())} B73 checks); '
          f'{int((~keep).sum())} plants without a genotype left out')
elif a.layout == 'genes_x_samples':
    counts = pd.read_csv(a.counts, sep='\t', index_col=0)
    unit_of = geno_id(list(counts.columns))
    ok = unit_of.isin(calls.columns) | unit_of.isin(units.index[units.role.eq('parent_a')])
    counts = counts.loc[:, ok.values]
    unit_of = unit_of[ok]
    is_ctrl = pd.Series(units.reindex(unit_of.values).role.eq('parent_a').values, index=counts.columns)
    print(f'{counts.shape[1]} samples joined to dkHMM units ({int(is_ctrl.sum())} B73 checks); '
          f'{int((~ok).sum())} samples without a genotype left out')
else:
    counts = pd.read_csv(a.counts, sep='\t', index_col=0)
    unit_of = pd.Series(counts.columns, index=counts.columns)
    is_ctrl = pd.Series(units.reindex(counts.columns).role.eq('parent_a').values, index=counts.columns)
counts = counts.fillna(0).astype(float)
G, N = counts.shape

# ---- per gene x sample genotype group ----
grp = np.full((G, N), '', dtype=object)
cg = calls.reindex(index=counts.index)
for j, s in enumerate(counts.columns):
    if is_ctrl[s]:
        grp[:, j] = 'ctrl'
    elif unit_of[s] in cg.columns:
        v = cg[unit_of[s]].to_numpy()
        grp[:, j] = np.select([v == 2, v == 0, v == 1], ['PP', 'BB', 'het'], '')

# ---- size factors ----
win = pd.read_csv(a.windows, sep='\t').set_index('gene_id')
kd = win.kmer_div.reindex(counts.index)
X = counts.to_numpy()
ref = (kd.eq(0) if a.norm == 'div0' else pd.Series(True, index=counts.index)).to_numpy() & (X.mean(1) >= 10)
if ref.sum() < 50:
    print(f'WARNING: only {ref.sum()} reference genes for --norm {a.norm}; using all genes with mean >= 10 UMIs')
    ref = X.mean(1) >= 10
L = np.log(X[ref] + 0.5)
sf = np.exp(np.median(L - L.mean(1, keepdims=True), axis=0))
E = np.log2((X + 0.5) / sf)
print(f'size factors from {ref.sum()} genes ({a.norm}): range {sf.min():.2f}-{sf.max():.2f}')

# ---- per gene statistics ----
out = pd.DataFrame(index=counts.index)
out.index.name = 'gene_id'
for col in ['kmer_div', 'identity', 'query_coverage', 'has_pt_window']:
    out[col] = win[col].reindex(counts.index) if col in win else np.nan
mean, var, nn = {}, {}, {}
for gname in ['PP', 'BB', 'het', 'ctrl']:
    m = grp == gname
    n = m.sum(1)
    s1 = np.where(m, E, 0).sum(1)
    s2 = np.where(m, E ** 2, 0).sum(1)
    with np.errstate(invalid='ignore', divide='ignore'):
        mean[gname] = s1 / n
        var[gname] = (s2 - n * mean[gname] ** 2) / (n - 1)
        out[f'{gname}_mean_umis'] = np.where(m, X, 0).sum(1) / n
    nn[gname] = n
    out[f'{gname}_n'] = n
    out[f'{gname}_log2expr'] = mean[gname]


def welch(g1, g2, min_n):
    n1, n2 = nn[g1], nn[g2]
    with np.errstate(invalid='ignore', divide='ignore'):
        v1, v2 = np.maximum(var[g1], 1e-12) / n1, np.maximum(var[g2], 1e-12) / n2
        se = np.sqrt(v1 + v2)
        t = (mean[g1] - mean[g2]) / se
        df = (v1 + v2) ** 2 / (v1 ** 2 / (n1 - 1) + v2 ** 2 / (n2 - 1))
        p = 2 * stats.t.sf(np.abs(t), df)
    ok = (n1 >= min_n) & (n2 >= min_n)
    return np.where(ok, mean[g1] - mean[g2], np.nan), np.where(ok, se, np.nan), np.where(ok, p, np.nan)


out['log2fc_PP_BB'], out['se_PP_BB'], out['p_PP_BB'] = welch('PP', 'BB', a.min_plants)
out['log2fc_BB_ctrl'], _, out['p_BB_ctrl'] = welch('BB', 'ctrl', a.min_plants)
if a.name:
    out.insert(0, 'count_table', a.name)
os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
out.reset_index().to_csv(a.out, sep='\t', index=False, float_format='%.5g')
t = out.log2fc_PP_BB.notna()
print(f'{a.name or a.counts}: {G} genes, {N} samples; {t.sum()} genes tested PP vs BB; '
      f'median log2fc_PP_BB {out.log2fc_PP_BB.median():.3f}; PT-lower share {np.mean(out.log2fc_PP_BB[t] < 0):.3f}')
