"""
expression_check.py
-------------------
Step 04b of the gene-content catalog. Checks the one-parent genes against expression, and records how every gene is
represented in the count matrices.

A gene absent from one parent should have (almost) no reads in plants that carry only that parent's allele:
  PT_only   in the 26 B73 check plants and in RILs that are B73/B73 at the gene's position
  B73_only  in RILs that are PT/PT at the gene's position
Genotype at a gene = the dkHMM call of the nearest called B73 gene (anchor) on the same chromosome. PT genes are
placed on B73 through the whole-genome alignment (proj_pos from classify_genes.py). Anchor distance is recorded.

Per gene and group (ctrl = B73 checks, BB, PP, het): plants, mean UMIs, mean CPM, share of plants with >= 1 UMI.
Verdict for one-parent genes ("own" = the parent that has the gene):
  not_in_matrix   the gene has no row in its count matrix
  low_expression  mean UMIs in the own group < --min-umis (absence can't be checked)
  pass            mean CPM in each group lacking the gene <= --max-ratio x the own group's mean CPM
  fail            more than that: reads where the gene should be missing (a copy elsewhere, a mis-assembly, or
                  mis-assigned reads). The gene moves to "uncertain", reason expressed_in_absent_parent.

Count matrices (each optional):
  --b73-counts  genes x samples TSV (PTxB73xBRBseq 04_merge_pools.R Zea_mays_counts.txt), samples -> dkHMM units by
                the plate-3 rule; units.tsv role parent_a marks the B73 checks. Used for B73 genes.
  --pt-counts   plants x genes CSV (ML_export plant_counts_raw_UMI.csv.gz) with plant_metadata.csv (default: next to
                it; geno_plant_id, class == b73 for checks). Used for PT genes (the augmented requant counted PT-only
                gene models under their PT ids). A genes x samples .txt also works.
  --kmer-counts allele-agnostic count_bias matrix; only its gene list is used (in_kmer_shared).

Output: catalog.tsv.gz (catalog_draft columns + anchor, expression and representation columns, class_draft, class)
Run   : python expression_check.py --catalog catalog_draft.tsv.gz --export EXPORT_DIR [--b73-counts F] [--pt-counts F]
                                   [--pt-metadata F] [--kmer-counts F] --out catalog.tsv.gz
Date: 2026-12-21
"""
import argparse, gzip, os, re
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('--catalog', required=True)
ap.add_argument('--export', required=True)
ap.add_argument('--b73-counts'); ap.add_argument('--pt-counts'); ap.add_argument('--pt-metadata')
ap.add_argument('--kmer-counts')
ap.add_argument('--min-umis', type=float, default=1.0)
ap.add_argument('--max-ratio', type=float, default=0.10)
ap.add_argument('--out', required=True)
a = ap.parse_args()
GID = re.compile(r'Zm\d{5}[a-z]{2}\d{6}')


def norm_chr(x):
    return re.sub(r'^(chr)?0*(\d+)$', r'chr\2', str(x), flags=re.I).lower()


def gid(x):
    m = GID.search(str(x))
    return m.group(0) if m else str(x)


cat = pd.read_csv(a.catalog, sep='\t', low_memory=False)
calls = pd.read_csv(f'{a.export}/individual_call.tsv.gz', sep='\t', index_col=0)
units = pd.read_csv(f'{a.export}/units.tsv', sep='\t', dtype=str).set_index('unit_id')
eg = pd.read_csv(f'{a.export}/genes.tsv', sep='\t')
eg = eg[eg.gene_id.isin(calls.index)].copy()
pos_col = 'midpoint' if 'midpoint' in eg else ('start' if 'start' in eg else None)
chr_col = 'chrom' if 'chrom' in eg else ('chr' if 'chr' in eg else 'seq')
eg['c'] = eg[chr_col].map(norm_chr)
anc = {c: (d[pos_col].to_numpy(), d.gene_id.to_numpy()) for c, d in eg.sort_values(pos_col).groupby('c')}
print(f'{len(calls)} called genes, {calls.shape[1]} genotype units')

# ---- anchor gene (genotype source) for every catalog gene, on B73 coordinates ----
b73pos = np.where(cat.genome.eq('B73'), (cat.start + cat.end) / 2, cat.proj_pos)
b73chr = np.where(cat.genome.eq('B73'), cat.seq, cat.proj_seq)
anchor, adist = [], []
for c, p, g, G in zip(b73chr, b73pos, cat.gene_id, cat.genome):
    if G == 'B73' and g in calls.index:
        anchor.append(g); adist.append(0); continue
    c = norm_chr(c) if isinstance(c, str) else None
    if c not in anc or pd.isna(p):
        anchor.append(None); adist.append(np.nan); continue
    pp, ids = anc[c]
    j = np.searchsorted(pp, p)
    cand = [k for k in (j - 1, j) if 0 <= k < len(pp)]
    k = min(cand, key=lambda k: abs(pp[k] - p))
    anchor.append(ids[k]); adist.append(abs(pp[k] - p))
cat['geno_anchor'], cat['geno_anchor_dist'] = anchor, adist


def geno_id(sample_ids):
    """Expression sample_id -> dkHMM unit_id: plate 3 numbers plants in reverse (SID n -> 481 - n), as in eqtl_01."""
    s = pd.Series(sample_ids, index=sample_ids).astype(str)
    n = s.str.extract(r'^PN(\d)_SID(\d+)$')
    sid = n[1].astype(float)
    sid = sid.where(n[0] != '3', 481 - sid)
    out = 'PN' + n[0] + '_SID' + sid.astype('Int64').astype(str)
    return out.where(n[0].notna(), s)


def load(path, metadata=None):
    """-> counts (genes x samples, gene ids normalized), unit_of (sample -> unit), is_ctrl (sample -> bool)."""
    if path.lower().endswith(('.csv', '.csv.gz')):
        c = pd.read_csv(path)
        c = c.set_index(c.columns[0])
        md = pd.read_csv(metadata or os.path.join(os.path.dirname(path), 'plant_metadata.csv'), dtype=str)
        md = md.set_index('plant_id' if 'plant_id' in md else md.columns[0])
        if 'geno_plant_id' not in md:
            md['geno_plant_id'] = geno_id(md.sample_id.tolist()).values
        md = md.reindex(c.index)
        ctrl = md.get('class', pd.Series(index=md.index, dtype=str)).astype(str).str.lower().eq('b73')
        unit_of = md.geno_plant_id
        keep = (unit_of.notna() & unit_of.isin(calls.columns)) | ctrl
        counts = c[keep.values].T
        unit_of, is_ctrl = unit_of[keep], ctrl[keep]
    else:
        counts = pd.read_csv(path, sep='\t', index_col=0)
        unit_of = geno_id(list(counts.columns))
        is_ctrl = pd.Series(units.reindex(unit_of.values).role.eq('parent_a').values, index=counts.columns)
        ok = unit_of.isin(calls.columns) | is_ctrl
        counts, unit_of, is_ctrl = counts.loc[:, ok.values], unit_of[ok], is_ctrl[ok.values]
    counts = counts.fillna(0).astype(float)
    counts.index = [gid(x) for x in counts.index]
    counts = counts.groupby(level=0).sum()
    print(f'{os.path.basename(path)}: {counts.shape[0]} genes x {counts.shape[1]} samples '
          f'({int(is_ctrl.sum())} B73 checks)')
    return counts, unit_of, is_ctrl


def group_stats(counts, unit_of, is_ctrl, sub):
    """sub: catalog rows to evaluate (gene_id in counts). Returns DataFrame indexed like sub."""
    X = counts.reindex(sub.gene_id).to_numpy()
    cpm = X / np.maximum(counts.sum(axis=0).to_numpy(), 1) * 1e6
    G = np.full(X.shape, '', dtype=object)
    cols = list(counts.columns)
    ctrl = is_ctrl.reindex(cols).fillna(False).to_numpy()
    ca = calls.reindex(index=sub.geno_anchor)
    for j, s in enumerate(cols):
        if ctrl[j]:
            G[:, j] = 'ctrl'
        elif unit_of[s] in ca.columns:
            v = ca[unit_of[s]].to_numpy()
            G[:, j] = np.select([v == 2, v == 0, v == 1], ['PP', 'BB', 'het'], '')
    out = pd.DataFrame(index=sub.index)
    for g in ['ctrl', 'BB', 'PP', 'het']:
        m = G == g
        n = m.sum(1)
        with np.errstate(invalid='ignore', divide='ignore'):
            out[f'{g}_n'] = n
            out[f'{g}_umis'] = np.where(m, X, 0).sum(1) / n
            out[f'{g}_cpm'] = np.where(m, cpm, 0).sum(1) / n
            out[f'{g}_frac_det'] = np.where(m, X >= 1, 0).sum(1) / n
    return out


cat['in_count_matrix'] = False
for G, path, md in [('B73', a.b73_counts, None), ('PT', a.pt_counts, a.pt_metadata)]:
    if not path or not os.path.exists(path):
        print(f'{G} count matrix not found ({path}); expression check skipped for {G} genes')
        continue
    counts, unit_of, is_ctrl = load(path, md)
    sub = cat[cat.genome.eq(G) & cat.gene_id.isin(counts.index) & cat.geno_anchor.notna()]
    cat.loc[cat.genome.eq(G), 'in_count_matrix'] = cat.loc[cat.genome.eq(G), 'gene_id'].isin(counts.index)
    st = group_stats(counts, unit_of, is_ctrl, sub)
    for c in st:
        cat.loc[st.index, c] = st[c]
    print(f'{G}: expression summarized for {len(sub)} genes')

if a.kmer_counts and os.path.exists(a.kmer_counts):
    with gzip.open(a.kmer_counts, 'rt') if a.kmer_counts.endswith('.gz') else open(a.kmer_counts) as f:
        next(f)
        kg = {gid(line.split('\t', 1)[0]) for line in f}
    cat['in_kmer_shared'] = cat.gene_id.isin(kg) & cat.genome.eq('B73')
else:
    cat['in_kmer_shared'] = np.nan
cat['dkhmm_called'] = cat.gene_id.isin(calls.index)


def verdict(r):
    if not r['class'].endswith('_only'):
        return ''
    if not r.in_count_matrix:
        return 'not_in_matrix'
    own, absent = ('BB', ['PP']) if r.genome == 'B73' else ('PP', ['ctrl', 'BB'])
    if pd.isna(r.get(f'{own}_umis')) or r[f'{own}_umis'] < a.min_umis:
        return 'low_expression'
    oc = r[f'{own}_cpm']
    bad = [g for g in absent if r.get(f'{g}_n', 0) and r[f'{g}_n'] > 0 and r[f'{g}_cpm'] > a.max_ratio * oc]
    return 'fail' if bad else 'pass'


for g in ['ctrl', 'BB', 'PP', 'het']:
    for s in ['n', 'umis', 'cpm', 'frac_det']:
        if f'{g}_{s}' not in cat:
            cat[f'{g}_{s}'] = np.nan
cat['expr_check'] = cat.apply(verdict, axis=1)
cat['class_draft'] = cat['class']
f = cat.expr_check.eq('fail')
cat.loc[f, 'class'] = 'uncertain'
cat.loc[f, 'reason'] = 'expressed_in_absent_parent'
cat.loc[f, 'confidence'] = ''
cat.to_csv(a.out, sep='\t', index=False, float_format='%.4g')
for G in ('B73', 'PT'):
    v = cat.expr_check[cat.genome.eq(G) & cat.class_draft.str.endswith('_only')].value_counts()
    print(f'{G}_only expression check: ' + ', '.join(f'{k} {n}' for k, n in v.items()))
print(f'wrote {a.out}')
