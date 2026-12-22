"""
summarize_catalog.py
--------------------
Step 04c of the gene-content catalog: summary tables, figures and a short text report.

  class_summary.tsv      genes per genome x class x reason/confidence
  representation.tsv     per genome x class: genes in the count matrix, in the shared k-mer matrix, called by dkHMM,
                         expressed (mean >= 1 UMI in the own group)
  one_parent_genes.tsv   the B73_only and PT_only genes with position, interval, pan-gene and expression columns
  gene_catalog.png/.pdf  A classes per genome; B uncertain reasons; C one-parent genes along the B73 chromosomes;
                         D expression check of one-parent genes (own vs absent group); E coverage x identity of the
                         syntenic hit for B73 genes
  synteny_dotplot.png/.pdf  synteny anchor gene pairs per chromosome (B73 vs PT position), inverted runs in red
  gene_catalog_report.txt

Run   : python summarize_catalog.py --catalog catalog.tsv.gz --blocks wga_blocks.tsv --anchors synteny_anchors.tsv
                                    --inversions inversions.tsv
                                    --out DIR
Date: 2026-12-21
"""
import argparse, os, re
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument('--catalog', required=True)
ap.add_argument('--blocks', required=True)
ap.add_argument('--inversions', required=True)
ap.add_argument('--anchors', required=True)
ap.add_argument('--out', required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
cat = pd.read_csv(a.catalog, sep='\t', low_memory=False)
blk = pd.read_csv(a.blocks, sep='\t', dtype={'b73_seq': str, 'pt_seq': str})
inv = pd.read_csv(a.inversions, sep='\t', dtype={'b73_seq': str, 'pt_seq': str})
anc = pd.read_csv(a.anchors, sep='\t', dtype={'b73_seq': str, 'pt_seq': str})
CLASSES = ['shared', 'B73_only', 'PT_only', 'uncertain']
COL = {'shared': '#4C72B0', 'B73_only': '#DD8452', 'PT_only': '#55A868', 'uncertain': '#8C8C8C'}


def chrnum(x):
    m = re.search(r'(\d+)$', str(x))
    return int(m.group(1)) if m else 99


# ---------------------------------------------------------------- tables
cat['reason'] = cat.reason.fillna('')
cat['confidence'] = cat.confidence.fillna('')
summ = (cat.groupby(['genome', 'class', 'reason', 'confidence']).size().rename('genes').reset_index())
summ.to_csv(f'{a.out}/class_summary.tsv', sep='\t', index=False)
own = np.where(cat.genome.eq('B73'), cat.BB_umis, cat.PP_umis)
cat['expressed'] = pd.Series(own, index=cat.index).fillna(0) >= 1
rep = cat.groupby(['genome', 'class']).agg(genes=('gene_id', 'size'), in_count_matrix=('in_count_matrix', 'sum'),
                                           in_kmer_shared=('in_kmer_shared', lambda s: s.fillna(False).sum()),
                                           dkhmm_called=('dkhmm_called', 'sum'), expressed=('expressed', 'sum'))
rep.reset_index().to_csv(f'{a.out}/representation.tsv', sep='\t', index=False)
one = cat[cat['class'].str.endswith('_only')]
keep = ['genome', 'gene_id', 'class', 'confidence', 'seq', 'start', 'end', 'strand', 'seq_len', 'biotype', 'proj_seq',
        'proj_pos', 'int_seq', 'int_s', 'int_e', 'int_len', 'max_qcov', 'pangene', 'pan_n_annot', 'geno_anchor',
        'geno_anchor_dist', 'ctrl_n', 'ctrl_umis', 'BB_n', 'BB_umis', 'PP_n', 'PP_umis', 'expr_check']
one[[c for c in keep if c in one]].to_csv(f'{a.out}/one_parent_genes.tsv', sep='\t', index=False,
                                          float_format='%.4g')

# ---------------------------------------------------------------- main figure
fig = plt.figure(figsize=(15, 10))
gs = fig.add_gridspec(2, 3, hspace=0.45, wspace=0.5)

ax = fig.add_subplot(gs[0, 0])
for i, G in enumerate(['B73', 'PT']):
    c = cat[cat.genome.eq(G)]['class'].value_counts()
    left = 0
    for k in CLASSES:
        v = c.get(k, 0)
        ax.barh(i, v, left=left, color=COL[k], label=k if i == 0 else None)
        if v > 0.04 * len(cat[cat.genome.eq(G)]):
            ax.text(left + v / 2, i, f'{v:,}', ha='center', va='center', fontsize=8, color='white')
        left += v
ax.set_yticks([0, 1]); ax.set_yticklabels(['B73 v5 genes', 'PT HiLo genes'])
ax.set_xlabel('genes'); ax.set_title('A  Gene classes', loc='left', fontsize=11)
ax.legend(fontsize=8, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.16), ncol=4)
ax.invert_yaxis()

ax = fig.add_subplot(gs[0, 1])
u = cat[cat['class'].eq('uncertain')].groupby(['reason', 'genome']).size().unstack(fill_value=0)
u = u.reindex(columns=['B73', 'PT'], fill_value=0)
u = u.loc[u.sum(axis=1).sort_values().index]
y = np.arange(len(u))
ax.barh(y - 0.2, u['B73'], 0.4, color='#DD8452', label='B73 genes')
ax.barh(y + 0.2, u['PT'], 0.4, color='#55A868', label='PT genes')
ax.set_yticks(y); ax.set_yticklabels(u.index, fontsize=8)
ax.set_xlabel('genes'); ax.set_title('B  Why genes are uncertain', loc='left', fontsize=11)
ax.legend(fontsize=8, frameon=False)

ax = fig.add_subplot(gs[0, 2])
b73pos = np.where(cat.genome.eq('B73'), (cat.start + cat.end) / 2, cat.proj_pos)
b73chr = np.where(cat.genome.eq('B73'), cat.seq, cat.proj_seq)
cat['b73_chr'] = [chrnum(c) if isinstance(c, str) else 99 for c in b73chr]
cat['b73_mb'] = pd.Series(b73pos, index=cat.index).astype(float) / 1e6
for k, dy in [('B73_only', -0.18), ('PT_only', 0.18)]:
    d = cat[cat['class'].eq(k) & cat.b73_chr.lt(99)]
    ax.scatter(d.b73_mb, d.b73_chr + dy, s=4, color=COL[k], label=f'{k} ({len(d):,})', alpha=0.6, lw=0)
ax.set_yticks(range(1, 11)); ax.set_yticklabels([f'chr{i}' for i in range(1, 11)], fontsize=8)
ax.invert_yaxis(); ax.set_xlabel('B73 v5 position (Mb; PT genes placed by the alignment)')
ax.set_title('C  One-parent genes along the genome', loc='left', fontsize=11)
ax.legend(fontsize=8, frameon=False, markerscale=3, loc='lower right')

ax = fig.add_subplot(gs[1, 0:2])
panels = [('PT_only', 'PP_cpm', 'ctrl_cpm', 'PT_only: PT/PT RILs vs 26 B73 checks'),
          ('PT_only', 'PP_cpm', 'BB_cpm', 'PT_only: PT/PT vs B73/B73 RILs'),
          ('B73_only', 'BB_cpm', 'PP_cpm', 'B73_only: B73/B73 vs PT/PT RILs')]
ax.axis('off')
sub = gs[1, 0:2].subgridspec(1, 3, wspace=0.35)
for i, (k, xo, ya, t) in enumerate(panels):
    axx = fig.add_subplot(sub[0, i])
    d = cat[cat.class_draft.eq(k) & cat[xo].notna() & cat[ya].notna()]
    lo = 1e-2
    cc = d.expr_check.map({'pass': '#4C72B0', 'fail': '#C44E52'}).fillna('#BBBBBB')
    axx.scatter(d[xo].clip(lower=lo), d[ya].clip(lower=lo), s=6, c=cc, lw=0, alpha=0.7)
    axx.set_xscale('log'); axx.set_yscale('log')
    lim = [lo, max(1, d[[xo, ya]].max().max() * 2) if len(d) else 10]
    axx.plot(lim, lim, color='k', lw=0.5); axx.plot(lim, [x * 0.1 for x in lim], color='k', lw=0.5, ls=':')
    axx.set_xlabel(xo.replace('_cpm', ' mean CPM'), fontsize=8); axx.set_ylabel(ya.replace('_cpm', ' mean CPM'),
                                                                                 fontsize=8)
    n = d.expr_check.value_counts()
    axx.set_title(f'{t}\npass {n.get("pass", 0)}, fail {n.get("fail", 0)}, low expr {n.get("low_expression", 0)}',
                  fontsize=8)
    axx.tick_params(labelsize=7)
    if i == 0:
        axx.text(-0.3, 1.18, 'D  Expression check (dotted: 10% of own group)', transform=axx.transAxes,
                 fontsize=11)

ax = fig.add_subplot(gs[1, 2])
d = cat[cat.genome.eq('B73') & cat.syn_qcov.notna()]
h = ax.hist2d(d.syn_qcov.clip(0, 1), d.syn_id.clip(0.7, 1), bins=[40, 40], range=[[0.3, 1], [0.7, 1]], cmin=1,
              cmap='viridis', norm=matplotlib.colors.LogNorm())
plt.colorbar(h[3], ax=ax, label='B73 genes')
ax.set_xlabel('coverage of coding sequence'); ax.set_ylabel('identity')
ax.set_title('E  B73 genes: best syntenic hit in PT', loc='left', fontsize=11)
fig.savefig(f'{a.out}/gene_catalog.png', dpi=200, bbox_inches='tight')
fig.savefig(f'{a.out}/gene_catalog.pdf', bbox_inches='tight')
plt.close(fig)

# ---------------------------------------------------------------- dotplot
chroms = sorted(anc.b73_seq.unique(), key=chrnum)[:10]
fig, axs = plt.subplots(2, 5, figsize=(18, 7.5))
for ax, c in zip(axs.flat, chroms):
    d = anc[anc.b73_seq.eq(c)]
    ax.scatter(d.b73_pos / 1e6, d.pt_pos / 1e6, s=1, color='#4C72B0', lw=0)
    for r in inv[inv.b73_seq.eq(c)].itertuples():
        ax.axvspan(r.b73_s / 1e6, r.b73_e / 1e6, color='#C44E52', alpha=0.25, lw=0)
    ax.set_title(f'{c} vs PT {d.pt_seq.iloc[0]}', fontsize=9)
    ax.tick_params(labelsize=7)
for ax in axs[1]:
    ax.set_xlabel('B73 v5 (Mb)', fontsize=8)
for ax in axs[:, 0]:
    ax.set_ylabel('PT HiLo (Mb)', fontsize=8)
fig.suptitle(f'Synteny anchors ({len(anc):,} one-to-one gene pairs); red: {len(inv)} runs of >= 4 anchors in '
             f'reverse order', fontsize=11)
fig.savefig(f'{a.out}/synteny_dotplot.png', dpi=150, bbox_inches='tight')
fig.savefig(f'{a.out}/synteny_dotplot.pdf', bbox_inches='tight')
plt.close(fig)

# ---------------------------------------------------------------- report
L = ['Gene-content catalog: B73 v5 (Zm00001eb.1) vs PT HiLo (Zm00109aa.1)', '']
L.append(f'Synteny: {len(anc):,} one-to-one anchor gene pairs on the collinear backbone; {len(inv)} inverted runs '
         f'(>= 4 anchors in reverse order, {(inv.b73_e - inv.b73_s).sum() / 1e6:.1f} Mb of B73, largest '
         f'{(inv.b73_e - inv.b73_s).max() / 1e6 if len(inv) else 0:.2f} Mb).')
L.append(f'Whole-genome alignment: {len(blk):,} collinear blocks covering {(blk.b73_e - blk.b73_s).sum() / 1e6:,.0f} Mb '
         f'of B73 and {(blk.pt_e - blk.pt_s).sum() / 1e6:,.0f} Mb of PT.')
L.append('')
for G in ['B73', 'PT']:
    d = cat[cat.genome.eq(G)]
    n = len(d)
    L.append(f'{G} genes: {n:,}')
    for k in [c for c in CLASSES if c not in ('B73_only', 'PT_only') or c == f'{G}_only']:
        x = d[d['class'].eq(k)]
        extra = ''
        if k == 'shared' or k.endswith('_only'):
            cf = x.confidence.value_counts()
            extra = f'  (high {cf.get("high", 0):,}, medium {cf.get("medium", 0):,})'
        if k.endswith('_only'):
            rr = x.reason.value_counts()
            extra += f'  [no_hit {rr.get("no_hit", 0):,}, paralog_elsewhere {rr.get("paralog_elsewhere", 0):,}]'
        L.append(f'  {k:<10} {len(x):>7,}  {100 * len(x) / max(n, 1):5.1f}%{extra}')
    r = d[d['class'].eq('uncertain')].reason.value_counts()
    L.append('  uncertain by reason: ' + ', '.join(f'{k} {v:,}' for k, v in r.items()))
    k = f'{G}_only'
    e = d[d.class_draft.eq(k)].expr_check.value_counts()
    L.append(f'  {k} expression check: ' + ', '.join(f'{x} {v:,}' for x, v in e.items()))
    L.append('')
if 'pangene' in cat and cat.pangene.notna().any():
    s = cat[cat.genome.eq('B73') & cat['class'].eq('shared')]
    L.append(f'Pan-genes: {cat.pangene.notna().mean() * 100:.0f}% of catalog genes are in the table; '
             f'shared B73 genes whose partner is in the same pan-gene: {s.same_pangene.mean() * 100:.1f}%.')
    o = cat[cat['class'].eq('B73_only') & cat.pan_n_annot.notna()]
    if len(o):
        L.append(f'B73_only genes in the pan-gene table: {len(o):,}; median annotations per pan-gene '
                 f'{o.pan_n_annot.median():.0f} (low = dispensable across maize, as expected for PAV genes).')
else:
    L.append('Pan-genes: no table used.')
L.append('')
L.append('Representation in the count matrices (see representation.tsv):')
for r in rep.reset_index().itertuples():
    L.append(f'  {r.genome:<4} {r._2:<10} genes {r.genes:>6,}  in matrix {int(r.in_count_matrix):>6,}  '
             f'in shared k-mer matrix {int(r.in_kmer_shared):>6,}  dkHMM-called {int(r.dkhmm_called):>6,}  '
             f'expressed {int(r.expressed):>6,}')
open(f'{a.out}/gene_catalog_report.txt', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
