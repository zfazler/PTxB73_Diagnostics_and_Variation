"""
compare_physical.py
-------------------
Genetic-map scan (scan_map.py) next to the physical-position scan (eqtl_kmer, 1-Mb markers) of the same expression matrix.
Reads the two output folders; the physical-position results are only read, never changed.
Writes <out>/: comparison_report.txt, cis_compared.tsv.gz (per gene), trans_compared.tsv (every trans peak of either scan,
matched by gene and chromosome), hotspots_compared.tsv (each 1-Mb hotspot with its cM and what the cM scan finds there),
no_recombination_blocks.tsv (stretches of the map without crossovers), eqtl_map_compare.png / .pdf
"""
import argparse, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mapcoord import GeneticMap

ap = argparse.ArgumentParser()
for x in ('--map-scan', '--mb-scan', '--map', '--out'):
    ap.add_argument(x, required=True)
ap.add_argument('--block-mb', type=float, default=5, help='report blocks without recombination at least this long')
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
gm = GeneticMap(a.map); CH = [f'chr{i}' for i in range(1, 11)]
rd = lambda d, f: pd.read_csv(f'{d}/{f}', sep='\t')
L = []


def say(s=''):
    print(s); L.append(s)


# ---------------------------------------------------------------- cis
cm_, cp = rd(a.map_scan, 'cis_eqtl.tsv'), rd(a.mb_scan, 'cis_eqtl.tsv')
c = cp[['gene_id', 'chrom', 'gene_mb', 'top_marker', 'neglog10p', 'effect_per_PT_allele', 'q', 'cis_egene']].merge(
    cm_[['gene_id', 'gene_cM', 'top_cM', 'neglog10p', 'effect_per_PT_allele', 'q', 'cis_egene', 'ci_lo_cM', 'ci_hi_cM', 'ci_lo_mb', 'ci_hi_mb']],
    on='gene_id', suffixes=('_mb', '_cm'))
c.to_csv(f'{a.out}/cis_compared.tsv.gz', sep='\t', index=False, float_format='%.5g')
A, B = c.cis_egene_mb.astype(bool), c.cis_egene_cm.astype(bool)
low = lambda s, m: (c[f'effect_per_PT_allele_{s}'][m] < 0).mean()
say(f'cis, {len(c)} genes in both scans')
say(f'  cis-eGenes: 1-Mb scan {A.sum()}, cM scan {B.sum()}; both {(A & B).sum()}, only 1-Mb {(A & ~B).sum()}, only cM {(~A & B).sum()}')
say(f'  PT-lower share of cis-eGenes: 1-Mb {low("mb", A):.1%}, cM {low("cm", B):.1%}')
say(f'  per-gene effect r {np.corrcoef(c.effect_per_PT_allele_mb, c.effect_per_PT_allele_cm)[0, 1]:.3f}')

# ---------------------------------------------------------------- trans
tm, tp = rd(a.map_scan, 'trans_eqtl.tsv'), rd(a.mb_scan, 'trans_eqtl.tsv')
drop = rd(a.map_scan, 'distal_dropped.tsv')
for t in (tm, tp):
    t['same_chrom'] = t.same_chrom.astype(str).eq('True')
tp['peak_cM'] = [float(gm.cm(h, m * 1e6)) for h, m in zip(tp.peak_chrom, tp.peak_mb)]
t = tp[['gene_id', 'gene_chrom', 'gene_mb', 'peak_chrom', 'peak_marker', 'peak_cM', 'neglog10p', 'effect_per_PT_allele', 'q', 'same_chrom']].merge(
    tm[['gene_id', 'gene_chrom', 'gene_mb', 'peak_chrom', 'peak_position', 'peak_cM', 'neglog10p', 'effect_per_PT_allele', 'q', 'same_chrom',
        'ci_lo_cM', 'ci_hi_cM', 'ci_lo_mb', 'ci_hi_mb']],
    on=['gene_id', 'peak_chrom'], how='outer', suffixes=('_1mb', '_map'), indicator='found_in')
t['found_in'] = t.found_in.astype(str).map({'left_only': '1mb_only', 'right_only': 'map_only', 'both': 'both'})
t['same_chrom'] = t.same_chrom_1mb.where(t.same_chrom_1mb.notna(), t.same_chrom_map).astype(bool)
for k in ('gene_chrom', 'gene_mb'):
    t[k] = t[f'{k}_1mb'].where(t[f'{k}_1mb'].notna(), t[f'{k}_map'])
t = t.drop(columns=[f'{k}_{s}' for k in ('gene_chrom', 'gene_mb', 'same_chrom') for s in ('1mb', 'map')])
t['lost_given_cis'] = (t.found_in == '1mb_only') & t.same_chrom & t.gene_id.isin(drop.gene_id)
t.to_csv(f'{a.out}/trans_compared.tsv', sep='\t', index=False, float_format='%.5g')
say('\ntrans peaks (gene x chromosome)')
for lab, m in (('other chromosome', ~t.same_chrom), ('same chromosome', t.same_chrom)):
    v = t[m].found_in.value_counts()
    say(f'  {lab}: both {v.get("both", 0)}, only 1-Mb {v.get("1mb_only", 0)}, only cM {v.get("map_only", 0)}')
say(f'  same-chromosome 1-Mb peaks that disappear once the cis genotype is in the model: {t.lost_given_cis.sum()}')
if len(tm):
    say(f'  median 1.5-LOD interval, cM scan: {(tm.ci_hi_cM - tm.ci_lo_cM).median():.1f} cM = {(tm.ci_hi_mb - tm.ci_lo_mb).median():.1f} Mb')

# ---------------------------------------------------------------- blocks without recombination
bl = []
for ch in CH:
    p, q = gm.m[ch]; s = 0
    for i in range(1, len(p) + 1):
        if i == len(p) or q[i] - q[s] > 0.05:
            if (p[i - 1] - p[s]) / 1e6 >= a.block_mb:
                bl.append((ch, p[s] / 1e6, p[i - 1] / 1e6, (p[i - 1] - p[s]) / 1e6, q[s], i - s))
            s = i
bl = pd.DataFrame(bl, columns=['chrom', 'mb_lo', 'mb_hi', 'length_mb', 'cM', 'n_markers']).sort_values('length_mb', ascending=False)
bl.to_csv(f'{a.out}/no_recombination_blocks.tsv', sep='\t', index=False, float_format='%.5g')
say(f'\nmap blocks of {a.block_mb:g} Mb or more without recombination (< 0.05 cM): {len(bl)}')
for r in bl.itertuples():
    say(f'  {r.chrom}:{r.mb_lo:.1f}-{r.mb_hi:.1f} Mb ({r.length_mb:.1f} Mb, {r.n_markers} markers) at {r.cM:.1f} cM')

# ---------------------------------------------------------------- hotspots
hm, hp = rd(a.map_scan, 'hotspots.tsv'), rd(a.mb_scan, 'hotspots.tsv')
w = rd(a.map_scan, 'hotspot_windows.tsv')
hp = hp[hp.hotspot.astype(str).eq('True')].copy()
r_ = []
for h in hp.itertuples():
    x = float(gm.cm(h.chrom, h.pos_mb * 1e6)); s = w[w.chrom == h.chrom]; k = (s.cM - x).abs().idxmin()
    lo, hi = float(gm.cm(h.chrom, (h.pos_mb - .5) * 1e6)), float(gm.cm(h.chrom, (h.pos_mb + .5) * 1e6))
    rec = float(gm.cm(h.chrom, (h.pos_mb + 5) * 1e6) - gm.cm(h.chrom, (h.pos_mb - 5) * 1e6)) / 10
    g_ = set(tp.gene_id[tp.peak_marker == h.peak_marker]); inwin = tm[(tm.peak_chrom == h.chrom) & ((tm.peak_cM - x).abs() <= 2.5)]
    near = hm[(hm.chrom == h.chrom) & ((hm.cM - x).abs() <= 2.5)]
    r_.append((h.peak_marker, h.n_trans_genes, h.frac_pt_up, x, hi - lo, rec, int(s.n_trans[k]), len(g_ & set(inwin.gene_id)),
               ';'.join(f'{n.chrom}:{n.cM:.1f}cM({n.n_trans_genes})' for n in near.itertuples()) or 'none'))
hc = pd.DataFrame(r_, columns=['marker_1mb', 'n_genes_1mb', 'frac_pt_up_1mb', 'cM', 'bin_width_cM', 'cM_per_Mb_10mb', 'n_genes_window_map',
                               'n_same_genes_within_2.5cM', 'hotspot_map'])
hc.to_csv(f'{a.out}/hotspots_compared.tsv', sep='\t', index=False, float_format='%.4g')
say(f'\nhotspots: 1-Mb scan {len(hp)}, cM scan {len(hm)}')
say('1-Mb hotspots and what the cM scan finds there:'); say(hc.round(2).to_string(index=False))
say('\ncM hotspots:'); say(hm.drop(columns='genes').round(3).to_string(index=False) if len(hm) else '  none')
open(f'{a.out}/comparison_report.txt', 'w').write('\n'.join(L) + '\n')

# ---------------------------------------------------------------- figure
BLUE, ORANGE, GREY = '#2F6DB5', '#D9772B', '#8A8A8A'
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlelocation': 'left',
                     'axes.titlesize': 10, 'pdf.fonttype': 42})
fig = plt.figure(figsize=(11, 9.5)); gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 1.15], hspace=0.62, wspace=0.42)
end = {'cM': {h: gm.m[h][1].max() for h in CH}, 'Mb': {h: gm.m[h][0].max() / 1e6 for h in CH}}


def genome(ax, unit, chrom, xx, yy, col, gap):
    o, tick = 0, []
    for i, h in enumerate(CH):
        k = (chrom == h).to_numpy()
        ax.axvspan(o, o + end[unit][h], color='#F3F3F3' if i % 2 == 0 else 'white', lw=0)
        ax.vlines(o + xx.to_numpy()[k], 0, yy.to_numpy()[k], color=col, lw=1.3)
        tick.append(o + end[unit][h] / 2); o += end[unit][h] + gap
    ax.set_xticks(tick, [h[3:] for h in CH]); ax.set_xlim(0, o - gap); ax.set_ylim(0)


mb = tp.groupby(['peak_chrom', 'peak_mb']).size().reset_index(name='n')
ax = fig.add_subplot(gs[0, :]); genome(ax, 'Mb', mb.peak_chrom, mb.peak_mb, mb.n, GREY, 20)
ax.set_title('A  Physical-position scan: trans peaks per 1-Mb marker'); ax.set_xlabel('Chromosome (Mb)'); ax.set_ylabel('Genes')
ax = fig.add_subplot(gs[1, :]); genome(ax, 'cM', w.chrom, w.cM, w.n_trans, BLUE, 12)
ax.set_title('B  Genetic-map scan: trans peaks per sliding cM window'); ax.set_xlabel('Chromosome (cM)'); ax.set_ylabel('Genes')
top = hp.sort_values('n_trans_genes', ascending=False).chrom.iloc[0] if len(hp) else 'chr1'
ax = fig.add_subplot(gs[2, 0]); p, q = gm.m[top]
for r in bl[bl.chrom == top].itertuples():
    ax.axvspan(r.mb_lo, r.mb_hi, color='#F4DFC8', lw=0)
ax.plot(p / 1e6, q, '.', ms=3, color=GREY)
hh = hp[hp.chrom == top]
ax.plot(hh.pos_mb, [gm.cm(top, m * 1e6) for m in hh.pos_mb], 'v', color=ORANGE, ms=7, label='1-Mb hotspots')
for i, r in enumerate(hm[hm.chrom == top].itertuples()):
    ax.plot([r.window_mb_lo, r.window_mb_hi], [r.cM] * 2, '-', color=BLUE, lw=3, label='cM hotspots' if i == 0 else None)
ax.set_title(f'C  {top}: map and hotspots\n(shaded: no recombination)'); ax.set_xlabel('Position (Mb)'); ax.set_ylabel('Position (cM)')
ax.legend(frameon=False, fontsize=8, loc='lower right')
ax = fig.add_subplot(gs[2, 1]); lim = np.nanmax(np.abs(c[['effect_per_PT_allele_mb', 'effect_per_PT_allele_cm']].to_numpy())) * 1.05
ax.plot([-lim, lim], [-lim, lim], color=GREY, lw=0.8); ax.plot(c.effect_per_PT_allele_mb, c.effect_per_PT_allele_cm, '.', ms=2, color=BLUE, alpha=0.35, rasterized=True)
ax.set_title('D  cis effect per PT allele (SD)\n'); ax.set_xlabel('1-Mb scan'); ax.set_ylabel('cM scan'); ax.set_aspect('equal')
ax = fig.add_subplot(gs[2, 2]); lab = ['other\nchromosome', 'same\nchromosome']
for i, m in enumerate((~t.same_chrom, t.same_chrom)):
    v = t[m].found_in.value_counts(); b = 0
    for key, col, nm in (('both', BLUE, 'both scans'), ('1mb_only', ORANGE, '1-Mb only'), ('map_only', '#9CC3E6', 'cM only')):
        y = v.get(key, 0); ax.bar(i, y, bottom=b, color=col, width=0.6, label=nm if i == 0 else None); b += y
ax.set_xticks([0, 1], lab); ax.set_ylabel('Gene x chromosome peaks'); ax.set_title('E  Trans peaks by scan\n'); ax.legend(frameon=False, fontsize=8)
fig.savefig(f'{a.out}/eqtl_map_compare.png', dpi=250, bbox_inches='tight'); fig.savefig(f'{a.out}/eqtl_map_compare.pdf', bbox_inches='tight')
