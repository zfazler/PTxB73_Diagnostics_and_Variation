"""mapcoord.py -- conversion between B73 v5 positions (bp) and the B73 x PT genetic map (cM), by linear interpolation."""
import numpy as np, pandas as pd


class GeneticMap:
    def __init__(self, path):
        d = pd.read_csv(path, sep='\t').sort_values(['chr', 'pos_bp'])
        self.m = {f'chr{c}': (g.pos_bp.to_numpy(float), g.cM.to_numpy(float)) for c, g in d.groupby('chr')}

    def cm(self, chrom, bp):
        """cM of a position; positions beyond the last marker get that marker's cM."""
        p, c = self.m[chrom]
        return np.interp(bp, p, c)

    def bp_range(self, chrom, lo, hi):
        """Physical span of a cM interval. Where many markers share one cM (no recombination) the whole block counts."""
        p, c = self.m[chrom]
        tol = 1e-4                                     # markers this close in cM are one position
        i = np.searchsorted(c, lo - tol, 'left'); j = np.searchsorted(c, hi + tol, 'right') - 1
        a = p[0] if i == 0 else p[-1] if i >= len(c) else np.interp(lo, [c[i - 1], c[i]], [p[i - 1], p[i]])
        b = p[-1] if j >= len(c) - 1 else p[0] if j < 0 else np.interp(hi, [c[j], c[j + 1]], [p[j], p[j + 1]])
        return float(min(a, b)), float(max(a, b))
