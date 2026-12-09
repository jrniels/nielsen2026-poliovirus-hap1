"""02: how much would deeper sequencing of the same expt 3 libraries help? Simple Poisson model of read sampling from the library's molecules:
unique UMIs U = N(1 - exp(-R/N)), saturation S = 1 - U/R. Cell Ranger metrics_summary.csv (GEX library GEX_1, shared by all samples):
saturation 34.84%, mean reads per cell 31,436. Then the number of protein-coding genes whose mean UMIs per cell would reach 12 (the 2-fold,
two-cell bar), 5 and 1 if every gene's count rose by the same factor (gene_counts_per_cell.csv). Output: 02_depth_gain.out.txt."""
import numpy as np, pandas as pd
from scipy.optimize import brentq
S = 0.3484; x = brentq(lambda x: (1 - np.exp(-x)) / x - (1 - S), 1e-6, 50); now = 1 - np.exp(-x)
G = pd.read_csv("gene_counts_per_cell.csv"); m = G.mean_umi_per_cell
print("reads / molecules in library: %.2f | share of the library's molecules seen now: %.0f%%" % (x, 100 * now))
for k, lab in [(1, "as sequenced"), (2, "2x the reads"), (4, "4x the reads"), (np.inf, "sequenced to exhaustion")]:
    f = (1 - np.exp(-x * k)) / now if np.isfinite(k) else 1 / now
    print("%-24s UMIs per cell x%.2f | genes averaging >= 12: %d, >= 5: %d, >= 1: %d" % (lab, f, (m * f >= 12).sum(), (m * f >= 5).sum(), (m * f >= 1).sum()))
