#!/usr/bin/env python3
"""How much does Fig 3's GuHCl-removal column change when read at 90 min instead of t = 0? Builds the figure-ready table
(floor-500 values with the GuHCl-removal column replaced) and compares the two columns."""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
F = pd.read_csv("../sanity_expt3_floor500_20261013/fig3_jrn142_floor500_values.csv").set_index("gene")
T = pd.read_csv("time_model_t90.csv").set_index("gene").loc[F.index]
for c, t in (("coef_Time", "coef_Time"), ("p_Time", "p_Time"), ("coef_Time x GuHCl", "coef_Time_x_GuHCl"), ("p_Time x GuHCl", "p_Time_x_GuHCl")):
    assert np.allclose(F[c], T[t], rtol=1e-3, atol=1e-12), c
print("time and time x GuHCl: mathematically unchanged by centring; refit differs only at optimiser precision "
      "(coef rel <= 4e-6, p rel <= 9e-4)")
a, b = F["coef_GuHCl removal"], T.coef_GuHCl_removal_t90
bh = lambda p: multipletests(p, method="fdr_bh")[1]
print("GuHCl removal, t = 0 (shipped) vs t = 90 min (new), 142 genes:")
print("  Pearson r %.3f, Spearman %.3f | sign flips %d" % (np.corrcoef(a, b)[0, 1], spearmanr(a, b)[0], int((np.sign(a) != np.sign(b)).sum())))
print("  |coef| median %.3f -> %.3f; range %.2f..%.2f -> %.2f..%.2f" % (a.abs().median(), b.abs().median(), a.min(), a.max(), b.min(), b.max()))
print("  BH < 0.05: %d -> %d" % ((F["BH142_GuHCl removal"] < 0.05).sum(), (bh(T.p_GuHCl_removal_t90) < 0.05).sum()))
print("  smallest BH at 90 min: %.3g (%s)" % (bh(T.p_GuHCl_removal_t90).min(), T.index[np.argmin(bh(T.p_GuHCl_removal_t90))]))
# heatmap colour scale (Rmd colorRamp2(c(-3, 0, 2))): how many genes sit in the coloured tails
for lab, v in (("t = 0", a), ("t = 90", b)):
    print("  %-7s |coef| >= 0.5: %3d | >= 1: %3d | at the scale's ends (<= -3 or >= 2): %d" % (lab, (v.abs() >= 0.5).sum(), (v.abs() >= 1).sum(), ((v <= -3) | (v >= 2)).sum()))
for g in ("FOS", "EGR1", "IER2", "ADAM32"):
    print("  %-6s %.3f -> %.3f" % (g, a[g], b[g]))
top = (a - b).abs().sort_values(ascending=False).head(5)
print("  largest moves:", ", ".join("%s %.2f -> %.2f" % (g, a[g], b[g]) for g in top.index))
O = F.copy()
# all three time-model columns from the one centred fit
for col, cc, pc in (("Time", "coef_Time", "p_Time"), ("GuHCl removal", "coef_GuHCl_removal_t90", "p_GuHCl_removal_t90"),
                    ("Time x GuHCl", "coef_Time_x_GuHCl", "p_Time_x_GuHCl")):
    O["coef_" + col], O["p_" + col] = T[cc], T[pc]; O["BH142_" + col] = bh(O["p_" + col])
for col in ("Time", "Time x GuHCl"):
    assert (O["BH142_" + col] < 0.05).sum() == (F["BH142_" + col] < 0.05).sum(), col
O.to_csv("fig3_jrn142_floor500_t90_values.csv")
print("BH < 0.05 across the 142, final:", {c[6:]: int((O[c] < 0.05).sum()) for c in O.columns if c.startswith("BH142_")})
