#!/usr/bin/env python3
"""Sanity rerun, step 6: (a) does the rerun reproduce Fig 3's drawn values (jrn142 tables; author's 08-05 run, not on
disk)? (b): BH per effect across the 143 on each plotted coefficient's own test.
  python3 06_compare_and_bh.py | tee 06_compare_and_bh.out.txt
"""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
F3 = "./figure work/mixed effects/data/"
R = pd.read_csv("fits_143.csv").set_index("gene")
C = pd.read_csv(F3 + "jrn142 heatmap - fixed effects.csv").set_index("gene")
P = pd.read_csv(F3 + "jrn142 heatmap - pvalues.csv").set_index("gene")
B = pd.read_csv("../r257_fig3_contrast_p_20261012/r257_p_143.csv").set_index("gene")
g = C.index
MAP = [("mock", "coef_Infection", "p_afex_treat"), ("PV expression", "coef_PV", "p_afex_PV"),
       ("time", "coef_Time", "p_afex_time"), ("change media", "coef_GuHCl_removal", "p_afex_change_media"),
       ("time * media", "coef_Time_x_GuHCl", "p_afex_time_x_media")]
print("(a) rerun vs drawn, the 142")
print("column          coef: r        max |diff|   median |diff|  | p (afex): Spearman  max |log10 ratio|")
for k, c, p in MAP:
    d = (R.loc[g, c] - C[k]).abs(); lr = np.abs(np.log10(R.loc[g, p] / P[k]))
    print("%-15s %.6f   %.2e     %.2e      | %.6f            %.3f"
          % (k, np.corrcoef(R.loc[g, c], C[k])[0, 1], d.max(), d.median(), spearmanr(R.loc[g, p], P[k])[0], lr.max()))
bh = lambda x: multipletests(x, method="fdr_bh")[1]
OWN = [("Infection", "p_own_Infection"), ("Viral RNA/cell", "p_own_PV"), ("Time", "p_own_Time"),
       ("GuHCl removal", "p_own_GuHCl_removal"), ("Time x GuHCl", "p_own_Time_x_GuHCl")]
print("\n(b) R257: BH < 0.05 across the 143, each coefficient's own t-test (lmerTest) | afex, for reference")
AF = {"Infection": "p_afex_treat", "Viral RNA/cell": "p_afex_PV", "Time": "p_afex_time",
      "GuHCl removal": "p_afex_change_media", "Time x GuHCl": "p_afex_time_x_media"}
out = R.copy()
for k, c in OWN:
    out["BH143_own_" + c[6:]] = bh(R[c])
    print("  %-15s %3d | %3d" % (k, (bh(R[c]) < 0.05).sum(), (bh(R[AF[k]]) < 0.05).sum()))
print("  own = afex where they should be (max |log10 ratio|): PV %.2e, GuHCl removal %.2e, Time x GuHCl %.2e; "
      "afex time vs averaged-slope contest %.2e"
      % tuple(np.abs(np.log10(R[a] / R[b])).max() for a, b in (("p_own_PV", "p_afex_PV"),
        ("p_own_GuHCl_removal", "p_afex_change_media"), ("p_own_Time_x_GuHCl", "p_afex_time_x_media"),
        ("p_afex_time", "p_avg_slope_contest"))))
print("  Infection own p vs Brent's 04-30 P_val_mock: Spearman %.4f; BH counts %d vs %d"
      % (spearmanr(R.p_own_Infection, B.loc[R.index, "P_val_mock_0430"])[0],
         (bh(R.p_own_Infection) < 0.05).sum(), (B.BH143_mock_0430 < 0.05).sum()))
for x in ("FOS", "EGR1", "IER2", "ADAM32"):
    print("  %-6s Time coef %.3f own p %.3g (BH %.3g) | Infection BH %.3g" % (x, R.loc[x, "coef_Time"], R.loc[x, "p_own_Time"],
          out.loc[x, "BH143_own_Time"], out.loc[x, "BH143_own_Infection"]))
out.to_csv("fig3_143_own_tests.csv")
print("wrote fig3_143_own_tests.csv")
